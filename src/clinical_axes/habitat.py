"""R1 habitat decomposition: is the v15 FLT-GC kidney shift robust to the vivarium comparator?

Preregistered in ``config/clinical_axes_habitat_decomposition.yaml`` (that file governs every
choice here). Pure functions only, apart from loading through ``src.clinical_axes.data``
helpers; the CLI driver is ``scripts/clinical_axes/run_habitat_decomposition.py``.

Pieces
------
* Frames. FLT/GC data always come unchanged from the frozen loaders (``MissionData``,
  ``validate()`` forbids any other arm). ``load_arm_frames`` adds VIV / BSL (and the OSD-253
  GCrerun blue/white arms) read from the same VST, count and QC files with the same data.py
  helpers, never through ``_finalize``/``validate``; it re-selects the FLT/GC columns itself and
  refuses unless they equal the frozen ``MissionData`` bitwise. It is the only function that
  can read a VIV/BSL column and raises ``BlindingError`` inside ``blinded()``.
* Gene lists. Frozen per mission at the v15 FLT/GC eligibility (``eligible_axis_spec`` on the
  frozen MissionData; compartment sets via ``run_compartment_context.prepare_family`` on the five
  primary missions; ``structural_disjoint_481`` exactly as K0). VIV/BSL never enter eligibility.
* Projected scoring. Per-gene mean and SD (ddof=1) over the reference animals (FLT+GC, strata
  pooled), with the arithmetic of ``statistics.genewise_z_scores``; every other animal is
  projected onto that reference. Signed z are averaged within subdomains, then subdomains are
  averaged (``score_signed_axis``). FLT/GC scores therefore equal v15's.
* Estimation. Saturated cell-means model (cells = block x arm) with fixed equal block
  weights: theta_XY = sum_b w_b (mean_Xb - mean_Yb). HC3 variance of a cell mean is
  s2_cell / (n_cell - 1); cells are independent, so the full contrast covariance is
  L diag(v) L'. Oriented contrasts a = s theta_FG, b = s theta_FV, c = s theta_GV, m = b - a/2.
  t intervals on residual df n - n_cells; the FLT/GC-only gate uses df n_FLT + n_GC - 4.
* Inference. Exact within-block relabeling of the two arms of a pairwise contrast (third arm
  fixed) with the z reference recomputed from the animals then labelled FLT or GC; statistic
  = HC3 t of that contrast; max-|T| across the headline family per mission and contrast. A
  vectorized path (reference sums updated per allocation) and a brute-force path (production
  scorer + ``persistence.ols_hc3`` per allocation) are checked against each other at run time.
* Classification. One table-driven classifier, parsed strictly from the preregistered
  sentences, used by the run and by the power simulation.

Blinding: nothing in this module computes a quantity from VIV/BSL values unless the caller
passes such values in; the driver only does so after the guard has accepted a locked
preregistration.
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass, field
import math
from pathlib import Path
import re
from typing import Callable, Iterable, Iterator, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from .analysis import eligible_axis_spec, technical_qc_audit
from .data import (
    MissionData,
    _biological_id,
    cpm_eligible_genes,
    _collapse_columns,
    _collapse_metadata,
    _collapse_qc,
    load_matrix,
    load_symbol_map,
)
from .persistence import _t_quantile, enumerate_block_allocations, fieller_ratio, ols_hc3
from .statistics import EPS, combine_fixed_effects, hedges_g


FLT, GC, VIV, BSL = "FLT", "GC", "VIV", "BSL"
GCR_BLUE, GCR_WHITE = "GCR_BLUE", "GCR_WHITE"
ARMS3 = (FLT, GC, VIV)
REFERENCE_ARMS = (FLT, GC)
PAIRS: dict[str, tuple[str, str]] = {"FLT_GC": (FLT, GC), "FLT_VIV": (FLT, VIV), "GC_VIV": (GC, VIV)}
CONTRASTS = ("a", "b", "c", "m")
CONTRAST_PAIR = {"a": "FLT_GC", "b": "FLT_VIV", "c": "GC_VIV"}

BARRIER = "glomerular_barrier_identity_loss"
PODOCYTE_HS = "podocyte__high_specificity"
STRUCTURAL_488 = "broad_structural_scaffold_control__all"
STRUCTURAL_481 = "structural_disjoint_481"
HS_MINUS_BARRIER = "podocyte__high_specificity_disjoint_barrier_core"
SET_MINIMUM = 8

PRIMARY_QC_METRIC = "ratio_genebody_cov_3_to_5"
TIE_RTOL = 1e-10
CONTRACT_TOL = 1e-10
TO_BE_FILLED = "TO_BE_FILLED_BEFORE_LOCK"

# Mission keys of the frames this module can assemble (frozen MissionData key in brackets).
OSD253_C57, OSD253_C3H = "OSD-253", "OSD-253-C3H"
OSD771_IST, OSD771_LAR = "OSD-771", "OSD-771-LAR"
OSD462_TOT, OSD462_MRNA, OSD462_UPX = "OSD-462", "OSD-462-mRNA", "OSD-462-UPX"
OSD163 = "OSD-163"
OSD253_RERUN_WHITE = "OSD-253-rerun_white"  # frozen load_osd253_control_sensitivity
ARM_COHORTS = (OSD253_C57, OSD253_C3H, OSD771_IST, OSD771_LAR, OSD462_TOT, OSD462_MRNA, OSD462_UPX, OSD163)


class BlindingError(RuntimeError):
    """A VIV/BSL column was requested while the analysis is blinded (pre-lock mode)."""


class ArmLoadError(ValueError):
    """The multi-arm frame does not reproduce the frozen FLT/GC data or the expected design."""


class RuleParseError(ValueError):
    """The preregistered classification text does not match the supported grammar."""


class ContractError(RuntimeError):
    """A run-time numerical contract (permutation identity / brute force / counts) failed."""


# --------------------------------------------------------------------------- frames


@dataclass(frozen=True)
class ArmFrame:
    """One biological value per animal for any set of arms (not validated as FLT/GC).

    metadata columns: condition, block, source_sample; index = animal (frame order).
    """

    cohort: str
    expression: pd.DataFrame
    counts: pd.DataFrame
    metadata: pd.DataFrame
    qc: pd.DataFrame
    context: str = "terminal"

    def arms(self) -> list[str]:
        return list(pd.unique(self.metadata["condition"].astype(str)))

    def subset(self, animals: Sequence[str], cohort: str | None = None) -> "ArmFrame":
        animals = list(animals)
        return ArmFrame(
            cohort=cohort or self.cohort,
            expression=self.expression.loc[:, animals],
            counts=self.counts.loc[:, animals],
            metadata=self.metadata.loc[animals],
            qc=self.qc.reindex(animals),
            context=self.context,
        )

    def with_arms(self, arms: Iterable[str], cohort: str | None = None) -> "ArmFrame":
        wanted = set(arms)
        keep = [a for a, c in zip(self.metadata.index, self.metadata["condition"]) if c in wanted]
        return self.subset(keep, cohort)

    def drop(self, animals: Iterable[str], cohort: str | None = None) -> "ArmFrame":
        gone = set(animals)
        missing = gone - set(self.metadata.index)
        if missing:
            raise ArmLoadError(f"{self.cohort}: cannot drop unknown animals {sorted(missing)}")
        return self.subset([a for a in self.metadata.index if a not in gone], cohort)


def frame_from_mission(data: MissionData, cohort: str | None = None) -> ArmFrame:
    """The frozen FLT/GC MissionData as an ArmFrame (no copy of values, no new arm)."""
    data.validate()
    return ArmFrame(
        cohort=cohort or data.mission,
        expression=data.expression,
        counts=data.counts,
        metadata=data.metadata[["condition", "block", "source_sample"]].copy(),
        qc=data.qc,
        context=data.context,
    )


_ARM_LOADER_BLOCKED = False


@contextmanager
def blinded() -> Iterator[None]:
    """Within this context ``load_arm_frames`` raises: pre-lock modes run inside it."""
    global _ARM_LOADER_BLOCKED
    previous = _ARM_LOADER_BLOCKED
    _ARM_LOADER_BLOCKED = True
    try:
        yield
    finally:
        _ARM_LOADER_BLOCKED = previous


def is_blinded() -> bool:
    return _ARM_LOADER_BLOCKED


def _same_values(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    if not a.index.equals(b.index) or list(map(str, a.columns)) != list(map(str, b.columns)):
        return False
    return bool(np.array_equal(a.to_numpy(dtype=float), b.to_numpy(dtype=float), equal_nan=True))


def check_frozen_block(
    cohort: str,
    frozen: MissionData,
    expression: pd.DataFrame,
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    qc: pd.DataFrame,
) -> dict[str, object]:
    """Raise unless the re-selected FLT/GC block equals the frozen MissionData bitwise."""
    problems = []
    if list(metadata.index) != list(frozen.metadata.index):
        problems.append("animal order")
    for column in ("condition", "block"):
        if list(metadata[column].astype(str)) != list(frozen.metadata[column].astype(str)):
            problems.append(f"metadata {column}")
    if not _same_values(expression, frozen.expression):
        problems.append("expression")
    if not _same_values(counts, frozen.counts):
        problems.append("counts")
    if not _same_values(qc.reindex(columns=frozen.qc.columns), frozen.qc):
        problems.append("qc")
    if problems:
        raise ArmLoadError(f"{cohort}: FLT/GC block differs from the frozen loader ({', '.join(problems)})")
    return {
        "cohort": cohort,
        "flt_gc_block_equals_frozen": True,
        "n_flt": int((frozen.metadata["condition"] == FLT).sum()),
        "n_gc": int((frozen.metadata["condition"] == GC).sum()),
    }


@dataclass(frozen=True)
class _Selection:
    """Selected raw columns with their labels, before collapsing to animals."""

    rows: pd.DataFrame  # source_sample, condition, block, animal
    vst: Path
    counts: Path
    qc: Path
    context: str
    qc_sample_to_animal: Mapping[str, str] | None


def _select_osd253(spec: Mapping[str, object], root: Path, strain: str, arms: set[str]) -> _Selection:
    runsheet = pd.read_csv(root / str(spec["runsheet"]), dtype=str)
    runsheet = runsheet[runsheet["Factor Value[Strain]"] == strain].copy()
    if runsheet.empty:
        raise ArmLoadError(f"OSD-253: no samples for strain {strain}")
    labels = {"Space Flight": FLT, "Ground Control": GC, "Vivarium Control": VIV, "Basal Control": BSL}
    rows = []
    for _, row in runsheet.iterrows():
        factor = row["Factor Value[Spaceflight]"]
        sample = str(row["Sample Name"])
        duration = str(row["Factor Value[Duration]"])
        if factor == "Ground Control Rerun":
            light = str(row["Factor Value[Treatment]"])
            arm = {"Blue light": GCR_BLUE, "White light": GCR_WHITE}.get(light)
            if arm is None:
                raise ArmLoadError(f"OSD-253: unrecognized rerun light {light!r} for {sample}")
            match = re.search(r"GCrerun_(25|75)days_(Blue|White)_Rep(\d+)_", sample)
            if match is None:
                raise ArmLoadError(f"Cannot derive OSD-253 rerun animal from {sample}")
            animal = f"RR7_C57_GCrerun_{match.group(1)}days_{match.group(2)}_Rep{match.group(3)}"
        else:
            arm = labels.get(factor)
            if arm is None:
                raise ArmLoadError(f"OSD-253: unrecognized arm {factor!r}")
            animal = _biological_id(sample)
        if arm not in arms:
            continue
        if arm == BSL:
            if not re.match(r"^0\s*day", duration):
                raise ArmLoadError(f"OSD-253: basal sample {sample} has duration {duration!r}")
            block = "day0"
        else:
            found = re.search(r"(25|75)", duration)
            if found is None:
                raise ArmLoadError(f"OSD-253: unrecognized duration {duration!r} for {sample}")
            block = {"25": "day25", "75": "day75"}[found.group(1)]
        rows.append({"source_sample": sample, "condition": arm, "block": block, "animal": animal})
    table = pd.DataFrame(rows)
    return _Selection(
        rows=table,
        vst=root / str(spec["vst"]),
        counts=root / str(spec["counts"]),
        qc=root / str(spec["qc"]),
        context="terminal",
        qc_sample_to_animal=dict(zip(table["source_sample"], table["animal"])),
    )


def _select_osd771(spec: Mapping[str, object], root: Path, arm_name: str, arms: set[str]) -> _Selection:
    metadata = pd.read_csv(root / str(spec["metadata"]), sep="\t", dtype=str)
    labels = {"Space Flight": FLT, "Ground Control": GC, "Vivarium Control": VIV, "Basal Control": BSL}
    keep = metadata["Factor Value[Spaceflight]"].map(labels).isin(arms) & metadata["Sample Name"].str.contains(
        f"_{arm_name}_", regex=False
    )
    metadata = metadata[keep].copy()
    blocks = metadata["Sample Name"].str.extract(r"_(YNG|OLD)_", expand=False)  # never Factor Value[Age]
    if blocks.isna().any():
        raise ArmLoadError(f"OSD-771 {arm_name}: sample without a YNG/OLD name token")
    table = pd.DataFrame(
        {
            "source_sample": metadata["Sample Name"].astype(str).to_numpy(),
            "condition": metadata["Factor Value[Spaceflight]"].map(labels).to_numpy(),
            "block": blocks.to_numpy(),
            # Key = full Sample Name (animal codes repeat across ISS-T and LAR).
            "animal": metadata["Sample Name"].map(_biological_id).to_numpy(),
        }
    )
    return _Selection(
        rows=table,
        vst=root / str(spec["vst"]),
        counts=root / str(spec["counts"]),
        qc=root / str(spec["qc"]),
        context="terminal" if arm_name == "ISS-T" else "long_recovery",
        qc_sample_to_animal=None,
    )


def _select_osd462(spec: Mapping[str, object], root: Path, preparation: str, arms: set[str]) -> _Selection:
    base = root / "data/external/osdr/OSD-462"
    if preparation == "totRNA":
        vst, counts, qc = root / str(spec["vst"]), root / str(spec["counts"]), root / str(spec["qc"])
    else:
        vst = base / f"GLDS-462_rna_seq_VST_Counts_{preparation}_GLbulkRNAseq.csv"
        counts = base / f"GLDS-462_rna_seq_RSEM_Unnormalized_Counts_{preparation}_GLbulkRNAseq.csv"
        qc = base / f"GLDS-462_rna_seq_qc_metrics_{preparation}_GLbulkRNAseq.csv"
    columns = pd.read_csv(vst, nrows=0, index_col=0).columns
    pattern = re.compile(r"_WT_(FLT|GC|VIV|BSL)_")
    rows = []
    for sample in columns:
        match = pattern.search(str(sample))
        if match is None or match.group(1) not in arms:
            continue
        rows.append(
            {"source_sample": str(sample), "condition": match.group(1), "block": "all", "animal": _biological_id(sample)}
        )
    return _Selection(rows=pd.DataFrame(rows), vst=vst, counts=counts, qc=qc, context="terminal", qc_sample_to_animal=None)


def _select_simple(spec: Mapping[str, object], root: Path, arms: set[str]) -> _Selection:
    runsheet = pd.read_csv(root / str(spec["runsheet"]), dtype=str)
    labels = {"Space Flight": FLT, "Ground Control": GC, "Basal Control": BSL}
    vst = root / str(spec["vst"])
    present = set(pd.read_csv(vst, nrows=0, index_col=0).columns.astype(str))
    rows = []
    for factor, sample in zip(runsheet["Factor Value[Spaceflight]"], runsheet["Sample Name"]):
        arm = labels.get(factor)
        if arm is None or arm not in arms or str(sample) not in present:
            continue
        rows.append({"source_sample": str(sample), "condition": arm, "block": "all", "animal": _biological_id(sample)})
    return _Selection(
        rows=pd.DataFrame(rows), vst=vst, counts=root / str(spec["counts"]), qc=root / str(spec["qc"]),
        context="terminal", qc_sample_to_animal=None,
    )


COHORT_ARMS: dict[str, tuple[str, ...]] = {
    OSD253_C57: (FLT, GC, VIV, BSL, GCR_BLUE, GCR_WHITE),
    OSD253_C3H: (FLT, GC, VIV, BSL),
    OSD771_IST: (FLT, GC, VIV, BSL),
    OSD771_LAR: (FLT, GC, VIV, BSL),
    OSD462_TOT: (FLT, GC, VIV, BSL),
    OSD462_MRNA: (FLT, GC, VIV, BSL),
    OSD462_UPX: (FLT, GC, VIV, BSL),
    OSD163: (FLT, GC, BSL),
}


def _selection_for(cohort: str, config: Mapping[str, object], root: Path) -> _Selection:
    specs = config["primary_missions"]
    arms = set(COHORT_ARMS[cohort])
    if cohort == OSD253_C57:
        return _select_osd253(specs["OSD-253"], root, "C57BL/6J", arms)
    if cohort == OSD253_C3H:
        return _select_osd253(specs["OSD-253"], root, "C3H/HeJ", arms)
    if cohort == OSD771_IST:
        return _select_osd771(specs["OSD-771"], root, "ISS-T", arms)
    if cohort == OSD771_LAR:
        return _select_osd771(specs["OSD-771"], root, "LAR", arms)
    if cohort in (OSD462_TOT, OSD462_MRNA, OSD462_UPX):
        prep = {OSD462_TOT: "totRNA", OSD462_MRNA: "mRNA", OSD462_UPX: "UPX"}[cohort]
        return _select_osd462(specs["OSD-462"], root, prep, arms)
    if cohort == OSD163:
        return _select_simple(specs["OSD-163"], root, arms)
    raise ValueError(f"unknown arm cohort {cohort!r}")


def _collapse_selection(
    rows: pd.DataFrame,
    expression_all: pd.DataFrame,
    counts_all: pd.DataFrame,
    qc_table: pd.DataFrame,
    qc_sample_to_animal: Mapping[str, str] | None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    samples = rows["source_sample"].tolist()
    mapping = dict(zip(rows["source_sample"], rows["animal"]))
    expression = _collapse_columns(expression_all, samples, aggregate="mean", column_to_animal=mapping)
    counts = _collapse_columns(counts_all, samples, aggregate="sum", column_to_animal=mapping)
    metadata = _collapse_metadata(rows[["source_sample", "condition", "block", "animal"]])
    qc = _collapse_qc(qc_table, set(metadata.index), qc_sample_to_animal).reindex(metadata.index)
    expression = expression.loc[:, list(metadata.index)]
    counts = counts.loc[:, list(metadata.index)]
    return expression, counts, metadata, qc


def assemble_arm_frame(
    cohort: str,
    frozen: MissionData,
    selection: _Selection,
    expression_all: pd.DataFrame,
    counts_all: pd.DataFrame,
    qc_table: pd.DataFrame,
    *,
    frozen_extra: Mapping[str, tuple[str, MissionData]] | None = None,
) -> tuple[ArmFrame, list[dict[str, object]]]:
    """FLT/GC block from ``frozen`` (unchanged) plus the other arms collapsed with data.py helpers.

    The FLT/GC columns are re-selected from the same files and must equal ``frozen`` bitwise;
    ``frozen_extra`` maps an extra arm to (label, MissionData) whose GC block it must equal
    (OSD-253 GCrerun white vs the frozen control sensitivity).
    """
    rows = selection.rows
    if not expression_all.index.equals(frozen.expression.index):
        raise ArmLoadError(f"{cohort}: VST gene index differs from the frozen expression index")
    if not counts_all.index.equals(frozen.counts.index):
        raise ArmLoadError(f"{cohort}: count gene index differs from the frozen count index")
    fg_rows = rows[rows["condition"].isin(REFERENCE_ARMS)]
    fg = _collapse_selection(fg_rows, expression_all, counts_all, qc_table, selection.qc_sample_to_animal)
    audit = [check_frozen_block(cohort, frozen, *fg)]
    extra_rows = rows[~rows["condition"].isin(REFERENCE_ARMS)]
    if extra_rows.empty:
        raise ArmLoadError(f"{cohort}: no non-FLT/GC arm selected")
    ex_expr, ex_counts, ex_meta, ex_qc = _collapse_selection(
        extra_rows, expression_all, counts_all, qc_table, selection.qc_sample_to_animal
    )
    if set(ex_meta.index) & set(frozen.metadata.index):
        raise ArmLoadError(f"{cohort}: extra-arm animal IDs collide with FLT/GC animals")
    for arm, (label, other) in (frozen_extra or {}).items():
        sub = ex_meta.index[ex_meta["condition"] == arm]
        other_gc = other.metadata.index[other.metadata["condition"] == GC]
        ok = list(sub) == list(other_gc) and _same_values(ex_expr.loc[:, sub], other.expression.loc[:, other_gc]) and _same_values(
            ex_counts.loc[:, sub], other.counts.loc[:, other_gc]
        )
        if not ok:
            raise ArmLoadError(f"{cohort}: arm {arm} differs from the frozen {label} GC block")
        audit.append({"cohort": cohort, "check": f"{arm}_equals_frozen_{label}", "flt_gc_block_equals_frozen": True})
    expression = pd.concat([frozen.expression, ex_expr.reindex(frozen.expression.index)], axis=1)
    counts = pd.concat([frozen.counts, ex_counts.reindex(frozen.counts.index)], axis=1)
    metadata = pd.concat([frozen.metadata[["condition", "block", "source_sample"]], ex_meta[["condition", "block", "source_sample"]]])
    qc = pd.concat([frozen.qc, ex_qc.reindex(columns=frozen.qc.columns)])
    metadata.index.name = "animal"
    frame = ArmFrame(cohort, expression, counts, metadata, qc, context=frozen.context)
    return frame, audit


def load_arm_frames(
    config: Mapping[str, object],
    root: Path,
    frozen: Mapping[str, MissionData],
    cohorts: Sequence[str],
) -> tuple[dict[str, ArmFrame], pd.DataFrame]:
    """THE VIV/BSL loader (post-lock only). ``frozen`` holds the frozen MissionData per cohort.

    Each frame = frozen FLT/GC block + the cohort's other arms (``COHORT_ARMS``). Raises
    ``BlindingError`` inside ``blinded()`` and ``ArmLoadError`` when the FLT/GC block is not
    reproduced bitwise.
    """
    if _ARM_LOADER_BLOCKED:
        raise BlindingError("the VIV/BSL loader was called inside a blinded (pre-lock) mode")
    mapping = config["gene_mapping"]
    id_to_symbol = load_symbol_map(root / str(mapping["path"]), root / str(mapping["annotation_fallback"]))
    frames: dict[str, ArmFrame] = {}
    audits: list[dict[str, object]] = []
    cache: dict[tuple[str, str], pd.DataFrame] = {}

    def matrix(path: Path, aggregate: str) -> pd.DataFrame:
        key = (str(path), aggregate)
        if key not in cache:
            cache[key] = load_matrix(path, id_to_symbol, aggregate=aggregate)
        return cache[key]

    for cohort in cohorts:
        if cohort not in frozen:
            raise ArmLoadError(f"{cohort}: no frozen FLT/GC MissionData supplied")
        selection = _selection_for(cohort, config, root)
        extra = None
        if cohort == OSD253_C57 and OSD253_RERUN_WHITE in frozen:
            extra = {GCR_WHITE: ("rerun_white", frozen[OSD253_RERUN_WHITE])}
        frame, audit = assemble_arm_frame(
            cohort,
            frozen[cohort],
            selection,
            matrix(selection.vst, "mean"),
            matrix(selection.counts, "sum"),
            pd.read_csv(selection.qc),
            frozen_extra=extra,
        )
        frames[cohort] = frame
        audits.extend(audit)
    return frames, pd.DataFrame(audits)


def arm_counts(frame: ArmFrame) -> pd.DataFrame:
    """Animals per arm x block (labels only)."""
    table = frame.metadata.groupby(["condition", "block"], sort=False).size().rename("n").reset_index()
    table.insert(0, "cohort", frame.cohort)
    return table


def check_design(frame: ArmFrame, blocks: Sequence[str], n: Mapping[str, Sequence[int]]) -> None:
    """Raise unless arm x block cell sizes equal the preregistered ``decision_set`` n."""
    meta = frame.metadata
    for arm, sizes in n.items():
        if len(sizes) != len(blocks):
            raise ArmLoadError(f"{frame.cohort}: n for {arm} has {len(sizes)} entries for {len(blocks)} blocks")
        for block, size in zip(blocks, sizes):
            found = int(((meta["condition"] == arm) & (meta["block"] == block)).sum())
            if found != int(size):
                raise ArmLoadError(f"{frame.cohort}: {arm}/{block} has {found} animals, preregistered {size}")


# --------------------------------------------------------------------------- gene lists


@dataclass(frozen=True)
class ProgramSpec:
    """Frozen per-mission gene list of one program: signed genes partitioned into subdomains."""

    name: str
    directions: Mapping[str, float]
    subdomains: Mapping[str, tuple[str, ...]]

    def genes(self) -> list[str]:
        return list(self.directions)

    def signature(self) -> tuple:
        return tuple((name, tuple(genes)) for name, genes in self.subdomains.items())


def program_from_axis(data: MissionData, name: str, spec: Mapping[str, object], threshold: float) -> tuple[ProgramSpec, list[dict]]:
    """``analysis.eligible_axis_spec`` on frozen FLT/GC data (raises below a subdomain minimum)."""
    directions, subdomains, audit = eligible_axis_spec(data, name, spec, cpm_threshold=threshold)
    program = ProgramSpec(name, dict(directions), {k: tuple(v) for k, v in subdomains.items()})
    return program, audit


def structural_disjoint_genes(tiers: pd.DataFrame) -> tuple[list[str], list[str]]:
    """K0 rule: broad structural scaffold minus every frozen podocyte-HS gene (tier-file order)."""

    def frozen(gene_set: str) -> list[str]:
        mask = (tiers["gene_set"] == gene_set) & tiers["final_for_testing"].astype(bool)
        return list(dict.fromkeys(tiers.loc[mask, "gene_symbol"].astype(str)))

    podocyte = frozen(PODOCYTE_HS)
    structural = frozen(STRUCTURAL_488)
    overlap = sorted(set(podocyte) & set(structural))
    return [g for g in structural if g not in set(podocyte)], overlap


def program_structural_481(data: MissionData, disjoint: Sequence[str], eligible: set[str]) -> tuple[ProgramSpec, list[dict]]:
    used = [g for g in disjoint if g in eligible and g in data.expression.index]
    if len(used) < SET_MINIMUM:
        raise ValueError(f"{data.mission}: structural_disjoint_481 has {len(used)} usable genes; need {SET_MINIMUM}")
    audit = [
        {
            "mission": data.mission,
            "axis": STRUCTURAL_481,
            "subdomain": "atlas_markers",
            "n_requested": len(disjoint),
            "n_used": len(used),
            "minimum_required": SET_MINIMUM,
            "coverage_pass": True,
            "genes_used": "|".join(used),
            "genes_missing_or_ineligible": "|".join(g for g in disjoint if g not in set(used)),
        }
    ]
    return ProgramSpec(STRUCTURAL_481, {g: 1.0 for g in used}, {"atlas_markers": tuple(used)}), audit


def frozen_gene_lists(
    missions: Mapping[str, MissionData],
    axes: Mapping[str, Mapping[str, object]],
    sets: Mapping[str, Mapping[str, object]],
    disjoint_481: Sequence[str] | None,
    threshold: float,
) -> tuple[dict[str, dict[str, ProgramSpec]], pd.DataFrame]:
    """Per mission: axes and set specs restricted to the mission's own FLT/GC CPM-eligible genes.

    ``sets`` must already be the family membership decided on the five primary missions
    (``run_compartment_context.prepare_family``); ``disjoint_481`` is the K0 gene list.
    """
    out: dict[str, dict[str, ProgramSpec]] = {}
    rows: list[dict] = []
    for mission, data in missions.items():
        data.validate()
        programs: dict[str, ProgramSpec] = {}
        audits: list[dict] = []
        for name, spec in {**axes, **sets}.items():
            program, audit = program_from_axis(data, name, spec, threshold)
            programs[name] = program
            audits.extend(audit)
        if disjoint_481 is not None:
            program, audit = program_structural_481(data, disjoint_481, cpm_eligible_genes(data, threshold))
            programs[STRUCTURAL_481] = program
            audits.extend(audit)
        # Key rows by the cohort key: OSD-462 mRNA/UPX MissionData are also named "OSD-462".
        rows.extend({**row, "mission": mission} for row in audits)
        out[mission] = programs
    return out, pd.DataFrame(rows)


# --------------------------------------------------------------------------- projected scoring


def reference_moments(reference: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-gene (mean, sd ddof=1, n finite) over reference columns, as genewise_z_scores."""
    values = np.asarray(reference, dtype=float)
    finite = np.isfinite(values)
    n = finite.sum(axis=1)
    means = np.divide(
        np.where(finite, values, 0.0).sum(axis=1), n, out=np.full(len(values), np.nan, dtype=float), where=n > 0
    )
    centered = values - means[:, None]
    centered[~finite] = np.nan
    ss = np.nansum(centered**2, axis=1)
    denom = n - 1
    sd = np.sqrt(np.divide(ss, denom, out=np.full(len(values), np.nan, dtype=float), where=denom > 0))
    return means, sd, n


def projected_z(values: np.ndarray, reference_columns: Sequence[int]) -> np.ndarray:
    """z of every column against the reference columns' mean/SD (constant gene -> 0, as v15)."""
    values = np.asarray(values, dtype=float)
    ref = np.ascontiguousarray(values[:, list(reference_columns)])
    means, sd, n = reference_moments(ref)
    finite = np.isfinite(values)
    centered = values - means[:, None]
    centered[~finite] = np.nan
    z = np.full_like(values, np.nan, dtype=float)
    variable = np.isfinite(sd) & (sd > EPS)
    z[variable] = centered[variable] / sd[variable, None]
    constant = (n > 1) & np.isfinite(sd) & (sd <= EPS)
    z[constant] = np.where(finite[constant], 0.0, np.nan)
    return z


@dataclass(frozen=True)
class CompiledPrograms:
    """Programs of one mission over a shared gene axis (for fast vectorized scoring)."""

    names: tuple[str, ...]
    genes: tuple[str, ...]
    rows: tuple[np.ndarray, ...]  # per program: row indices into ``genes`` (direction order)
    signs: tuple[np.ndarray, ...]
    subdomain_rows: tuple[tuple[np.ndarray, ...], ...]  # per program, per subdomain: positions in ``rows``
    weights: tuple[np.ndarray, ...]  # mean scoring: sign / (n_subdomains * |subdomain|)


def compile_programs(programs: Mapping[str, ProgramSpec]) -> CompiledPrograms:
    genes: list[str] = []
    index: dict[str, int] = {}
    rows, signs, subrows, weights = [], [], [], []
    for spec in programs.values():
        order = spec.genes()
        for gene in order:
            if gene not in index:
                index[gene] = len(genes)
                genes.append(gene)
        position = {g: i for i, g in enumerate(order)}
        r = np.array([index[g] for g in order], dtype=np.intp)
        s = np.array([float(spec.directions[g]) for g in order])
        subs = tuple(np.array([position[g] for g in members], dtype=np.intp) for members in spec.subdomains.values())
        covered = np.sort(np.concatenate(subs)) if subs else np.array([], dtype=np.intp)
        if not np.array_equal(covered, np.arange(len(order))):
            raise ValueError(f"{spec.name}: subdomains must partition the program genes")
        w = np.empty(len(order))
        for sub in subs:
            w[sub] = s[sub] / (len(subs) * len(sub))
        rows.append(r)
        signs.append(s)
        subrows.append(subs)
        weights.append(w)
    return CompiledPrograms(tuple(programs), tuple(genes), tuple(rows), tuple(signs), tuple(subrows), tuple(weights))


def score_matrix(
    values: np.ndarray,
    reference_columns: Sequence[int],
    compiled: CompiledPrograms,
    method: str = "mean",
) -> np.ndarray:
    """(n_animals x P) projected program scores; mean/median within subdomain, mean across."""
    if method not in ("mean", "median"):
        raise ValueError("method must be 'mean' or 'median'")
    z = projected_z(values, reference_columns)
    out = np.empty((z.shape[1], len(compiled.names)))
    reducer = np.mean if method == "mean" else np.median
    for p, (rows, signs, subs) in enumerate(zip(compiled.rows, compiled.signs, compiled.subdomain_rows)):
        signed = z[rows] * signs[:, None]
        domain = np.vstack([reducer(signed[sub], axis=0) for sub in subs])
        out[:, p] = domain.mean(axis=0)
    return out


def score_frame(
    frame: ArmFrame,
    programs: Mapping[str, ProgramSpec],
    *,
    reference_arms: Sequence[str] = REFERENCE_ARMS,
    method: str = "mean",
) -> pd.DataFrame:
    """Projected per-animal scores (animals x programs); z reference = ``reference_arms`` animals."""
    compiled = compile_programs(programs)
    missing = [g for g in compiled.genes if g not in frame.expression.index]
    if missing:
        raise ValueError(f"{frame.cohort}: frozen genes absent from expression: {missing[:5]}")
    values = frame.expression.loc[list(compiled.genes)].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{frame.cohort}: non-finite expression in program genes")
    ref = np.flatnonzero(frame.metadata["condition"].isin(list(reference_arms)).to_numpy())
    if len(ref) < 2:
        raise ValueError(f"{frame.cohort}: reference needs at least two animals")
    scores = score_matrix(values, ref, compiled, method)
    if not np.all(np.isfinite(scores)):
        raise ValueError(f"{frame.cohort}: non-finite program score")
    return pd.DataFrame(scores, index=frame.metadata.index, columns=list(compiled.names))


# --------------------------------------------------------------------------- cell-means estimation


@dataclass(frozen=True)
class Layout:
    """Cells of the saturated model: every (block, arm) with at least one animal, block-major."""

    blocks: tuple[str, ...]
    arms: tuple[str, ...]
    cells: tuple[tuple[str, str], ...]

    @staticmethod
    def from_metadata(metadata: pd.DataFrame, arms: Sequence[str], blocks: Sequence[str] | None = None) -> "Layout":
        meta = metadata[metadata["condition"].isin(list(arms))]
        order = list(blocks) if blocks is not None else list(pd.unique(meta["block"].astype(str)))
        extra = set(meta["block"].astype(str)) - set(order)
        if extra:
            raise ValueError(f"blocks {sorted(extra)} not in the declared block order {order}")
        present = set(zip(meta["block"].astype(str), meta["condition"].astype(str)))
        cells = tuple((b, a) for b in order for a in arms if (b, a) in present)
        return Layout(tuple(order), tuple(arms), cells)

    def arm_blocks(self, arm: str) -> list[str]:
        return [b for b, a in self.cells if a == arm]


def cell_statistics(
    scores: np.ndarray, metadata: pd.DataFrame, layout: Layout
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[np.ndarray]]:
    """Cell means (C x P), HC3 variance of each cell mean s2/(n-1) (C x P), n (C), positions."""
    y = np.asarray(scores, dtype=float)
    if y.ndim == 1:
        y = y[:, None]
    cond = metadata["condition"].astype(str).to_numpy()
    block = metadata["block"].astype(str).to_numpy()
    means, variances, sizes, positions = [], [], [], []
    for b, arm in layout.cells:
        pos = np.flatnonzero((block == b) & (cond == arm))
        if len(pos) < 2:
            raise ValueError(f"cell {b}/{arm} needs at least two animals for HC3 (n={len(pos)})")
        cell = y[pos]
        mu = cell.mean(axis=0)
        s2 = cell.var(axis=0, ddof=1)
        means.append(mu)
        variances.append(s2 / (len(pos) - 1))
        sizes.append(len(pos))
        positions.append(pos)
    return np.vstack(means), np.vstack(variances), np.array(sizes), positions


def pair_vector(layout: Layout, x: str, y: str) -> np.ndarray:
    """theta_XY = mean over X's blocks of mu_Xb - mean over Y's blocks of mu_Yb (equal block weights).

    When X and Y share the blocks this is sum_b w_b (mu_Xb - mu_Yb) with w_b = 1/B.
    """
    vec = np.zeros(len(layout.cells))
    xb, yb = layout.arm_blocks(x), layout.arm_blocks(y)
    if not xb or not yb:
        raise ValueError(f"contrast {x}-{y}: an arm has no cell")
    for i, (b, arm) in enumerate(layout.cells):
        if arm == x:
            vec[i] += 1.0 / len(xb)
        if arm == y:
            vec[i] -= 1.0 / len(yb)
    return vec


def oriented_contrast_matrix(layout: Layout) -> np.ndarray:
    """Rows a, b, c, m on the cells (unoriented): theta_FG, theta_FV, theta_GV, theta_FV - theta_FG/2."""
    fg = pair_vector(layout, FLT, GC)
    fv = pair_vector(layout, FLT, VIV)
    gv = pair_vector(layout, GC, VIV)
    return np.vstack([fg, fv, gv, fv - 0.5 * fg])


@dataclass(frozen=True)
class ContrastEstimate:
    """Contrast estimates (K x P), full covariance (P x K x K), df and names."""

    names: tuple[str, ...]
    programs: tuple[str, ...]
    estimate: np.ndarray
    covariance: np.ndarray
    df: float
    n: int
    model: str

    def se(self) -> np.ndarray:
        return np.sqrt(np.einsum("pkk->kp", self.covariance))

    def table(self, ci_level: float = 0.95, *, extra: Mapping[str, object] | None = None) -> pd.DataFrame:
        se = self.se()
        q = float(_t_quantile(1.0 - (1.0 - ci_level) / 2.0, self.df))
        rows = []
        for k, name in enumerate(self.names):
            for p, program in enumerate(self.programs):
                est, s = float(self.estimate[k, p]), float(se[k, p])
                t = est / s if s > 0 else np.nan
                rows.append(
                    {
                        "program": program,
                        "contrast": name,
                        "estimate": est,
                        "standard_error": s,
                        "df": self.df,
                        "t": t,
                        "p_hc3": float(2.0 * stats.t.sf(abs(t), self.df)) if np.isfinite(t) else np.nan,
                        "ci_low": est - q * s,
                        "ci_high": est + q * s,
                        "ci_level": ci_level,
                        "n": self.n,
                        "model": self.model,
                        **(extra or {}),
                    }
                )
        return pd.DataFrame(rows)


def three_arm_contrasts(
    scores: pd.DataFrame,
    metadata: pd.DataFrame,
    orientation: Mapping[str, float],
    *,
    blocks: Sequence[str] | None = None,
) -> ContrastEstimate:
    """Saturated FLT/GC/VIV cell-means model; oriented a, b, c, m with HC3 covariance; df n - cells."""
    meta = metadata[metadata["condition"].isin(ARMS3)]
    layout = Layout.from_metadata(meta, ARMS3, blocks)
    y = scores.loc[meta.index].to_numpy(dtype=float)
    means, var, sizes, _ = cell_statistics(y, meta, layout)
    L = oriented_contrast_matrix(layout)
    s = np.array([float(orientation[p]) for p in scores.columns])
    est = (L @ means) * s[None, :]
    cov = np.einsum("kc,cp,lc->pkl", L, var, L)  # s^2 = 1
    n = int(sizes.sum())
    return ContrastEstimate(CONTRASTS, tuple(scores.columns), est, cov, float(n - len(layout.cells)), n, "cell_means_hc3")


def informative_gate(
    scores: pd.DataFrame,
    metadata: pd.DataFrame,
    orientation: Mapping[str, float],
    *,
    blocks: Sequence[str] | None = None,
    ci_level: float = 0.95,
) -> pd.DataFrame:
    """FLT/GC-only gate: HC3 CI of a (equal block weights) on df n_FLT + n_GC - n_cells excludes 0 upward."""
    meta = metadata[metadata["condition"].isin(REFERENCE_ARMS)]
    layout = Layout.from_metadata(meta, REFERENCE_ARMS, blocks)
    y = scores.loc[meta.index].to_numpy(dtype=float)
    means, var, sizes, _ = cell_statistics(y, meta, layout)
    vec = pair_vector(layout, FLT, GC)
    s = np.array([float(orientation[p]) for p in scores.columns])
    a = (vec @ means) * s
    se = np.sqrt((vec**2) @ var)
    df = float(sizes.sum() - len(layout.cells))
    q = float(_t_quantile(1.0 - (1.0 - ci_level) / 2.0, df))
    t = a / se
    table = pd.DataFrame(
        {
            "program": list(scores.columns),
            "a": a,
            "standard_error": se,
            "df": df,
            "t": t,
            "p_hc3": 2.0 * stats.t.sf(np.abs(t), df),
            "ci_low": a - q * se,
            "ci_high": a + q * se,
            "ci_level": ci_level,
            "n_flt": int(sizes[[i for i, c in enumerate(layout.cells) if c[1] == FLT]].sum()),
            "n_gc": int(sizes[[i for i, c in enumerate(layout.cells) if c[1] == GC]].sum()),
            "orientation": s,
        }
    )
    table["informative"] = table["ci_low"] > 0.0
    return table


def pair_contrast(
    scores: pd.DataFrame,
    metadata: pd.DataFrame,
    x: str,
    y: str,
    *,
    orientation: Mapping[str, float] | None = None,
    blocks: Sequence[str] | None = None,
) -> ContrastEstimate:
    """Two-arm cell-means contrast theta_XY (equal block weights within arm), HC3, df n - cells."""
    meta = metadata[metadata["condition"].isin([x, y])]
    layout = Layout.from_metadata(meta, (x, y), blocks)
    values = scores.loc[meta.index].to_numpy(dtype=float)
    means, var, sizes, _ = cell_statistics(values, meta, layout)
    vec = pair_vector(layout, x, y)
    s = np.ones(len(scores.columns)) if orientation is None else np.array([float(orientation[p]) for p in scores.columns])
    est = ((vec @ means) * s)[None, :]
    cov = ((vec**2) @ var)[:, None, None]
    n = int(sizes.sum())
    return ContrastEstimate((f"{x}-{y}",), tuple(scores.columns), est, cov, float(n - len(layout.cells)), n, "cell_means_hc3")


def covariate_contrasts(
    scores: pd.DataFrame,
    metadata: pd.DataFrame,
    covariates: pd.DataFrame,
    orientation: Mapping[str, float],
    *,
    blocks: Sequence[str] | None = None,
) -> ContrastEstimate:
    """Cell means + per-animal covariate(s), OLS with HC3 (``persistence.ols_hc3``); df n - p."""
    meta = metadata[metadata["condition"].isin(ARMS3)]
    layout = Layout.from_metadata(meta, ARMS3, blocks)
    cond = meta["condition"].astype(str).to_numpy()
    block = meta["block"].astype(str).to_numpy()
    design = np.column_stack([((block == b) & (cond == a)).astype(float) for b, a in layout.cells])
    cov_values = covariates.loc[meta.index].to_numpy(dtype=float)
    if cov_values.ndim == 1:
        cov_values = cov_values[:, None]
    if not np.all(np.isfinite(cov_values)):
        raise ValueError("covariate values must be finite for every analysed animal")
    X = np.column_stack([design, cov_values])
    fit = ols_hc3(X, scores.loc[meta.index].to_numpy(dtype=float))
    L = oriented_contrast_matrix(layout)
    L = np.column_stack([L, np.zeros((L.shape[0], cov_values.shape[1]))])
    s = np.array([float(orientation[p]) for p in scores.columns])
    est = (L @ fit.beta) * s[None, :]
    cov = np.einsum("kc,pcd,ld->pkl", L, fit.cov_hc3, L)
    return ContrastEstimate(
        CONTRASTS, tuple(scores.columns), est, cov, float(fit.df_resid), len(meta), "cell_means_plus_covariate_hc3"
    )


def rho_fieller(estimate: ContrastEstimate, levels: Sequence[float] = (0.90, 0.95)) -> pd.DataFrame:
    """rho = b / a with Fieller sets from the HC3 covariance (descriptive)."""
    ia, ib = estimate.names.index("a"), estimate.names.index("b")
    rows = []
    for p, program in enumerate(estimate.programs):
        a, b = float(estimate.estimate[ia, p]), float(estimate.estimate[ib, p])
        va, vb = float(estimate.covariance[p, ia, ia]), float(estimate.covariance[p, ib, ib])
        cab = float(estimate.covariance[p, ia, ib])
        row: dict[str, object] = {"program": program, "rho": b / a if a != 0 else np.nan, "cov_ab": cab, "df": estimate.df}
        for level in levels:
            low, high, bounded = fieller_ratio(a, va, b, vb, estimate.df, level, cov=cab)
            tag = f"{int(round(level * 100))}"
            row[f"rho_fieller{tag}_low"] = low
            row[f"rho_fieller{tag}_high"] = high
            row[f"rho_fieller{tag}_bounded"] = bool(bounded)
            row[f"rho_fieller{tag}"] = f"[{low:.4g}, {high:.4g}]" if bounded else "unbounded"
        rows.append(row)
    return pd.DataFrame(rows)


def contrast_hedges_g(
    score: pd.Series, metadata: pd.DataFrame, x: str, y: str, sign: float = 1.0
) -> dict[str, object]:
    """Per-block ``hedges_g(X, Y)`` combined by ``combine_fixed_effects``, multiplied by ``sign``."""
    strata = []
    for block, sub in metadata.groupby("block", sort=False):
        xs = score.loc[sub.index[sub["condition"] == x]]
        ys = score.loc[sub.index[sub["condition"] == y]]
        if len(xs) == 0 or len(ys) == 0:
            continue
        result = hedges_g(xs, ys)
        strata.append({"stratum": str(block), "estimate": result.estimate, "variance": result.variance})
    if not strata:
        raise ValueError(f"no block holds both {x} and {y}")
    table = pd.DataFrame(strata)
    pooled = combine_fixed_effects(table["estimate"], table["variance"])
    low, high = sorted((sign * pooled.ci_low, sign * pooled.ci_high))
    return {
        "estimate_g": sign * pooled.estimate,
        "variance": pooled.variance,
        "standard_error": pooled.standard_error,
        "ci_low": low,
        "ci_high": high,
        "q_within_mission": pooled.q,
        "n_strata": pooled.k,
        "strata": table,
    }


def pooled_fixed_effect(estimates: Sequence[float], variances: Sequence[float]) -> dict[str, float]:
    fit = combine_fixed_effects(estimates, variances)
    return {
        "estimate": fit.estimate,
        "variance": fit.variance,
        "standard_error": fit.standard_error,
        "ci_low": fit.ci_low,
        "ci_high": fit.ci_high,
        "z": fit.z,
        "p_normal": fit.p,
        "q": fit.q,
        "q_p": fit.q_p,
        "k": fit.k,
    }


# --------------------------------------------------------------------------- exact relabeling


@dataclass(frozen=True)
class RelabelingProblem:
    """Exact within-block relabeling of arms ``x`` and ``y``; every other animal keeps its label."""

    cohort: str
    pair: str
    x: str
    y: str
    values: np.ndarray  # genes (compiled order) x animals (frame order)
    labels: np.ndarray
    blocks: np.ndarray
    compiled: CompiledPrograms
    block_order: tuple[str, ...]
    reference_arms: tuple[str, ...] = REFERENCE_ARMS
    method: str = "mean"
    model_arms: tuple[str, ...] = ARMS3

    @property
    def pool(self) -> np.ndarray:
        return np.flatnonzero(np.isin(self.labels, [self.x, self.y]))

    def allocations(self):
        pool = self.pool
        observed = self.labels[pool] == self.x
        n_x = {str(b): int(np.sum(observed & (self.blocks[pool] == b))) for b in pd.unique(self.blocks[pool])}
        return enumerate_block_allocations(self.blocks[pool], n_x, observed=observed)

    def relabel(self, mask: np.ndarray) -> np.ndarray:
        labels = self.labels.copy()
        labels[self.pool] = np.where(np.asarray(mask, dtype=bool), self.x, self.y)
        return labels


def build_relabeling_problem(
    frame: ArmFrame,
    programs: Mapping[str, ProgramSpec],
    pair: str,
    *,
    blocks: Sequence[str],
    reference_arms: Sequence[str] = REFERENCE_ARMS,
    method: str = "mean",
) -> RelabelingProblem:
    x, y = PAIRS[pair]
    meta = frame.metadata[frame.metadata["condition"].isin(ARMS3)]
    compiled = compile_programs(programs)
    values = frame.expression.loc[list(compiled.genes), list(meta.index)].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{frame.cohort}: non-finite expression in program genes")
    return RelabelingProblem(
        cohort=frame.cohort,
        pair=pair,
        x=x,
        y=y,
        values=values,
        labels=meta["condition"].astype(str).to_numpy(),
        blocks=meta["block"].astype(str).to_numpy(),
        compiled=compiled,
        block_order=tuple(blocks),
        reference_arms=tuple(reference_arms),
        method=method,
    )


def _cell_design(labels: np.ndarray, blocks: np.ndarray, block_order: Sequence[str], arms: Sequence[str]):
    meta = pd.DataFrame({"condition": labels, "block": blocks})
    layout = Layout.from_metadata(meta, arms, block_order)
    design = np.column_stack([((blocks == b) & (labels == a)).astype(float) for b, a in layout.cells])
    return layout, design


def relabel_t_bruteforce(problem: RelabelingProblem, mask: np.ndarray) -> np.ndarray:
    """HC3 t of theta_xy for one allocation: production scorer + ``ols_hc3`` on the cell design."""
    labels = problem.relabel(mask)
    ref = np.flatnonzero(np.isin(labels, problem.reference_arms))
    scores = score_matrix(problem.values, ref, problem.compiled, problem.method)
    layout, design = _cell_design(labels, problem.blocks, problem.block_order, problem.model_arms)
    fit = ols_hc3(design, scores)
    vec = pair_vector(layout, problem.x, problem.y)
    est = vec @ fit.beta
    var = np.einsum("c,pcd,d->p", vec, fit.cov_hc3, vec)
    return est / np.sqrt(var)


def relabel_t_fast(problem: RelabelingProblem, masks: np.ndarray) -> np.ndarray:
    """Vectorized HC3 t of theta_xy for many allocations (mean scoring only).

    Genes are centred by their all-animal mean; per allocation the reference sums are
    S = S_fixed + R @ X_pool and the sums of squares likewise, sd uses ddof=1 and sd <= EPS
    gives weight 0 (the genewise rule); program score = (w / sd) @ X - (w / sd) . mean;
    theta and its HC3 variance come from cell means / variances of the relabelled pool.
    """
    if problem.method != "mean":
        raise ValueError("the vectorized path supports mean scoring only; use brute force")
    masks = np.atleast_2d(np.asarray(masks, dtype=bool))
    pool = problem.pool
    x_in, y_in = problem.x in problem.reference_arms, problem.y in problem.reference_arms
    xc = problem.values - problem.values.mean(axis=1, keepdims=True)
    others = np.setdiff1d(np.arange(problem.values.shape[1]), pool)
    fixed_ref = others[np.isin(problem.labels[others], problem.reference_arms)]
    s_fixed = xc[:, fixed_ref].sum(axis=1)
    q_fixed = (xc[:, fixed_ref] ** 2).sum(axis=1)
    xp = xc[:, pool]
    m = masks.astype(float)
    if x_in and y_in:
        r = np.ones_like(m)
    elif x_in:
        r = m
    elif y_in:
        r = 1.0 - m
    else:
        r = np.zeros_like(m)
    n_ref = len(fixed_ref) + r.sum(axis=1)
    if not np.all(n_ref == n_ref[0]):
        raise ContractError("reference size varies across allocations")
    n_ref = float(n_ref[0])
    total = s_fixed[None, :] + r @ xp.T
    squares = q_fixed[None, :] + r @ (xp**2).T
    mean = total / n_ref
    var = np.maximum((squares - n_ref * mean**2) / (n_ref - 1.0), 0.0)
    sd = np.sqrt(var)
    blocks_pool = problem.blocks[pool]
    block_ids = [b for b in pd.unique(blocks_pool)]
    weight_b = 1.0 / len(block_ids)
    out = np.empty((len(masks), len(problem.compiled.names)))
    for p, (rows, w) in enumerate(zip(problem.compiled.rows, problem.compiled.weights)):
        sdp = sd[:, rows]
        with np.errstate(divide="ignore", invalid="ignore"):
            ws = np.where(sdp > EPS, w[None, :] / sdp, 0.0)
        score = ws @ xp[rows] - np.sum(ws * mean[:, rows], axis=1, keepdims=True)  # chunk x pool
        theta = np.zeros(len(masks))
        variance = np.zeros(len(masks))
        for b in block_ids:
            pos = np.flatnonzero(blocks_pool == b)
            mb = masks[:, pos]
            sb = score[:, pos]
            kx = mb.sum(axis=1)
            ky = len(pos) - kx
            mean_x = np.sum(sb * mb, axis=1) / kx
            mean_y = np.sum(sb * ~mb, axis=1) / ky
            ss_x = np.sum(((sb - mean_x[:, None]) ** 2) * mb, axis=1)
            ss_y = np.sum(((sb - mean_y[:, None]) ** 2) * ~mb, axis=1)
            theta += weight_b * (mean_x - mean_y)
            variance += weight_b**2 * (ss_x / (kx - 1) / (kx - 1) + ss_y / (ky - 1) / (ky - 1))
        out[:, p] = theta / np.sqrt(variance)
    return out


@dataclass(frozen=True)
class RelabelingResult:
    """Exact p-values for one cohort x contrast; contract diagnostics included."""

    cohort: str
    pair: str
    programs: tuple[str, ...]
    t_obs: np.ndarray
    p_exact: np.ndarray
    p_family: np.ndarray
    family: tuple[str, ...]
    n_allocations: int
    path: str
    identity_max_abs_diff: float
    brute_force_max_abs_diff: float
    n_brute_force_checked: int

    def table(self) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "cohort": self.cohort,
                "pair": self.pair,
                "program": list(self.programs),
                "t_hc3_obs_unoriented": self.t_obs,
                "p_exact": self.p_exact,
                "p_family_max_t": self.p_family,
                "in_family": [p in self.family for p in self.programs],
                "n_allocations": self.n_allocations,
                "path": self.path,
                "identity_max_abs_diff": self.identity_max_abs_diff,
                "brute_force_max_abs_diff": self.brute_force_max_abs_diff,
                "n_brute_force_checked": self.n_brute_force_checked,
            }
        )


def exact_relabeling_test(
    problem: RelabelingProblem,
    t_obs: np.ndarray,
    *,
    expected_allocations: int | None,
    family: Sequence[str],
    n_brute_force_checks: int = 50,
    check_seed: int = 0,
    chunk: int = 4096,
    force_brute_force: bool = False,
    log: Callable[[str], None] | None = None,
) -> RelabelingResult:
    """p = #{|T*| >= |T_obs| - 1e-10 max(1,|T_obs|)} / N (identity included); family max-|T|.

    Asserts N == ``expected_allocations``, that the identity allocation reproduces ``t_obs``
    within 1e-10, and that brute force agrees with the vectorized path within 1e-10 on
    ``n_brute_force_checks`` random allocations. Median scoring always uses brute force.
    """
    allocations = problem.allocations()
    if not allocations.exact:
        raise ContractError(f"{problem.cohort}/{problem.pair}: allocation set is not exact")
    n_alloc = len(allocations.masks)
    if expected_allocations is not None and n_alloc != int(expected_allocations):
        raise ContractError(
            f"{problem.cohort}/{problem.pair}: {n_alloc} allocations, preregistered {expected_allocations}"
        )
    t_obs = np.asarray(t_obs, dtype=float)
    brute = force_brute_force or problem.method != "mean"
    masks = allocations.masks
    if brute:
        T = np.vstack([relabel_t_bruteforce(problem, row) for row in masks])
    else:
        T = np.vstack([relabel_t_fast(problem, masks[i : i + chunk]) for i in range(0, n_alloc, chunk)])
    identity = float(np.max(np.abs(T[allocations.observed_index] - t_obs)))
    if not identity <= CONTRACT_TOL:
        raise ContractError(f"{problem.cohort}/{problem.pair}: identity allocation differs from observed t by {identity:.3g}")
    rng = np.random.default_rng(check_seed)
    k = min(n_brute_force_checks, n_alloc)
    picks = rng.choice(n_alloc, size=k, replace=False)
    if brute and problem.method != "mean":
        diff, k = float("nan"), 0  # no vectorized path exists for median scoring
    elif brute:
        diff = float(np.max(np.abs(relabel_t_fast(problem, masks[picks]) - T[picks])))
    else:
        brute_rows = np.vstack([relabel_t_bruteforce(problem, masks[i]) for i in picks])
        diff = float(np.max(np.abs(brute_rows - T[picks])))
    if k and not diff <= CONTRACT_TOL:
        raise ContractError(f"{problem.cohort}/{problem.pair}: brute force differs from the vectorized path by {diff:.3g}")
    abs_obs = np.abs(t_obs)
    tol = TIE_RTOL * np.maximum(1.0, abs_obs)
    absT = np.abs(T)
    p_exact = np.count_nonzero(absT >= abs_obs[None, :] - tol[None, :], axis=0) / n_alloc
    names = list(problem.compiled.names)
    cols = [names.index(f) for f in family if f in names]
    p_family = np.full(len(names), np.nan)
    if cols:
        fam_max = absT[:, cols].max(axis=1)
        for c in cols:
            p_family[c] = np.count_nonzero(fam_max >= abs_obs[c] - tol[c]) / n_alloc
    if log is not None:
        log(f"  {problem.cohort} {problem.pair}: N={n_alloc} ({'brute force' if brute else 'vectorized'}), "
            f"identity diff {identity:.2e}, brute-force diff {diff:.2e}")
    return RelabelingResult(
        cohort=problem.cohort,
        pair=problem.pair,
        programs=tuple(names),
        t_obs=t_obs,
        p_exact=p_exact,
        p_family=p_family,
        family=tuple(f for f in family if f in names),
        n_allocations=n_alloc,
        path="brute_force" if brute else "vectorized",
        identity_max_abs_diff=identity,
        brute_force_max_abs_diff=diff,
        n_brute_force_checked=k,
    )


def observed_pair_t(scores: pd.DataFrame, metadata: pd.DataFrame, pair: str, blocks: Sequence[str]) -> np.ndarray:
    """Unoriented HC3 t of theta_xy in the 3-arm cell-means model (the permutation statistic)."""
    x, y = PAIRS[pair]
    meta = metadata[metadata["condition"].isin(ARMS3)]
    layout = Layout.from_metadata(meta, ARMS3, blocks)
    means, var, _, _ = cell_statistics(scores.loc[meta.index].to_numpy(dtype=float), meta, layout)
    vec = pair_vector(layout, x, y)
    return (vec @ means) / np.sqrt((vec**2) @ var)


def allocation_count(n_x: Sequence[int], n_y: Sequence[int]) -> int:
    """prod_b C(n_xb + n_yb, n_xb)."""
    return int(np.prod([math.comb(a + b, a) for a, b in zip(n_x, n_y)], dtype=object))


# --------------------------------------------------------------------------- technical QC


QC_RENAME = {
    "n_flight": "n_x",
    "n_control": "n_y",
    "mean_flight": "mean_x",
    "mean_control": "mean_y",
}


def technical_qc_pairs(frame: ArmFrame, pairs: Sequence[tuple[str, str]], cohort: str | None = None) -> pd.DataFrame:
    """v15 technical-QC rule (``analysis.technical_qc_audit``) for any arm pair, strata pooled.

    Each pair is relabelled X -> FLT, Y -> GC on a throwaway MissionData so the frozen audit code
    runs unchanged; output columns are renamed to n_x/n_y/mean_x/mean_y.
    """
    rows = []
    for x, y in pairs:
        meta = frame.metadata[frame.metadata["condition"].isin([x, y])]
        if meta.empty or (meta["condition"] == x).sum() < 2 or (meta["condition"] == y).sum() < 2:
            raise ValueError(f"{frame.cohort}: QC pair {x}-{y} needs >= 2 animals per arm")
        relabeled = meta.assign(condition=meta["condition"].map({x: FLT, y: GC}))
        data = MissionData(
            mission=cohort or frame.cohort,
            expression=frame.expression.loc[:, []],
            counts=frame.counts.loc[:, []],
            metadata=relabeled,
            qc=frame.qc.loc[meta.index],
            context=frame.context,
        )
        audit = technical_qc_audit({data.mission: data}).rename(columns=QC_RENAME)
        audit.insert(1, "pair", f"{x}-{y}")
        audit.insert(2, "arm_x", x)
        audit.insert(3, "arm_y", y)
        rows.append(audit)
    return pd.concat(rows, ignore_index=True).rename(columns={"mission": "cohort"})


def qc_flags(audit: pd.DataFrame, pairs: Sequence[str]) -> tuple[bool, list[str]]:
    """(primary-metric flag on any listed pair, sorted secondary metrics flagged on any listed pair)."""
    sub = audit[audit["pair"].isin(list(pairs)) & audit["evaluable"].astype(bool)]
    flagged = sub[sub["imbalance_flag"].astype(bool)]
    primary = bool((flagged["metric"] == PRIMARY_QC_METRIC).any())
    secondary = sorted(set(flagged.loc[flagged["metric"] != PRIMARY_QC_METRIC, "metric"]))
    return primary, secondary


# --------------------------------------------------------------------------- classification


@dataclass(frozen=True)
class Clause:
    """One atomic condition: CI bound vs 0, CI includes 0, exact p < alpha, or otherwise."""

    kind: str  # "bound" | "includes0" | "p" | "otherwise"
    contrast: str = ""
    bound: str = ""  # lower | upper
    op: str = ""  # > | <

    def text(self) -> str:
        if self.kind == "bound":
            return f"{self.contrast} CI {self.bound} {self.op} 0"
        if self.kind == "includes0":
            return f"{self.contrast} CI includes 0"
        if self.kind == "p":
            return f"p({self.contrast}) < alpha"
        return "otherwise"


@dataclass(frozen=True)
class ProgramRule:
    """Program label condition over the votes."""

    kind: str  # "no_vote" | "conjunction" | "every" | "otherwise"
    at_least_one: tuple[str, ...] = ()
    none_of: tuple[str, ...] = ()
    not_labels: tuple[str, ...] = ()
    every: str = ""
    min_votes: int = 0


@dataclass(frozen=True)
class ClassificationRules:
    """Machine form of ``classification`` (read from the preregistration at run time)."""

    alpha: float
    ci_level: float
    mission_precedence: tuple[str, ...]
    mission_rules: Mapping[str, tuple[Clause, ...]]
    gating_labels: tuple[str, ...]
    sublabels: Mapping[str, tuple[str | None, Clause]]
    program_precedence: tuple[str, ...]
    program_rules: Mapping[str, ProgramRule]
    paper_precedence: tuple[str, ...]
    retain_label: str
    deviate_label: str
    text: Mapping[str, object] = field(default_factory=dict)

    def as_dict(self) -> dict[str, object]:
        return {
            "alpha": self.alpha,
            "ci_level": self.ci_level,
            "mission_precedence": list(self.mission_precedence),
            "mission_rules": {k: [c.text() for c in v] for k, v in self.mission_rules.items()},
            "gating_labels": list(self.gating_labels),
            "sublabels": {k: {"on": on, "clause": c.text()} for k, (on, c) in self.sublabels.items()},
            "program_precedence": list(self.program_precedence),
            "program_rules": {k: vars(v) for k, v in self.program_rules.items()},
            "paper_precedence": list(self.paper_precedence),
        }


NOT_EVALUABLE_TECHNICAL = "NOT_EVALUABLE_TECHNICAL"
NOT_INFORMATIVE = "NOT_INFORMATIVE"
FLT_RETAINS = "FLT_RETAINS_VS_VIV"
GC_DEVIATES = "GC_DEVIATES_FROM_VIV"
ROBUST_FAMILY = ("COMPARATOR_ROBUST", "COMPARATOR_ROBUST_ONE_MISSION")
GC_FAMILY = ("GC_DEPENDENT", "GC_DEPENDENT_ONE_MISSION")
PAPER_PRECEDENCE = ("GC_DEPENDENT_CAVEAT", "COMPARATOR_ROBUST", "COMPARATOR_ROBUST_ONE_MISSION", "UNRESOLVED")
PAPER_RULE_SENTENCES = (
    "COMPARATOR_ROBUST only if both primary programs are COMPARATOR_ROBUST",
    "COMPARATOR_ROBUST_ONE_MISSION if both primaries are COMPARATOR_ROBUST or COMPARATOR_ROBUST_ONE_MISSION "
    "and at least one is ONE_MISSION",
    "GC_DEPENDENT_CAVEAT if either primary is GC_DEPENDENT or GC_DEPENDENT_ONE_MISSION",
    "Otherwise UNRESOLVED",
)
PAIR_TOKENS = {"FLT-VIV": "FLT_VIV", "GC-VIV": "GC_VIV", "FLT-GC": "FLT_GC"}

_COMMENT = re.compile(r"\s+\([^()]*\s[^()]*\)")


def _norm(text: object) -> str:
    return " ".join(str(text).split())


def _parse_clause(text: str, label: str) -> Clause:
    t = _norm(text)
    match = re.fullmatch(r"(a|b|c|m) CI (lower|upper) (>|<) 0", t)
    if match:
        return Clause("bound", match.group(1), match.group(2), match.group(3))
    match = re.fullmatch(r"(a|b|c|m) CI includes 0", t)
    if match:
        return Clause("includes0", match.group(1))
    match = re.fullmatch(r"(?:exact )?p\((FLT-VIV|GC-VIV|FLT-GC)\) < alpha", t)
    if match:
        return Clause("p", PAIR_TOKENS[match.group(1)])
    if t == "otherwise":
        return Clause("otherwise")
    raise RuleParseError(f"{label}: cannot parse clause {text!r}")


def parse_mission_rule(text: object, label: str) -> tuple[Clause, ...]:
    stripped = _COMMENT.sub("", _norm(text))
    parts = [p for p in re.split(r"\s+AND\s+|;", stripped) if p.strip()]
    if not parts:
        raise RuleParseError(f"{label}: empty rule")
    clauses = tuple(_parse_clause(p, label) for p in parts)
    if any(c.kind == "otherwise" for c in clauses) and len(clauses) != 1:
        raise RuleParseError(f"{label}: 'otherwise' must stand alone")
    return clauses


def _parse_program_rule(text: object, label: str, labels: set[str]) -> ProgramRule:
    t = _norm(text)
    if t == "no vote":
        return ProgramRule("no_vote")
    if re.match(r"^otherwise(\W|$)", t):
        return ProgramRule("otherwise")
    match = re.fullmatch(r"every vote (\w+), with at least (\d+) votes", t)
    if match:
        if match.group(1) not in labels:
            raise RuleParseError(f"{label}: unknown mission label {match.group(1)!r}")
        return ProgramRule("every", every=match.group(1), min_votes=int(match.group(2)))
    not_labels: list[str] = []
    paren = re.search(r"\s*\(and not (\w+)\)\s*$", t)
    if paren:
        not_labels.append(paren.group(1))
        t = t[: paren.start()]
    at_least, none = [], []
    for part in re.split(r"\s+and\s+", t):
        m1 = re.fullmatch(r"at least one (\w+)", part)
        m2 = re.fullmatch(r"no (\w+)", part)
        if m1 and m1.group(1) in labels:
            at_least.append(m1.group(1))
        elif m2 and m2.group(1) in labels:
            none.append(m2.group(1))
        else:
            raise RuleParseError(f"{label}: cannot parse program clause {part!r}")
    return ProgramRule("conjunction", at_least_one=tuple(at_least), none_of=tuple(none), not_labels=tuple(not_labels))


def parse_classification(prereg: Mapping[str, object]) -> ClassificationRules:
    """Strict parse of ``classification``; anything outside the grammar raises RuleParseError."""
    block = prereg.get("classification")
    if not isinstance(block, Mapping):
        raise RuleParseError("preregistration has no 'classification' mapping")
    alpha = float(block["alpha"])
    ci_level = float(block["ci_level"])
    precedence = tuple(str(x) for x in block["mission_precedence"])
    gating = (NOT_EVALUABLE_TECHNICAL, NOT_INFORMATIVE)
    if precedence[:2] != gating:
        raise RuleParseError(f"mission_precedence must start with {gating}; found {precedence[:2]}")
    labels_block = block["mission_labels"]
    if set(labels_block) != set(precedence[2:]) or len(precedence) != len(set(precedence)):
        raise RuleParseError("mission_labels keys must equal mission_precedence minus the two gating labels")
    rules = {label: parse_mission_rule(labels_block[label], label) for label in precedence[2:]}
    if rules[precedence[-1]] != (Clause("otherwise"),):
        raise RuleParseError("the last mission label must be the 'otherwise' catch-all")
    for label in (FLT_RETAINS, GC_DEVIATES):
        if label not in rules:
            raise RuleParseError(f"mission label {label} is required")
    sublabels: dict[str, tuple[str | None, Clause]] = {}
    for name, text in (block.get("mission_sublabels") or {}).items():
        t = _COMMENT.sub("", _norm(text))
        match = re.fullmatch(r"on (\w+) when (.+)", t)
        if match:
            if match.group(1) not in precedence:
                raise RuleParseError(f"sublabel {name}: unknown label {match.group(1)!r}")
            sublabels[str(name)] = (match.group(1), _parse_clause(match.group(2), name))
            continue
        match = re.fullmatch(r"any label when (.+)", t)
        if match:
            sublabels[str(name)] = (None, _parse_clause(match.group(1), name))
            continue
        raise RuleParseError(f"sublabel {name}: cannot parse {text!r}")
    program_precedence = tuple(str(x) for x in block["program_precedence"])
    program_block = block["program_labels"]
    if set(program_block) != set(program_precedence):
        raise RuleParseError("program_labels keys must equal program_precedence")
    program_rules = {
        label: _parse_program_rule(program_block[label], label, set(precedence) | set(program_precedence))
        for label in program_precedence
    }
    if program_rules[program_precedence[-1]].kind != "otherwise":
        raise RuleParseError("the last program label must be the 'otherwise' catch-all")
    paper = block.get("paper_verdict") or {}
    paper_precedence = tuple(str(x) for x in paper.get("precedence", ()))
    if paper_precedence != PAPER_PRECEDENCE:
        raise RuleParseError(f"paper_verdict.precedence must be {PAPER_PRECEDENCE}; found {paper_precedence}")
    rule_text = _norm(paper.get("rule", ""))
    for sentence in PAPER_RULE_SENTENCES:
        if _norm(sentence) not in rule_text:
            raise RuleParseError(f"paper_verdict.rule does not contain the supported sentence {sentence!r}")
    for label in ROBUST_FAMILY + GC_FAMILY:
        if label not in program_precedence:
            raise RuleParseError(f"program label {label} is required")
    return ClassificationRules(
        alpha=alpha,
        ci_level=ci_level,
        mission_precedence=precedence,
        mission_rules=rules,
        gating_labels=gating,
        sublabels=sublabels,
        program_precedence=program_precedence,
        program_rules=program_rules,
        paper_precedence=paper_precedence,
        retain_label=FLT_RETAINS,
        deviate_label=GC_DEVIATES,
        text={"mission_labels": dict(labels_block), "program_labels": dict(program_block), "paper_rule": paper.get("rule")},
    )


MISSION_INPUTS = (
    "technical",
    "informative",
    *(f"{kind}_{c}" for c in CONTRASTS for kind in ("est", "se", "df")),
    "p_FLT_VIV",
    "p_GC_VIV",
    "p_FLT_GC",
)


def classify_missions(
    values: Mapping[str, object], rules: ClassificationRules, *, permutation_leg: bool = True
) -> dict[str, np.ndarray]:
    """Vectorized mission labels (single source of truth for the run and the power simulation).

    Inputs are oriented contrasts. ``label`` follows ``mission_precedence`` (technical flag,
    informative gate, then the parsed labels); ``descriptive_label`` is the same evaluation
    without the two gates (reported, never a vote). With ``permutation_leg=False`` every
    exact-p clause counts as satisfied (HC3-only label: power simulation, S3/S5/S7).
    """
    missing = [k for k in MISSION_INPUTS if k not in values and not k.startswith("p_")]
    if missing:
        raise KeyError(f"classifier inputs missing: {missing}")
    arrays = {k: np.atleast_1d(np.asarray(values[k], dtype=float)) for k in MISSION_INPUTS if k in values}
    n = max(len(v) for v in arrays.values())
    arr = {k: np.broadcast_to(v, (n,)) for k, v in arrays.items()}
    if permutation_leg:
        for k in ("p_FLT_VIV", "p_GC_VIV"):
            if k not in arr:
                raise KeyError(f"classifier input {k} missing (permutation leg requested)")
    lo, hi = {}, {}
    for c in CONTRASTS:
        q = _t_quantile(1.0 - (1.0 - rules.ci_level) / 2.0, arr[f"df_{c}"])
        lo[c] = arr[f"est_{c}"] - q * arr[f"se_{c}"]
        hi[c] = arr[f"est_{c}"] + q * arr[f"se_{c}"]

    def holds(clause: Clause) -> np.ndarray:
        with np.errstate(invalid="ignore"):
            if clause.kind == "bound":
                value = lo[clause.contrast] if clause.bound == "lower" else hi[clause.contrast]
                return value > 0.0 if clause.op == ">" else value < 0.0
            if clause.kind == "includes0":
                return (lo[clause.contrast] <= 0.0) & (hi[clause.contrast] >= 0.0)
            if clause.kind == "p":
                if not permutation_leg:
                    return np.ones(n, dtype=bool)
                return np.asarray(arr[f"p_{clause.contrast}"]) < rules.alpha
            return np.ones(n, dtype=bool)

    satisfied = {}
    for label, clauses in rules.mission_rules.items():
        ok = np.ones(n, dtype=bool)
        for clause in clauses:
            ok &= holds(clause)
        satisfied[label] = ok
    descriptive = np.full(n, rules.mission_precedence[-1], dtype=object)
    for label in reversed(rules.mission_precedence[2:]):
        descriptive = np.where(satisfied[label], label, descriptive)
    label = descriptive.copy()
    label = np.where(arr["informative"] > 0, label, NOT_INFORMATIVE)
    label = np.where(arr["technical"] > 0, NOT_EVALUABLE_TECHNICAL, label)
    def attach(target: np.ndarray) -> np.ndarray:
        # A sublabel whose rule names a label ("on X when ...") attaches only where ``target``
        # is X; "any label" sublabels attach whatever the label.
        subs = np.full(n, "", dtype=object)
        for name, (on, clause) in rules.sublabels.items():
            applies = holds(clause) & (np.ones(n, dtype=bool) if on is None else (target == on))
            subs = np.where(applies, np.where(subs == "", name, subs + "|" + name), subs)
        return subs

    out: dict[str, np.ndarray] = {
        "label": label,
        "descriptive_label": descriptive,
        "sublabels": attach(label),  # matched against the governing label
        "descriptive_sublabels": attach(descriptive),  # matched against the descriptive label
    }
    for c in CONTRASTS:
        out[f"ci_low_{c}"] = lo[c]
        out[f"ci_high_{c}"] = hi[c]
    return out


def classify_program(mission_labels: Sequence[np.ndarray], rules: ClassificationRules) -> dict[str, np.ndarray]:
    """Program label from the decision missions' governing labels (votes exclude gating labels)."""
    stack = np.vstack([np.atleast_1d(np.asarray(m, dtype=object)) for m in mission_labels])
    voting = ~np.isin(stack, rules.gating_labels)
    n_votes = voting.sum(axis=0)

    def count(label: str) -> np.ndarray:
        return ((stack == label) & voting).sum(axis=0)

    n = stack.shape[1]
    decided = np.full(n, "", dtype=object)
    for label in rules.program_precedence:
        rule = rules.program_rules[label]
        if rule.kind == "no_vote":
            ok = n_votes == 0
        elif rule.kind == "every":
            ok = (count(rule.every) == n_votes) & (n_votes >= rule.min_votes)
        elif rule.kind == "conjunction":
            ok = np.ones(n, dtype=bool)
            for lab in rule.at_least_one:
                ok &= count(lab) >= 1
            for lab in rule.none_of:
                ok &= count(lab) == 0
            for lab in rule.not_labels:
                ok &= decided != lab
        else:
            ok = np.ones(n, dtype=bool)
        decided = np.where((decided == "") & ok, label, decided)
    sublabels = np.array(
        [
            "|".join(str(v) for v, keep in zip(stack[:, j], voting[:, j]) if keep) if decided[j] == rules.program_precedence[-1] else ""
            for j in range(n)
        ],
        dtype=object,
    )
    return {"label": decided, "n_votes": n_votes, "sublabels": sublabels}


def paper_verdict(primary_labels: Sequence[np.ndarray], rules: ClassificationRules) -> np.ndarray:
    """Asymmetric verdict: robustness needs both primaries, a caveat needs one (prereg rule)."""
    stack = np.vstack([np.atleast_1d(np.asarray(m, dtype=object)) for m in primary_labels])
    caveat = np.isin(stack, GC_FAMILY).any(axis=0)
    robust = (stack == ROBUST_FAMILY[0]).all(axis=0)
    robust_one = np.isin(stack, ROBUST_FAMILY).all(axis=0) & (stack == ROBUST_FAMILY[1]).any(axis=0)
    verdict = np.full(stack.shape[1], "UNRESOLVED", dtype=object)
    verdict = np.where(robust_one, "COMPARATOR_ROBUST_ONE_MISSION", verdict)
    verdict = np.where(robust, "COMPARATOR_ROBUST", verdict)
    verdict = np.where(caveat, "GC_DEPENDENT_CAVEAT", verdict)
    return verdict


def mission_values(estimate: ContrastEstimate, program: str, *, technical: bool, informative: bool,
                   p: Mapping[str, float] | None = None) -> dict[str, float]:
    """Classifier inputs for one program from a fitted ContrastEstimate."""
    j = estimate.programs.index(program)
    se = estimate.se()
    out: dict[str, float] = {"technical": float(technical), "informative": float(informative)}
    for k, c in enumerate(estimate.names):
        out[f"est_{c}"] = float(estimate.estimate[k, j])
        out[f"se_{c}"] = float(se[k, j])
        out[f"df_{c}"] = float(estimate.df)
    for key, value in (p or {}).items():
        out[f"p_{key}"] = float(value)
    return out


# --------------------------------------------------------------------------- power simulation


@dataclass(frozen=True)
class PowerCohort:
    """Observed FLT/GC per-animal scores of one decision mission (headline programs)."""

    mission: str
    blocks: tuple[str, ...]
    programs: tuple[str, ...]
    orientation: np.ndarray  # P
    flt: Mapping[str, np.ndarray]  # block -> n x P
    gc: Mapping[str, np.ndarray]
    n_viv: Mapping[str, int]

    @staticmethod
    def from_scores(mission: str, scores: pd.DataFrame, metadata: pd.DataFrame, blocks: Sequence[str],
                    orientation: Mapping[str, float], n_viv: Mapping[str, int]) -> "PowerCohort":
        flt, gc = {}, {}
        for b in blocks:
            sel = metadata["block"] == b
            flt[b] = scores.loc[metadata.index[sel & (metadata["condition"] == FLT)]].to_numpy(dtype=float)
            gc[b] = scores.loc[metadata.index[sel & (metadata["condition"] == GC)]].to_numpy(dtype=float)
        return PowerCohort(mission, tuple(blocks), tuple(scores.columns),
                           np.array([float(orientation[p]) for p in scores.columns]), flt, gc, dict(n_viv))

    def a_obs(self) -> np.ndarray:
        """Oriented equal-weight FLT-GC difference (score units)."""
        diff = np.mean([self.flt[b].mean(axis=0) - self.gc[b].mean(axis=0) for b in self.blocks], axis=0)
        return diff * self.orientation

    def pooled_sd(self) -> np.ndarray:
        """Pooled within-cell SD over the FLT and GC cells (one value per program)."""
        ss = sum(((c - c.mean(axis=0)) ** 2).sum(axis=0) for d in (self.flt, self.gc) for c in d.values())
        df = sum(len(c) - 1 for d in (self.flt, self.gc) for c in d.values())
        return np.sqrt(ss / df)

    def cell_sd(self, arm: str, block: str) -> np.ndarray:
        cells = self.flt if arm == FLT else self.gc
        return cells[block].std(axis=0, ddof=1)

    def correlation(self) -> np.ndarray:
        """Pooled within-cell correlation of the programs over the FLT and GC cells."""
        resid = np.vstack([c - c.mean(axis=0) for d in (self.flt, self.gc) for c in d.values()])
        cov = resid.T @ resid
        d = np.sqrt(np.diag(cov))
        return cov / np.outer(d, d)


def _draw(rng: np.random.Generator, reps: int, n: int, mean: np.ndarray, sd: np.ndarray, chol: np.ndarray) -> np.ndarray:
    """reps x n x P multivariate normal with per-program SD and correlation Cholesky factor."""
    z = rng.standard_normal((reps, n, len(mean))) @ chol.T
    return mean[None, None, :] + z * sd[None, None, :]


def _cells_from_draws(cells: Mapping[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For draws reps x n x P per block: means, HC3 var (reps x B x P), n (B)."""
    means = np.stack([c.mean(axis=1) for c in cells.values()], axis=1)
    var = np.stack([c.var(axis=1, ddof=1) / (c.shape[1] - 1) for c in cells.values()], axis=1)
    sizes = np.array([c.shape[1] for c in cells.values()])
    return means, var, sizes


def _fixed_cells(cells: Mapping[str, np.ndarray], reps: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    means = np.stack([c.mean(axis=0) for c in cells.values()], axis=0)[None].repeat(reps, axis=0)
    var = np.stack([c.var(axis=0, ddof=1) / (len(c) - 1) for c in cells.values()], axis=0)[None].repeat(reps, axis=0)
    sizes = np.array([len(c) for c in cells.values()])
    return means, var, sizes


def simulated_values(flt, gc, viv, orientation: np.ndarray, ci_level: float) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """Classifier inputs (reps x P per key) from per-arm (means, var, sizes) of B blocks each."""
    (mf, vf, nf), (mg, vg, ng), (mv, vv, nv) = flt, gc, viv
    B = mf.shape[1]
    w = 1.0 / B
    theta_fg = w * (mf - mg).sum(axis=1)
    theta_fv = w * (mf - mv).sum(axis=1)
    theta_gv = w * (mg - mv).sum(axis=1)
    var_f, var_g, var_v = (w**2) * vf.sum(axis=1), (w**2) * vg.sum(axis=1), (w**2) * vv.sum(axis=1)
    s = orientation[None, :]
    est = {"a": s * theta_fg, "b": s * theta_fv, "c": s * theta_gv}
    est["m"] = est["b"] - 0.5 * est["a"]
    se = {
        "a": np.sqrt(var_f + var_g),
        "b": np.sqrt(var_f + var_v),
        "c": np.sqrt(var_g + var_v),
        "m": np.sqrt(0.25 * var_f + 0.25 * var_g + var_v),  # m = s(0.5 F + 0.5 G - V)
    }
    df3 = float(nf.sum() + ng.sum() + nv.sum() - 3 * B)
    df_gate = float(nf.sum() + ng.sum() - 2 * B)
    q = float(_t_quantile(1.0 - (1.0 - ci_level) / 2.0, df_gate))
    informative = (est["a"] - q * se["a"]) > 0.0
    values: dict[str, np.ndarray] = {}
    for c in CONTRASTS:
        values[f"est_{c}"] = est[c]
        values[f"se_{c}"] = se[c]
        values[f"df_{c}"] = np.full_like(est[c], df3)
    return values, informative


POWER_COLUMNS = ("simulation", "scenario", "viv_sd_multiplier", "a_multiplier", "c_over_a")


def power_scenarios() -> list[dict[str, object]]:
    """Preregistered scenarios: conditional (sd x1, x1.5) and unconditional (a x1, x0.5; VIV sd x1, x1.5)."""
    scenarios = []
    for mult in (1.0, 1.5):
        for k_c in (0.0, -0.5, -1.0):
            scenarios.append({"simulation": "conditional", "viv_sd_multiplier": mult, "a_multiplier": 1.0, "c_over_a": k_c})
    for k_a in (1.0, 0.5):
        for mult in (1.0, 1.5):
            for k_c in (0.0, -0.5, -1.0):
                scenarios.append({"simulation": "unconditional", "viv_sd_multiplier": mult, "a_multiplier": k_a, "c_over_a": k_c})
    for i, s in enumerate(scenarios):
        s["scenario"] = f"{s['simulation']}|a{s['a_multiplier']:g}|c{s['c_over_a']:g}a|sd{s['viv_sd_multiplier']:g}"
    return scenarios


def simulate_mission(
    cohort: PowerCohort,
    scenario: Mapping[str, object],
    reps: int,
    seed: np.random.SeedSequence,
    rules: ClassificationRules,
    observed_informative: np.ndarray,
) -> dict[str, np.ndarray]:
    """One mission x scenario: reps x P mission labels (HC3 legs only, programs drawn jointly)."""
    rng = np.random.default_rng(seed)
    P = len(cohort.programs)
    s = cohort.orientation
    a_obs = cohort.a_obs()
    corr = cohort.correlation()
    chol = np.linalg.cholesky(corr + 1e-12 * np.eye(P))
    mult = float(scenario["viv_sd_multiplier"])
    k_a = float(scenario["a_multiplier"])
    k_c = float(scenario["c_over_a"])
    if scenario["simulation"] == "conditional":
        a_true = a_obs
        c_true = k_c * a_true
        sd = cohort.pooled_sd() * mult
        viv = {b: _draw(rng, reps, cohort.n_viv[b], cohort.gc[b].mean(axis=0) - s * c_true, sd, chol) for b in cohort.blocks}
        flt_cells = _fixed_cells(cohort.flt, reps)
        gc_cells = _fixed_cells(cohort.gc, reps)
        informative = np.broadcast_to(observed_informative[None, :], (reps, P))
    else:
        a_true = k_a * a_obs
        c_true = k_c * a_true
        flt_draw, gc_draw, viv = {}, {}, {}
        for b in cohort.blocks:
            g_mean = cohort.gc[b].mean(axis=0)
            f_mean = g_mean + k_a * (cohort.flt[b].mean(axis=0) - g_mean)
            gc_draw[b] = _draw(rng, reps, len(cohort.gc[b]), g_mean, cohort.cell_sd(GC, b), chol)
            flt_draw[b] = _draw(rng, reps, len(cohort.flt[b]), f_mean, cohort.cell_sd(FLT, b), chol)
            viv[b] = _draw(rng, reps, cohort.n_viv[b], g_mean - s * c_true, cohort.cell_sd(GC, b) * mult, chol)
        flt_cells = _cells_from_draws(flt_draw)
        gc_cells = _cells_from_draws(gc_draw)
        informative = None
    viv_cells = _cells_from_draws(viv)
    values, sim_informative = simulated_values(flt_cells, gc_cells, viv_cells, s, rules.ci_level)
    if informative is None:
        informative = sim_informative
    labels = np.empty((reps, P), dtype=object)
    descriptive = np.empty((reps, P), dtype=object)
    for p in range(P):
        inputs = {k: v[:, p] for k, v in values.items()}
        inputs["technical"] = np.zeros(reps)
        inputs["informative"] = informative[:, p].astype(float)
        out = classify_missions(inputs, rules, permutation_leg=False)
        labels[:, p] = out["label"]
        descriptive[:, p] = out["descriptive_label"]
    return {"label": labels, "descriptive_label": descriptive, "informative": np.asarray(informative)}


def simulate_power(
    cohorts: Sequence[PowerCohort],
    rules: ClassificationRules,
    observed_informative: Mapping[str, np.ndarray],
    *,
    reps: int,
    seed: int,
    primary: Sequence[str],
) -> dict[str, pd.DataFrame]:
    """Preregistered power simulation (FLT/GC inputs only).

    Streams: ``SeedSequence(seed).spawn(n_missions)``, each mission's child spawned once per
    scenario; the headline programs of a mission are drawn jointly (pooled within-cell
    correlation) so program and paper-verdict probabilities respect their dependence.
    """
    scenarios = power_scenarios()
    root = np.random.SeedSequence(seed)
    mission_seeds = root.spawn(len(cohorts))
    scenario_seeds = [child.spawn(len(scenarios)) for child in mission_seeds]
    programs = cohorts[0].programs
    if any(c.programs != programs for c in cohorts):
        raise ValueError("every power cohort must carry the same programs in the same order")
    mission_rows, program_rows, paper_rows, summary_rows = [], [], [], []
    for j, scenario in enumerate(scenarios):
        meta = {k: scenario[k] for k in POWER_COLUMNS}
        per_mission = {}
        for i, cohort in enumerate(cohorts):
            sim = simulate_mission(cohort, scenario, reps, scenario_seeds[i][j], rules, observed_informative[cohort.mission])
            per_mission[cohort.mission] = sim
            for p, program in enumerate(programs):
                for kind in ("label", "descriptive_label"):
                    counts = pd.Series(sim[kind][:, p]).value_counts()
                    for label in rules.mission_precedence:
                        mission_rows.append({**meta, "mission": cohort.mission, "program": program, "label_kind": kind,
                                             "label": label, "probability": float(counts.get(label, 0)) / reps})
                mission_rows.append({**meta, "mission": cohort.mission, "program": program, "label_kind": "informative",
                                     "label": "INFORMATIVE", "probability": float(np.mean(sim["informative"][:, p]))})
        program_labels = {}
        for p, program in enumerate(programs):
            prog = classify_program([per_mission[c.mission]["label"][:, p] for c in cohorts], rules)
            program_labels[program] = prog["label"]
            counts = pd.Series(prog["label"]).value_counts()
            for label in rules.program_precedence:
                program_rows.append({**meta, "program": program, "label": label, "probability": float(counts.get(label, 0)) / reps})
            summary_rows.append({
                **meta, "target": program,
                "p_robust_family": float(np.mean(np.isin(prog["label"], ROBUST_FAMILY))),
                "p_gc_dependent_family": float(np.mean(np.isin(prog["label"], GC_FAMILY))),
                "p_decisive": float(np.mean(np.isin(prog["label"], ROBUST_FAMILY + GC_FAMILY))),
                "p_conflicting": float(np.mean(prog["label"] == "CONFLICTING")),
            })
        verdict = paper_verdict([program_labels[p] for p in primary], rules)
        counts = pd.Series(verdict).value_counts()
        for label in rules.paper_precedence:
            paper_rows.append({**meta, "label": label, "probability": float(counts.get(label, 0)) / reps})
        summary_rows.append({
            **meta, "target": "paper_verdict",
            "p_robust_family": float(np.mean(np.isin(verdict, ROBUST_FAMILY))),
            "p_gc_dependent_family": float(np.mean(verdict == "GC_DEPENDENT_CAVEAT")),
            "p_decisive": float(np.mean(verdict != "UNRESOLVED")),
            "p_conflicting": np.nan,
        })
    summary = pd.DataFrame(summary_rows)
    summary["reading"] = np.select(
        [summary["c_over_a"] == 0.0, summary["c_over_a"] == -1.0, summary["c_over_a"] == -0.5],
        ["c=0 (pure comparator robustness): p_gc_dependent_family is the false-GC-label rate",
         "c=-a (pure GC dependence): p_robust_family is the false-robust-label rate",
         "c=-a/2 (rho=0.5): p_decisive is the misclassification rate"],
        "",
    )
    return {
        "mission": pd.DataFrame(mission_rows),
        "program": pd.DataFrame(program_rows),
        "paper": pd.DataFrame(paper_rows),
        "summary": summary,
    }


# --------------------------------------------------------------------------- preregistration helpers


UNFILLED_PROSE_KEYS = ("guard", "lock_checklist", "provenance_disclosure")
REQUIRED_LOCK_FIELDS = (
    ("classification", "informative_missions", "values"),
    ("power_simulated", "results"),
    ("power_simulated", "expected_modal_label"),
    ("reproduction_gate", "result"),
)


def unfilled_fields(node: object, path: str = "") -> list[str]:
    """Dotted paths of every value that still contains TO_BE_FILLED_BEFORE_LOCK.

    Any string containing the token counts (a partly filled value is still unfilled), except
    under the top-level prose keys in ``UNFILLED_PROSE_KEYS`` (the guard text names the token).
    """
    found: list[str] = []
    if isinstance(node, Mapping):
        for key, value in node.items():
            if not path and str(key) in UNFILLED_PROSE_KEYS:
                continue
            found += unfilled_fields(value, f"{path}.{key}" if path else str(key))
    elif isinstance(node, (list, tuple)):
        for i, value in enumerate(node):
            found += unfilled_fields(value, f"{path}[{i}]")
    elif isinstance(node, str) and TO_BE_FILLED in node:
        found.append(path)
    return found


def empty_lock_fields(prereg: object, fields: Sequence[Sequence[str]] = REQUIRED_LOCK_FIELDS) -> list[str]:
    """Lock-checklist fields that are absent, null or empty ('' / {} / [])."""
    missing = []
    for keys in fields:
        node = prereg
        for key in keys:
            node = node.get(key) if isinstance(node, Mapping) else None
        if node is None or (isinstance(node, (str, Mapping, list, tuple)) and len(node) == 0) or (
            isinstance(node, str) and not node.strip()
        ):
            missing.append(".".join(keys))
    return missing


def parse_informative_values(values: object) -> dict[str, dict[str, bool]]:
    """Accept {program: {mission: informative|not_informative|bool|{informative: bool}}}."""
    if not isinstance(values, Mapping):
        raise RuleParseError(f"classification.informative_missions.values must be a mapping; got {values!r}")
    out: dict[str, dict[str, bool]] = {}
    for program, per_mission in values.items():
        if not isinstance(per_mission, Mapping):
            raise RuleParseError(f"informative_missions.values.{program} must map mission -> label")
        out[str(program)] = {}
        for mission, value in per_mission.items():
            if isinstance(value, Mapping):
                value = value.get("informative", value.get("label"))
            if isinstance(value, bool):
                flag = value
            elif str(value).strip().lower() in ("informative", "true", "yes"):
                flag = True
            elif str(value).strip().lower() in ("not_informative", "false", "no"):
                flag = False
            else:
                raise RuleParseError(f"informative_missions.values.{program}.{mission}: cannot read {value!r}")
            out[str(program)][str(mission)] = flag
    return out
