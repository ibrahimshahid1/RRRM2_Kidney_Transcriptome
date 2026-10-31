#!/usr/bin/env python3
"""R1: is the v15 cross-mission kidney shift robust to the vivarium comparator?

Preregistered in ``config/clinical_axes_habitat_decomposition.yaml``; that file governs
every choice (statistics in ``src/clinical_axes/habitat.py``). Decision missions: OSD-253
C57BL/6J (day25/day75) and OSD-771 ISS-T (YNG/OLD), arms FLT / GC / VIV.

Modes
-----
``--validate-prereg-only``  parse the preregistration (rules, orientation, allocation counts,
                            sha256 of gene map / fallback / tiers / parent config) and report
                            the lock-guard status; reads no expression data.
``--reproduction-only``     FLT/GC only, frozen loaders (``MissionData.validate`` forbids any
                            other arm): input hashes, frozen gene lists vs RUN/K0, per-animal
                            FLT/GC scores vs RUN/K0, FLT-GC Hedges g vs RUN, orientation
                            assertions, FLT/GC technical QC vs RUN, informative-mission gate.
``--power-only``            FLT/GC only: the preregistered power simulation using the run's own
                            classifier.
(default) full run          refuses unless the lock guard passes (tracked, clean, first-add
                            commit ancestor of HEAD with an identical blob, no
                            TO_BE_FILLED_BEFORE_LOCK, code paths and parent config clean); there
                            is no bypass flag. Then primary analysis, labels, exact permutation,
                            Fieller, Hedges g, pooled, QC, sensitivities S1-S8, basal and light
                            context, manifest.

Pre-lock modes run inside ``habitat.blinded()``: the only VIV/BSL loader
(``habitat.load_arm_frames``) raises there, and those code paths never call it.

The gene map is the preregistered ``gene_map.primary`` applied in memory
(``run_compartment_context.apply_gene_map_override`` on a deep copy of the parent config);
every preregistered sha256 is checked before any data is read.

Interpretation boundary: FLT and GC share flight hardware; a GC-deviates pattern shows either
a condition specific to the GC arm or a flight effect offsetting a shared hardware effect, and
R1 cannot distinguish them. No R1 outcome upgrades K0, G1 or any v15 claim.
"""

from __future__ import annotations

import argparse
import copy
from dataclasses import dataclass, field
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from typing import Callable, Mapping, Sequence

import numpy as np
import pandas as pd
import scipy
import yaml

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.clinical_axes import habitat as H  # noqa: E402
from src.clinical_axes.data import (  # noqa: E402
    MissionData,
    load_moderator_missions,
    load_osd253_control_sensitivity,
    load_osd253_strain_sensitivity,
    load_osd462_preparation,
    load_primary_missions,
)

DEFAULT_CONFIG = REPO / "config/clinical_renal_axes_cross_mission.yaml"
DEFAULT_PREREG = REPO / "config/clinical_axes_habitat_decomposition.yaml"
DEFAULT_RESULTS = REPO / "data/results/habitat-decomposition/manual"
CANONICAL_ANALYSIS_ID = "clinical_axes_habitat_decomposition_v1"
OUTPUT_SUBDIR = "habitat_decomposition"
# The preregistered guard paths plus run_compartment_context.py, which the driver imports for
# apply_gene_map_override and prepare_family (the in-memory gene map and the frozen set lists).
# A superset of the preregistered paths; recorded in the manifest interpretations.
GUARDED_CODE_PATHS = (
    "src/clinical_axes",
    "scripts/clinical_axes/run_habitat_decomposition.py",
    "scripts/clinical_axes/run_compartment_context.py",
)
MIN_BRUTE_FORCE_CHECKS = 50

AXIS_TARGETS = (
    H.BARRIER,
    "tubular_epithelial_injury_induction",
    "fibrosis_maladaptive_remodeling",
    "distal_transport_identity_loss",
)
DECISION = (H.OSD253_C57, H.OSD771_IST)
SENSITIVITY_COHORTS = (H.OSD253_C3H, H.OSD771_LAR, H.OSD462_MRNA, H.OSD462_UPX)
S1_COHORTS = (H.OSD462_TOT, H.OSD462_MRNA, H.OSD462_UPX)
THREE_PAIRS = ("FLT_GC", "FLT_VIV", "GC_VIV")
VIV_PAIRS = ("FLT_VIV", "GC_VIV")
QC_PAIRS3 = ((H.FLT, H.GC), (H.FLT, H.VIV), (H.GC, H.VIV))
QC_PAIR_NAMES = ("FLT-GC", "FLT-VIV", "GC-VIV")


# --------------------------------------------------------------------------- provenance


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


class PreregistrationError(SystemExit):
    """The preregistration is not locked, or a preregistered input differs."""


class ReproductionError(RuntimeError):
    """A pre-lock reproduction check failed."""


def _git_env() -> dict[str, str]:
    """The caller's environment without GIT_* variables (GIT_DIR, GIT_INDEX_FILE, ... would
    point every guard query at another repository or index)."""
    return {k: v for k, v in os.environ.items() if not k.upper().startswith("GIT_")}


def _git(args: Sequence[str], cwd: Path) -> subprocess.CompletedProcess | None:
    try:
        return subprocess.run(["git", "-C", str(cwd), *args], cwd=str(cwd), capture_output=True, text=True,
                              check=False, env=_git_env())
    except OSError:
        return None


def _index_flags(lines: str) -> list[str]:
    """Paths that ``git ls-files -v`` marks assume-unchanged (lowercase tag) or skip-worktree ('S');
    ``git status`` does not report working-tree edits to such files."""
    flagged = []
    for line in lines.splitlines():
        if len(line) > 2 and line[1] == " ":
            tag, path = line[0], line[2:]
            if tag.islower() or tag == "S":
                flagged.append(f"{path} ({'skip-worktree' if tag == 'S' else 'assume-unchanged'})")
    return flagged


def _worktree_differs_from_head(paths: Sequence[str], repo: Path) -> list[str] | None:
    """Tracked files under ``paths`` whose working-tree content (``git hash-object``) differs from
    the blob at HEAD, or that are missing; None when git fails."""
    listing = _git(["ls-tree", "-r", "HEAD", "--", *paths], repo)
    if listing is None or listing.returncode != 0:
        return None
    head: dict[str, str] = {}
    for line in listing.stdout.splitlines():
        meta, _, path = line.partition("\t")
        parts = meta.split()
        if len(parts) == 3 and parts[1] == "blob":
            head[path] = parts[2]
    differs = [p for p in head if not (repo / p).is_file()]
    present = [p for p in head if (repo / p).is_file()]
    if present:
        hashed = _git(["hash-object", "--", *present], repo)
        if hashed is None or hashed.returncode != 0:
            return None
        for path, blob in zip(present, hashed.stdout.split()):
            if blob != head[path]:
                differs.append(path)
    return sorted(differs)


def _out(result: subprocess.CompletedProcess | None) -> str | None:
    if result is None or result.returncode != 0:
        return None
    return result.stdout.strip()


def prereg_guard(
    prereg_path: Path,
    *,
    repo: Path,
    code_paths: Sequence[str] = GUARDED_CODE_PATHS,
    parent_config: str | None = None,
    refuse: bool = True,
) -> dict[str, object]:
    """The preregistered lock guard (read-only git). No bypass exists for real data.

    Refuses unless the YAML is tracked and clean; its first-add commit
    (``git log --diff-filter=A --format=%H -- <path> | tail -1``) is an ancestor of HEAD; the
    blob at that commit equals the blob at HEAD; no value reads TO_BE_FILLED_BEFORE_LOCK; and
    ``code_paths`` plus the parent config have no uncommitted or untracked changes. With
    ``refuse=False`` (pre-lock modes) the record is returned with the problems listed.
    """
    path = Path(prereg_path).resolve()
    repo = Path(repo).resolve()
    problems: list[str] = []
    record: dict[str, object] = {"prereg_path": str(path), "repo": str(repo)}
    if not path.exists():
        problems.append("preregistration YAML is missing")
    else:
        record["prereg_sha256"] = sha256(path)
        try:
            rel = path.relative_to(repo).as_posix()
        except ValueError:
            rel = None
            problems.append("preregistration is outside the repository")
        if rel is not None:
            tracked = _git(["ls-files", "--error-unmatch", "--", rel], repo)
            record["tracked"] = bool(tracked is not None and tracked.returncode == 0)
            if not record["tracked"]:
                problems.append("preregistration YAML is not tracked by git")
            flags = _index_flags(_out(_git(["ls-files", "-v", "--", rel], repo)) or "")
            if flags:
                problems.append("index flags hide working-tree edits: " + ", ".join(flags))
            status = _git(["status", "--porcelain", "--", rel], repo)
            if status is None or status.returncode != 0:
                problems.append("git status failed")
            elif status.stdout.strip():
                problems.append("uncommitted changes: " + status.stdout.strip())
            head = _out(_git(["rev-parse", "HEAD"], repo))
            record["git_head"] = head
            adds = _out(_git(["log", "--diff-filter=A", "--format=%H", "--", rel], repo))
            lock = adds.splitlines()[-1].strip() if adds else None
            record["lock_commit"] = lock
            if lock is None:
                problems.append("no commit adds the preregistration")
            else:
                ancestor = _git(["merge-base", "--is-ancestor", lock, "HEAD"], repo)
                record["lock_commit_is_ancestor_of_head"] = bool(ancestor is not None and ancestor.returncode == 0)
                if not record["lock_commit_is_ancestor_of_head"]:
                    problems.append("lock commit is not an ancestor of HEAD")
                lock_blob = _out(_git(["rev-parse", f"{lock}:{rel}"], repo))
                head_blob = _out(_git(["rev-parse", f"HEAD:{rel}"], repo))
                record["lock_blob"], record["head_blob"] = lock_blob, head_blob
                if lock_blob is None or lock_blob != head_blob:
                    problems.append("preregistration at HEAD differs from the lock commit (edited after lock)")
                work_blob = _out(_git(["hash-object", "--", rel], repo))
                record["worktree_blob"] = work_blob
                if work_blob is None or work_blob != head_blob:
                    problems.append("preregistration working file differs from the blob at HEAD")
            last = _out(_git(["log", "-1", "--format=%H", "--", rel], repo))
            record["prereg_last_commit"] = last or None
        try:
            parsed = yaml.safe_load(path.read_text())
        except yaml.YAMLError as error:
            parsed = None
            problems.append(f"preregistration is not valid YAML: {error}")
        unfilled = H.unfilled_fields(parsed) if parsed is not None else []
        record["unfilled_fields"] = unfilled
        if unfilled:
            problems.append("fields still read TO_BE_FILLED_BEFORE_LOCK: " + ", ".join(unfilled))
        empty = H.empty_lock_fields(parsed) if isinstance(parsed, Mapping) else [".".join(k) for k in H.REQUIRED_LOCK_FIELDS]
        record["empty_lock_fields"] = empty
        if empty:
            problems.append("lock-checklist fields are absent or empty: " + ", ".join(empty))
    checked = list(code_paths) + ([parent_config] if parent_config else [])
    status = _git(["status", "--porcelain", "--", *checked], repo)
    dirty = None if status is None or status.returncode != 0 else status.stdout.strip()
    hidden = _index_flags(_out(_git(["ls-files", "-v", "--", *checked], repo)) or "")
    changed = _worktree_differs_from_head(checked, repo)
    notes = []
    if dirty is None:
        notes.append("git status failed")
    elif dirty:
        notes.append(dirty)
    if hidden:
        notes.append("index flags hide working-tree edits: " + ", ".join(hidden))
    if changed is None:
        notes.append("could not compare working tree with HEAD")
    elif changed:
        notes.append("working tree differs from HEAD: " + ", ".join(changed))
    record["code_paths"] = checked
    record["code_paths_status"] = "clean" if not notes else "; ".join(notes)
    if notes:
        problems.append("code paths or parent config not clean: " + str(record["code_paths_status"]))
    record["problems"] = problems
    record["prereg_guard"] = "clean" if not problems else "refused"
    if problems and refuse:
        raise PreregistrationError(
            "refusing to run R1 on real data: " + "; ".join(problems) + f" ({path}). Lock the preregistration "
            "(commit it with every TO_BE_FILLED field filled) and commit the code first; no bypass exists."
        )
    return record


def load_prereg(path: Path) -> dict[str, object]:
    data = yaml.safe_load(Path(path).read_text())
    if not isinstance(data, dict):
        raise ValueError(f"{path}: preregistration must be a YAML mapping")
    return data


def _resolve(path: str | Path) -> Path:
    value = Path(path)
    return value if value.is_absolute() else REPO / value


def preregistered_hashes(prereg: Mapping[str, object]) -> list[dict[str, object]]:
    """Every sha256 the preregistration pins (inputs, maps, parent config, references)."""
    gene_map = prereg["gene_map"]
    items = [
        ("parent_config", prereg["parent_config"], prereg["parent_config_sha256"]),
        ("gene_map.primary", gene_map["primary"], gene_map["primary_sha256"]),
        ("gene_map.annotation_fallback", gene_map["annotation_fallback"], gene_map["annotation_fallback_sha256"]),
        ("gene_map.gene_sets", gene_map["gene_sets"], gene_map["gene_sets_sha256"]),
    ]
    gate = prereg["reproduction_gate"]
    roots = {"RUN": str(gate["RUN"]), "K0": str(gate["K0"])}

    def expand(value: str) -> str:
        head, _, tail = str(value).partition("/")
        return f"{roots[head]}/{tail}" if head in roots else str(value)

    def walk(name: str, node: object) -> None:
        if isinstance(node, Mapping):
            if "file" in node and "sha256" in node:
                items.append((name, expand(node["file"]), node["sha256"]))
            if "files" in node and isinstance(node["files"], Mapping):
                for file, sha in node["files"].items():
                    items.append((f"{name}:{file}", expand(file), sha))
            for key, value in node.items():
                if isinstance(value, Mapping):
                    walk(f"{name}.{key}", value)

    walk("reproduction_gate", {k: v for k, v in gate.items() if isinstance(v, Mapping)})
    rows = []
    for name, rel, expected in items:
        path = _resolve(rel)
        actual = sha256(path) if path.exists() else None
        rows.append({"item": name, "path": str(rel), "expected_sha256": str(expected), "actual_sha256": actual,
                     "match": actual == str(expected)})
    return rows


def check_input_hashes(prereg: Mapping[str, object]) -> list[dict[str, object]]:
    """Refuse when any preregistered sha256 of an analysis input differs (references reported)."""
    rows = preregistered_hashes(prereg)
    bad = [r for r in rows if not r["match"] and not r["item"].startswith("reproduction_gate")]
    if bad:
        raise PreregistrationError(
            "refusing to run R1: preregistered sha256 differs for " + ", ".join(f"{r['item']} ({r['path']})" for r in bad)
        )
    return rows


def analysis_config(prereg: Mapping[str, object], config_path: Path) -> dict:
    """deepcopy(parent); run_compartment_context.apply_gene_map_override(config, REPO/primary)."""
    from scripts.clinical_axes.run_compartment_context import apply_gene_map_override

    parent = yaml.safe_load(Path(config_path).read_text())
    if _resolve(prereg["parent_config"]).resolve() != Path(config_path).resolve():
        raise PreregistrationError(f"--config {config_path} is not the preregistered parent {prereg['parent_config']}")
    config = copy.deepcopy(parent)
    apply_gene_map_override(config, REPO / str(prereg["gene_map"]["primary"]))
    if str(config["gene_mapping"]["annotation_fallback"]) != str(prereg["gene_map"]["annotation_fallback"]):
        raise PreregistrationError("parent config annotation_fallback differs from the preregistered fallback")
    return config


# --------------------------------------------------------------------------- settings


@dataclass(frozen=True)
class Settings:
    """Analysis constants read from the preregistration (CLI overrides become deviations)."""

    seed: int
    offsets: Mapping[str, int]
    cpm_threshold: float
    primary: tuple[str, ...]
    key_secondary: tuple[str, ...]
    descriptive: tuple[str, ...]
    headline: tuple[str, ...]
    orientation: Mapping[str, float]
    decision: Mapping[str, Mapping[str, object]]
    allocation_counts: Mapping[str, Mapping[str, int]]
    power_reps: int
    s2_animal: str
    chunk: int = 4096
    brute_force_checks: int = MIN_BRUTE_FORCE_CHECKS
    deviations: tuple[str, ...] = field(default_factory=tuple)

    def seed_for(self, name: str) -> int:
        return int(self.seed) + int(self.offsets[name])

    @property
    def programs(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(self.headline + self.primary + self.key_secondary + self.descriptive))

    def blocks(self, mission: str) -> list[str]:
        return [str(b) for b in self.decision[mission]["blocks"]]

    def n(self, mission: str) -> dict[str, list[int]]:
        return {str(k): [int(x) for x in v] for k, v in self.decision[mission]["n"].items()}


def prereg_settings(
    prereg: Mapping[str, object],
    config: Mapping[str, object],
    *,
    power_reps: int | None = None,
    chunk: int = 4096,
    brute_force_checks: int = MIN_BRUTE_FORCE_CHECKS,
) -> Settings:
    if not prereg.get("seed_base_from_parent", False):
        raise ValueError("preregistration must declare seed_base_from_parent: true")
    targets = prereg["targets"]
    primary = tuple(str(t) for t in targets["primary"])
    key_secondary = tuple(str(t) for t in targets["key_secondary"])
    descriptive = tuple(str(t) for t in targets["descriptive"])
    headline = tuple(str(t) for t in targets["headline_family"])
    if set(headline) != set(primary + key_secondary):
        raise ValueError("headline_family must equal primary + key_secondary")
    orientation = {str(k): float(v) for k, v in prereg["orientation"].items()}
    for program in primary + key_secondary + descriptive:
        if orientation.get(program) not in (-1.0, 1.0):
            raise ValueError(f"orientation for {program} must be +1 or -1")
    method = str((prereg.get("power_simulated") or {}).get("method", ""))
    match = re.search(r"(\d{1,3}(?:,\d{3})+|\d+)\s+replicates", method)
    pre_reps = int(match.group(1).replace(",", "")) if match else None
    if pre_reps is None:
        raise ValueError("power_simulated.method must state the number of replicates")
    deviations = []
    if power_reps is not None and int(power_reps) != pre_reps:
        deviations.append(f"power replicates {power_reps} instead of preregistered {pre_reps}")
    if brute_force_checks < MIN_BRUTE_FORCE_CHECKS:
        raise ValueError(f"implementation_contract requires >= {MIN_BRUTE_FORCE_CHECKS} brute-force checks")
    s2 = re.search(r"drop (\S+)", str(prereg["sensitivities"]["S2_drop_osd253_v3"]))
    if s2 is None:
        raise ValueError("S2_drop_osd253_v3 must name the animal to drop")
    counts = {str(k): {str(p): int(n) for p, n in v.items()} for k, v in prereg["inference"]["allocation_counts"].items()}
    return Settings(
        seed=int(config["seed"]),
        offsets={str(k): int(v) for k, v in prereg["seed_offsets"].items()},
        cpm_threshold=float(config["eligibility"]["cpm_threshold"]),
        primary=primary,
        key_secondary=key_secondary,
        descriptive=descriptive,
        headline=headline,
        orientation=orientation,
        decision={str(k): v for k, v in prereg["missions"]["decision_set"].items()},
        allocation_counts=counts,
        power_reps=int(power_reps if power_reps is not None else pre_reps),
        s2_animal=s2.group(1),
        chunk=int(chunk),
        brute_force_checks=int(brute_force_checks),
        deviations=tuple(deviations),
    )


def expected_allocation_counts(settings: Settings) -> dict[str, dict[str, int]]:
    """Counts implied by the decision_set n (decision missions and S2), for validation."""
    out: dict[str, dict[str, int]] = {}
    for mission in DECISION:
        n = settings.n(mission)
        out[mission] = {pair: H.allocation_count(n[x], n[y]) for pair, (x, y) in H.PAIRS.items()}
    n = settings.n(H.OSD253_C57)
    blocks = settings.blocks(H.OSD253_C57)
    viv = list(n["VIV"])
    viv[blocks.index("day75")] -= 1
    out["S2_drop_osd253_v3"] = {"FLT_VIV": H.allocation_count(n["FLT"], viv), "GC_VIV": H.allocation_count(n["GC"], viv)}
    return out


def check_allocation_table(settings: Settings) -> list[dict[str, object]]:
    rows = []
    for key, pairs in expected_allocation_counts(settings).items():
        for pair, value in pairs.items():
            declared = settings.allocation_counts.get(key, {}).get(pair)
            rows.append({"cohort": key, "pair": pair, "declared": declared, "implied_by_n": value, "match": declared == value})
    if not all(r["match"] for r in rows):
        raise PreregistrationError(f"allocation_counts disagree with decision_set n: {rows}")
    return rows


def orientation_for(settings: Settings, program: str) -> float:
    if program == H.HS_MINUS_BARRIER:
        return settings.orientation[H.PODOCYTE_HS]
    return settings.orientation[program]


# --------------------------------------------------------------------------- inputs (frozen loaders)


@dataclass
class FrozenInputs:
    """FLT/GC MissionData from the frozen loaders, keyed by habitat cohort key."""

    primary: dict[str, MissionData]
    cohorts: dict[str, MissionData]


@dataclass
class GeneLists:
    programs: dict[str, dict[str, H.ProgramSpec]]
    coverage: pd.DataFrame
    structural_overlap: list[str]


class RealData:
    """Real-data provider. ``arm_frames`` is the only path to VIV/BSL and is post-lock only."""

    repo = REPO

    def __init__(self, prereg: Mapping[str, object], config_path: Path):
        self.prereg = prereg
        self.config_path = Path(config_path)
        self.hashes = check_input_hashes(prereg)
        self.config = analysis_config(prereg, self.config_path)
        self.tiers = REPO / str(prereg["gene_map"]["gene_sets"])

    def frozen(self, *, sensitivity: bool = True, rerun: bool = False) -> FrozenInputs:
        primary = load_primary_missions(self.config, REPO)
        cohorts = {key: primary[key] for key in (H.OSD253_C57, H.OSD771_IST, H.OSD462_TOT, H.OSD163)}
        if sensitivity:
            cohorts[H.OSD253_C3H] = load_osd253_strain_sensitivity(self.config, REPO, "C3H/HeJ")
            cohorts[H.OSD771_LAR] = load_moderator_missions(self.config, REPO)["OSD-771-LAR"]
            cohorts[H.OSD462_MRNA] = load_osd462_preparation(self.config, REPO, "mRNA")
            cohorts[H.OSD462_UPX] = load_osd462_preparation(self.config, REPO, "UPX")
        if rerun:
            cohorts[H.OSD253_RERUN_WHITE] = load_osd253_control_sensitivity(self.config, REPO)
        return FrozenInputs(primary=primary, cohorts=cohorts)

    def gene_lists(self, frozen: FrozenInputs, settings: Settings) -> GeneLists:
        return build_gene_lists(frozen, self.config, self.tiers, settings)

    def arm_frames(self, frozen: FrozenInputs, cohorts: Sequence[str]) -> tuple[dict[str, H.ArmFrame], pd.DataFrame]:
        return H.load_arm_frames(self.config, REPO, frozen.cohorts, cohorts)

    def reproduction(self, frozen: FrozenInputs, lists: GeneLists, settings: Settings) -> dict[str, pd.DataFrame]:
        """FLT/GC reproduction checks (gene lists, scores, g, orientation, QC) re-run inside the full run."""
        return reproduction_tables(self.prereg, frozen, lists, settings)

    def input_hashes(self) -> dict[str, str]:
        paths = [self.tiers]
        for spec in (self.config.get("primary_missions") or {}).values():
            for key in ("vst", "counts", "runsheet", "metadata", "qc", "sample_table"):
                if key in spec:
                    paths.append(REPO / str(spec[key]))
        base = REPO / "data/external/osdr/OSD-462"
        for prep in ("mRNA", "UPX"):
            paths += [base / f"GLDS-462_rna_seq_VST_Counts_{prep}_GLbulkRNAseq.csv",
                      base / f"GLDS-462_rna_seq_RSEM_Unnormalized_Counts_{prep}_GLbulkRNAseq.csv",
                      base / f"GLDS-462_rna_seq_qc_metrics_{prep}_GLbulkRNAseq.csv"]
        paths.append(Path(self.config["gene_mapping"]["path"]))
        paths.append(REPO / str(self.config["gene_mapping"]["annotation_fallback"]))
        paths.append(self.config_path)
        out = {}
        for path in dict.fromkeys(paths):
            if path.exists():
                key = str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path)
                out[key] = sha256(path)
        return out


def build_gene_lists(frozen: FrozenInputs, config: Mapping[str, object], tiers: Path, settings: Settings) -> GeneLists:
    """Frozen per-cohort gene lists from FLT/GC data only (VIV/BSL never enter eligibility)."""
    from scripts.clinical_axes.run_compartment_context import prepare_family

    threshold = settings.cpm_threshold
    family, _ = prepare_family(frozen.primary, Path(tiers), threshold)
    family_s8, _ = prepare_family(frozen.primary, Path(tiers), threshold, add_podocyte_disjoint=True)
    sets = {}
    for name in settings.programs:
        if name in AXIS_TARGETS or name == H.STRUCTURAL_481:
            continue
        if name not in family:
            raise RuntimeError(f"{name} is not in the five-mission evaluable family")
        sets[name] = family[name]
    if H.HS_MINUS_BARRIER not in family_s8:
        raise RuntimeError(f"{H.HS_MINUS_BARRIER} is not evaluable in the five primary missions")
    sets[H.HS_MINUS_BARRIER] = family_s8[H.HS_MINUS_BARRIER]
    axes = {name: config["primary_family"][name] for name in settings.programs if name in AXIS_TARGETS}
    disjoint, overlap = H.structural_disjoint_genes(pd.read_csv(tiers, sep="\t"))
    missions = {**frozen.primary, **frozen.cohorts}
    missions.pop(H.OSD253_RERUN_WHITE, None)
    lists, coverage = H.frozen_gene_lists(missions, axes, sets, disjoint, threshold)
    order = list(settings.programs) + [H.HS_MINUS_BARRIER]
    lists = {cohort: {p: progs[p] for p in order} for cohort, progs in lists.items()}
    coverage = coverage.rename(columns={"mission": "cohort", "axis": "program"})
    return GeneLists(programs=lists, coverage=coverage, structural_overlap=overlap)


def programs_for(lists: GeneLists, cohort: str, names: Sequence[str]) -> dict[str, H.ProgramSpec]:
    return {name: lists.programs[cohort][name] for name in names}


def flt_gc_scores(data: MissionData, programs: Mapping[str, H.ProgramSpec], method: str = "mean") -> pd.DataFrame:
    return H.score_frame(H.frame_from_mission(data), programs, method=method)


def gate_table(frozen: FrozenInputs, lists: GeneLists, settings: Settings, cohorts: Sequence[str],
               *, method: str = "mean") -> pd.DataFrame:
    """Informative-mission gate (FLT/GC only) for every program incl. the S8 set."""
    rows = []
    names = list(settings.programs) + [H.HS_MINUS_BARRIER]
    for cohort in cohorts:
        data = frozen.cohorts[cohort]
        scores = flt_gc_scores(data, programs_for(lists, cohort, names), method)
        blocks = settings.blocks(cohort) if cohort in settings.decision else None
        table = H.informative_gate(scores, data.metadata, {p: orientation_for(settings, p) for p in names}, blocks=blocks)
        table.insert(0, "cohort", cohort)
        table.insert(1, "method", method)
        table["role"] = ["headline" if p in settings.headline else ("S8" if p == H.HS_MINUS_BARRIER else "descriptive") for p in table["program"]]
        rows.append(table)
    return pd.concat(rows, ignore_index=True)


INFORMATIVE_OK = ("match", "filled", "extra_key_ignored", "unfilled")


def informative_values_check(values: object, settings: Settings, gates: pd.DataFrame | None = None) -> pd.DataFrame:
    """Preregistered ``classification.informative_missions.values`` vs the production gate.

    One row per headline program x decision mission. Without ``gates`` (no data read) only the
    keys are checked (status ``filled`` or ``missing``); with ``gates`` (FLT/GC mean-score gate
    rows from :func:`gate_table`) each cell is compared (``match`` / ``mismatch``). A field that
    still reads TO_BE_FILLED (or is empty) gives ``unfilled`` rows; an unreadable value gives
    ``unparseable``. Keys outside headline x decision are listed as ``extra_key_ignored``.
    """
    raw_empty = values is None or (isinstance(values, (str, Mapping)) and len(values) == 0)
    unfilled = raw_empty or (isinstance(values, str) and H.TO_BE_FILLED in values)
    parsed: dict[str, dict[str, bool]] | None = None
    parse_error = ""
    if not unfilled:
        try:
            parsed = H.parse_informative_values(values)
        except H.RuleParseError as error:
            parse_error = str(error)
    rows = []
    for program in settings.headline:
        for mission in DECISION:
            row: dict[str, object] = {"program": program, "mission": mission, "prereg_value": None,
                                      "recomputed": None, "a": np.nan, "ci_low": np.nan, "ci_high": np.nan, "df": np.nan}
            if gates is not None:
                sub = gates[(gates["cohort"] == mission) & (gates["method"] == "mean") & (gates["program"] == program)]
                if len(sub) != 1:
                    raise H.ContractError(f"informative gate has {len(sub)} rows for {program} x {mission} (mean)")
                hit = sub.iloc[0]
                row.update(recomputed=bool(hit["informative"]), a=float(hit["a"]), ci_low=float(hit["ci_low"]),
                           ci_high=float(hit["ci_high"]), df=float(hit["df"]))
            if unfilled:
                status = "unfilled"
            elif parsed is None:
                status = "unparseable: " + parse_error
            elif mission not in parsed.get(program, {}):
                status = "missing"
            else:
                row["prereg_value"] = parsed[program][mission]
                status = "filled" if gates is None else ("match" if row["prereg_value"] == row["recomputed"] else "mismatch")
            row["status"] = status
            rows.append(row)
    if parsed is not None:
        for program, per in parsed.items():
            for mission, flag in per.items():
                if program not in settings.headline or mission not in DECISION:
                    rows.append({"program": program, "mission": mission, "prereg_value": flag, "recomputed": None, "a": np.nan,
                                 "ci_low": np.nan, "ci_high": np.nan, "df": np.nan, "status": "extra_key_ignored"})
    return pd.DataFrame(rows)


def informative_values_problems(check: pd.DataFrame, *, allow_unfilled: bool) -> list[str]:
    """Cells whose status blocks a run (``unfilled`` blocks only when ``allow_unfilled`` is False)."""
    ok = set(INFORMATIVE_OK) - (set() if allow_unfilled else {"unfilled"})
    bad = check[~check["status"].isin(ok)]
    return [f"{r.program} x {r.mission}: {r.status} (prereg {r.prereg_value}, recomputed {r.recomputed})" for r in bad.itertuples()]


# --------------------------------------------------------------------------- reproduction (pre-lock)


def _reference(prereg: Mapping[str, object], spec: str) -> Path:
    gate = prereg["reproduction_gate"]
    head, _, tail = str(spec).partition("/")
    root = {"RUN": gate["RUN"], "K0": gate["K0"]}.get(head)
    return _resolve(f"{root}/{tail}" if root else spec)


def reproduction_tables(
    prereg: Mapping[str, object],
    frozen: FrozenInputs,
    lists: GeneLists,
    settings: Settings,
) -> dict[str, pd.DataFrame]:
    """Every pre-lock FLT/GC check; summary rows carry max |diff| and pass/fail."""
    gate = prereg["reproduction_gate"]
    tol = float(gate["tolerance_abs"])
    summary: list[dict[str, object]] = []

    def add(check: str, n: int, diff: float | None, passed: bool, note: str = "") -> None:
        summary.append({"check": check, "n_compared": n, "max_abs_diff": np.nan if diff is None else diff, "tolerance": tol, "pass": bool(passed), "note": note})

    # gene lists ------------------------------------------------------------
    gene_rows = []
    cov = lists.coverage

    def compare_lists(reference: pd.DataFrame, cohort_ref: str, cohort: str, programs: Sequence[str], source: str) -> None:
        for program in programs:
            ref = reference[(reference["mission"] == cohort_ref) & (reference["axis"] == program)]
            mine = cov[(cov["cohort"] == cohort) & (cov["program"] == program)]
            for _, row in mine.iterrows():
                hit = ref[ref["subdomain"] == row["subdomain"]]
                ref_genes = str(hit["genes_used"].iloc[0]).split("|") if len(hit) == 1 else None
                my_genes = str(row["genes_used"]).split("|")
                gene_rows.append({
                    "cohort": cohort, "program": program, "subdomain": row["subdomain"], "n_used": len(my_genes),
                    "reference": source, "n_reference": None if ref_genes is None else len(ref_genes),
                    "equal_in_order": ref_genes == my_genes,
                })

    run_cov = pd.read_csv(_reference(prereg, gate["gene_lists"]["axes"]["file"]), sep="\t")
    set_cov = pd.read_csv(_reference(prereg, gate["gene_lists"]["sets"]["file"]), sep="\t")
    s8_cov = pd.read_csv(_reference(prereg, "RUN/disjoint_podocyte_family/compartment_context_gene_coverage.tsv"), sep="\t")
    c3h_cov = pd.read_csv(_reference(prereg, "RUN/disjoint_podocyte_family_c3h/compartment_context_gene_coverage.tsv"), sep="\t")
    lar_cov = pd.read_csv(_reference(prereg, "RUN/recovery_gene_coverage.tsv"), sep="\t")
    axes = [p for p in settings.programs if p in AXIS_TARGETS]
    sets = [p for p in settings.programs if p not in AXIS_TARGETS and p != H.STRUCTURAL_481]
    for mission in frozen.primary:
        compare_lists(run_cov, mission, mission, axes, "RUN/gene_coverage.tsv")
        compare_lists(set_cov, mission, mission, sets, "RUN/compartment_context_gene_coverage.tsv")
        compare_lists(s8_cov, mission, mission, [H.HS_MINUS_BARRIER], "RUN/disjoint_podocyte_family")
    compare_lists(c3h_cov, "OSD-253-C3H", H.OSD253_C3H, sets + [H.HS_MINUS_BARRIER], "RUN/disjoint_podocyte_family_c3h")
    compare_lists(lar_cov, "OSD-771-LAR", H.OSD771_LAR, axes, "RUN/recovery_gene_coverage.tsv")
    k0_cov = pd.read_csv(_reference(prereg, gate["gene_lists"]["structural_disjoint_481_n"]["file"]), sep="\t").set_index("mission")
    for mission in frozen.primary:
        n = len(lists.programs[mission][H.STRUCTURAL_481].genes())
        gene_rows.append({"cohort": mission, "program": H.STRUCTURAL_481, "subdomain": "atlas_markers", "n_used": n,
                          "reference": "K0/podocyte_scaffold_coverage.tsv (n only)",
                          "n_reference": int(k0_cov.loc[mission, "n_structural_disjoint_genes"]),
                          "equal_in_order": n == int(k0_cov.loc[mission, "n_structural_disjoint_genes"])})
    referenced = {(r["cohort"], r["program"]) for r in gene_rows}
    for cohort, programs in lists.programs.items():
        for program, spec in programs.items():
            if (cohort, program) not in referenced:
                for sub, genes in spec.subdomains.items():
                    gene_rows.append({"cohort": cohort, "program": program, "subdomain": sub, "n_used": len(genes),
                                      "reference": "none (frozen here from FLT/GC before any VIV column is read)",
                                      "n_reference": None, "equal_in_order": None})
    genes = pd.DataFrame(gene_rows)
    checked = genes[genes["equal_in_order"].notna()]
    add("gene_lists_equal_reference", len(checked), None, bool(checked["equal_in_order"].astype(bool).all()),
        f"{int(checked['equal_in_order'].astype(bool).sum())}/{len(checked)} subdomain lists equal")

    # per-animal scores -----------------------------------------------------
    score_rows = []
    run_scores = pd.read_csv(_reference(prereg, gate["barrier_scores"]["file"]), sep="\t").set_index("sample")
    k0_scores = pd.read_csv(_reference(prereg, gate["hs_scores"]["file"]), sep="\t")
    all_scores = {}
    for mission, data in frozen.primary.items():
        scores = flt_gc_scores(data, programs_for(lists, mission, list(settings.programs) + [H.HS_MINUS_BARRIER]))
        all_scores[mission] = scores
        for axis in axes:
            ref = run_scores.loc[[f"{mission}::{a}" for a in scores.index], axis].to_numpy()
            score_rows.append({"check": f"scores::{axis}", "cohort": mission, "reference": "RUN/animal_axis_scores.tsv",
                               "n": len(ref), "max_abs_diff": float(np.max(np.abs(scores[axis].to_numpy() - ref)))})
        k0 = k0_scores[k0_scores["mission"] == mission].set_index("animal").loc[scores.index]
        for program, column in ((H.PODOCYTE_HS, "podocyte_score"), (H.STRUCTURAL_481, "structural_score")):
            score_rows.append({"check": f"scores::{program}", "cohort": mission, "reference": f"K0/podocyte_scaffold_scores.tsv:{column}",
                               "n": len(k0), "max_abs_diff": float(np.max(np.abs(scores[program].to_numpy() - k0[column].to_numpy())))})
    score_table = pd.DataFrame(score_rows)
    for check, sub in score_table.groupby("check", sort=False):
        diff = float(sub["max_abs_diff"].max())
        add(check, int(sub["n"].sum()), diff, diff <= tol, "per-animal FLT/GC scores, 5 missions")

    # FLT-GC Hedges g -------------------------------------------------------
    g_rows = []
    stratum_ref = pd.read_csv(_reference(prereg, "RUN/primary_stratum_effects.tsv"), sep="\t")
    mission_ref = pd.read_csv(_reference(prereg, "RUN/primary_mission_effects.tsv"), sep="\t")
    set_ref = pd.read_csv(_reference(prereg, gate["hs_g"]["file"]), sep="\t")
    s8_ref = pd.read_csv(_reference(prereg, "RUN/disjoint_podocyte_family/compartment_context_mission_effects.tsv"), sep="\t")
    for mission, data in frozen.primary.items():
        for program in list(settings.programs) + [H.HS_MINUS_BARRIER]:
            g = H.contrast_hedges_g(all_scores[mission][program], data.metadata, H.FLT, H.GC)
            if program in AXIS_TARGETS:
                ref = mission_ref[(mission_ref["axis"] == program) & (mission_ref["mission"] == mission)]
                source = "RUN/primary_mission_effects.tsv"
                for _, srow in g["strata"].iterrows():
                    sref = stratum_ref[(stratum_ref["axis"] == program) & (stratum_ref["mission"] == mission)
                                       & (stratum_ref["stratum"].astype(str) == srow["stratum"])]
                    g_rows.append({"check": f"hedges_g_stratum::{program}", "cohort": mission, "stratum": srow["stratum"],
                                   "estimate": srow["estimate"], "reference_estimate": float(sref["estimate"].iloc[0]),
                                   "abs_diff_estimate": abs(srow["estimate"] - float(sref["estimate"].iloc[0])),
                                   "abs_diff_variance": abs(srow["variance"] - float(sref["variance"].iloc[0])),
                                   "reference": "RUN/primary_stratum_effects.tsv"})
            elif program == H.HS_MINUS_BARRIER:
                ref = s8_ref[(s8_ref["axis"] == program) & (s8_ref["mission"] == mission)]
                source = "RUN/disjoint_podocyte_family/compartment_context_mission_effects.tsv"
            elif program == H.STRUCTURAL_481:
                ref = None
                source = "none (481-gene Hedges g has no published target; descriptive)"
            else:
                ref = set_ref[(set_ref["axis"] == program) & (set_ref["mission"] == mission)]
                source = "RUN/compartment_context_mission_effects.tsv"
            row = {"check": f"hedges_g_mission::{program}", "cohort": mission, "stratum": "pooled",
                   "estimate": g["estimate_g"], "variance": g["variance"], "reference": source}
            if ref is not None and len(ref) == 1:
                row.update(reference_estimate=float(ref["estimate"].iloc[0]),
                           abs_diff_estimate=abs(g["estimate_g"] - float(ref["estimate"].iloc[0])),
                           abs_diff_variance=abs(g["variance"] - float(ref["variance"].iloc[0])))
            g_rows.append(row)
    g_table = pd.DataFrame(g_rows)
    for check, sub in g_table.groupby("check", sort=False):
        sub = sub[sub["abs_diff_estimate"].notna()] if "abs_diff_estimate" in sub else sub.iloc[0:0]
        if sub.empty:
            continue
        diff = float(np.nanmax(np.r_[sub["abs_diff_estimate"].to_numpy(float), sub["abs_diff_variance"].to_numpy(float)]))
        add(check, len(sub), diff, diff <= tol, "FLT-GC Hedges g estimate and variance")

    # K0 S0 coefficient vs equal-weight a (481) ------------------------------
    k0_effects = pd.read_csv(_reference(prereg, gate["structural_481_coef"]["file"]), sep="\t")
    k0_rows = []
    for mission, data in frozen.primary.items():
        est = H.informative_gate(all_scores[mission][[H.STRUCTURAL_481]], data.metadata, {H.STRUCTURAL_481: 1.0},
                                 blocks=settings.blocks(mission) if mission in settings.decision else None)
        ref = k0_effects[(k0_effects["mission"] == mission) & (k0_effects["model"] == "S0_structural_unadjusted")
                         & (k0_effects["variance_type"] == "HC3")]
        diff = abs(float(est["a"].iloc[0]) - float(ref["estimate"].iloc[0]))
        k0_rows.append({"cohort": mission, "theta_fg_equal_weight": float(est["a"].iloc[0]), "k0_s0_hc3_estimate": float(ref["estimate"].iloc[0]),
                        "abs_diff": diff, "gated": mission == H.OSD771_IST,
                        "note": "balanced: equal-weight a equals K0 S0" if mission == H.OSD771_IST else "reported, not gated (K0 precision weights)"})
    k0_table = pd.DataFrame(k0_rows)
    gated = k0_table[k0_table["gated"]]
    add("structural_481_theta_fg_vs_K0_S0_OSD-771", len(gated), float(gated["abs_diff"].max()), bool((gated["abs_diff"] <= tol).all()))

    # orientation -----------------------------------------------------------
    sources = gate["orientation_sources"]
    meta_axes = pd.read_csv(_reference(prereg, sources["barrier"]["file"]), sep="\t").set_index("axis")
    meta_sets = pd.read_csv(_reference(prereg, sources["hs"]["file"]), sep="\t").set_index("axis")
    meta_k0 = pd.read_csv(_reference(prereg, sources["structural_481"]["file"]), sep="\t")
    meta_s8 = pd.read_csv(_reference(prereg, "RUN/disjoint_podocyte_family/compartment_context_meta_results.tsv"), sep="\t").set_index("axis")
    orient_rows = []
    for program in list(settings.programs) + [H.HS_MINUS_BARRIER]:
        if program in AXIS_TARGETS:
            value, source = float(meta_axes.loc[program, "estimate"]), "RUN/primary_meta_results.tsv"
        elif program == H.STRUCTURAL_481:
            hit = meta_k0[(meta_k0["model"] == "S0_structural_unadjusted") & (meta_k0["variance_type"] == "HC3")]
            value, source = float(hit["estimate"].iloc[0]), "K0/podocyte_scaffold_meta.tsv S0 HC3"
        elif program == H.HS_MINUS_BARRIER:
            value, source = float(meta_s8.loc[program, "estimate"]), "RUN/disjoint_podocyte_family meta (S8; orientation of HS)"
        else:
            value, source = float(meta_sets.loc[program, "estimate"]), "RUN/compartment_context_meta_results.tsv"
        declared = orientation_for(settings, program)
        orient_rows.append({"program": program, "declared_orientation": declared, "reference_pooled_estimate": value,
                            "reference": source, "match": float(np.sign(value)) == declared})
    orient = pd.DataFrame(orient_rows)
    add("orientation_matches_reference_sign", len(orient), None, bool(orient["match"].all()))

    # technical QC (FLT/GC) ---------------------------------------------------
    qc_ref = pd.read_csv(_reference(prereg, "RUN/technical_qc.tsv"), sep="\t")
    qc_rows = []
    for mission, data in frozen.primary.items():
        qc_rows.append(H.technical_qc_pairs(H.frame_from_mission(data), [(H.FLT, H.GC)]))
    qc_mine = pd.concat(qc_rows, ignore_index=True)
    merged = qc_mine.merge(qc_ref, left_on=["cohort", "metric"], right_on=["mission", "metric"], suffixes=("", "_ref"))
    numeric = [("n_x", "n_flight"), ("n_y", "n_control"), ("mean_x", "mean_flight"), ("mean_y", "mean_control"),
               ("mean_difference", "mean_difference_ref"), ("hedges_g", "hedges_g_ref"), ("welch_t", "welch_t_ref"), ("welch_p", "welch_p_ref")]
    # Relative scale: read_depth means (~1e7) differ from the TSV-rounded RUN values by one ulp.
    diffs = [np.nanmax(np.abs(merged[a].to_numpy(float) - merged[b].to_numpy(float))
                       / np.maximum(1.0, np.abs(merged[b].to_numpy(float)))) for a, b in numeric if a in merged and b in merged]
    flags_equal = bool((merged["imbalance_flag"].astype(bool) == merged["imbalance_flag_ref"].astype(bool)).all())
    qc_diff = float(np.nanmax(diffs)) if diffs else float("nan")
    add("technical_qc_flt_gc_vs_RUN", len(merged), qc_diff, qc_diff <= tol and flags_equal and len(merged) == len(qc_ref),
        f"{len(merged)} of {len(qc_ref)} RUN rows; flags equal: {flags_equal}; diff relative to max(1,|ref|)")

    # informative gate --------------------------------------------------------
    gates = [gate_table(frozen, lists, settings, list(DECISION), method="mean"),
             gate_table(frozen, lists, settings, list(DECISION), method="median"),
             gate_table(frozen, lists, settings, [H.OSD253_C3H, H.OSD771_LAR, H.OSD462_TOT, H.OSD462_MRNA, H.OSD462_UPX])]
    informative = pd.concat(gates, ignore_index=True)
    informative["analysis"] = np.where(informative["cohort"].isin(DECISION) & (informative["method"] == "mean"), "primary_gate",
                                       np.where(informative["method"] == "median", "S6_median_descriptive", "sensitivity_gate"))
    informative["governs_votes"] = np.select(
        [informative["analysis"] == "primary_gate", informative["analysis"] == "S6_median_descriptive"],
        ["primary, S2-S4, S6 (headline); S8 for the HS-minus-barrier set", "no (S6 uses the primary gate)"],
        default="S5 (C3H) / S7 (LAR) own-cohort gate; OSD-462: descriptive (S1 technically not evaluable)")
    return {
        "summary": pd.DataFrame(summary),
        "gene_lists": genes,
        "scores": score_table,
        "hedges_g": g_table,
        "k0_coefficient": k0_table,
        "orientation": orient,
        "technical_qc": qc_mine,
        "informative": informative,
        "coverage": lists.coverage,
    }


def _settings_from_args(prereg, config, args) -> Settings:
    return prereg_settings(prereg, config, power_reps=getattr(args, "power_reps", None), chunk=args.chunk_size,
                           brute_force_checks=args.brute_force_checks)


def run_reproduction(args: argparse.Namespace, *, log: Callable[[str], None] = print) -> dict[str, pd.DataFrame]:
    """FLT/GC-only reproduction gate (pre-lock); never touches a VIV/BSL column."""
    prereg = load_prereg(Path(args.prereg))
    guard = prereg_guard(Path(args.prereg), repo=REPO, parent_config=str(prereg["parent_config"]), refuse=False)
    with H.blinded():
        provider = RealData(prereg, Path(args.config))
        settings = _settings_from_args(prereg, provider.config, args)
        log("loading frozen FLT/GC missions (frozen loaders only)")
        frozen = provider.frozen(sensitivity=True)
        lists = provider.gene_lists(frozen, settings)
        tables = reproduction_tables(prereg, frozen, lists, settings)
        hashes = pd.DataFrame(preregistered_hashes(prereg))
        values_check = informative_values_check(prereg["classification"]["informative_missions"].get("values"), settings,
                                                tables["informative"])
    tables["hashes"] = hashes
    tables["informative_values_check"] = values_check
    value_problems = informative_values_problems(values_check, allow_unfilled=True)
    n_unfilled = int((values_check["status"] == "unfilled").sum())
    n_compared = int(values_check["status"].isin(("match", "mismatch")).sum())
    value_note = ("classification.informative_missions.values not yet filled; nothing to compare (fill from informative_missions.tsv, "
                  "primary_gate rows)" if n_unfilled else
                  f"{int((values_check['status'] == 'match').sum())} of {n_compared} preregistered cells equal the recomputed gate"
                  + ("; " + "; ".join(value_problems) if value_problems else ""))
    summary = tables["summary"]
    summary = pd.concat([pd.DataFrame([{"check": "preregistered_sha256", "n_compared": len(hashes), "max_abs_diff": np.nan,
                                         "tolerance": np.nan, "pass": bool(hashes["match"].all()), "note": ""}]), summary,
                         pd.DataFrame([{"check": "informative_values_vs_recomputed_gate", "n_compared": n_compared, "max_abs_diff": np.nan,
                                        "tolerance": np.nan, "pass": not value_problems, "note": value_note}])], ignore_index=True)
    tables["summary"] = summary
    outdir = Path(args.results) / OUTPUT_SUBDIR
    outdir.mkdir(parents=True, exist_ok=True)
    names = {"summary": "reproduction_summary.tsv", "hashes": "reproduction_hashes.tsv", "gene_lists": "reproduction_gene_lists.tsv",
             "scores": "reproduction_scores.tsv", "hedges_g": "reproduction_hedges_g.tsv", "k0_coefficient": "reproduction_k0_coefficient.tsv",
             "orientation": "reproduction_orientation.tsv", "technical_qc": "reproduction_technical_qc_flt_gc.tsv",
             "informative": "informative_missions.tsv", "coverage": "frozen_gene_lists.tsv",
             "informative_values_check": "informative_values_check.tsv"}
    for key, name in names.items():
        _write(tables[key], outdir / name)
    manifest = {
        "analysis_id": prereg.get("analysis_id"),
        "mode": "reproduction_only (FLT/GC frozen loaders; no VIV/BSL column read)",
        "guard": guard,
        "prereg_sha256": sha256(Path(args.prereg)),
        "settings": _settings_dict(settings),
        "passed": bool(summary["pass"].all()),
        "informative_values_check": values_check.to_dict("records"),
        "input_sha256": provider.input_hashes(),
        "software": _software(),
    }
    (outdir / "reproduction_manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")
    log(summary.to_string(index=False))
    log(f"\nWrote {outdir}")
    if not summary["pass"].all():
        raise ReproductionError("reproduction gate failed: " + ", ".join(summary.loc[~summary["pass"], "check"]))
    return tables


# --------------------------------------------------------------------------- power (pre-lock)


def power_cohorts(frozen: FrozenInputs, lists: GeneLists, settings: Settings, rules: H.ClassificationRules
                  ) -> tuple[list[H.PowerCohort], dict[str, np.ndarray], pd.DataFrame]:
    cohorts, informative, gates = [], {}, []
    for mission in DECISION:
        data = frozen.cohorts[mission]
        programs = programs_for(lists, mission, settings.headline)
        scores = flt_gc_scores(data, programs)
        blocks = settings.blocks(mission)
        n = settings.n(mission)
        H.check_design(H.frame_from_mission(data), blocks, {H.FLT: n["FLT"], H.GC: n["GC"]})
        orient = {p: settings.orientation[p] for p in settings.headline}
        cohorts.append(H.PowerCohort.from_scores(mission, scores, data.metadata, blocks, orient, dict(zip(blocks, n["VIV"]))))
        gate = H.informative_gate(scores, data.metadata, orient, blocks=blocks, ci_level=rules.ci_level)
        gate.insert(0, "cohort", mission)
        gates.append(gate)
        informative[mission] = gate["informative"].to_numpy()
    return cohorts, informative, pd.concat(gates, ignore_index=True)


def decisive_bound(summary: pd.DataFrame) -> pd.DataFrame:
    """Per target, the largest simulated P(decisive label) over scenarios (overall and by simulation):
    the candidate value for the UNRESOLVED template's ``<power>`` slot (power_simulated.results.p_decisive)."""
    rows = []
    for target, sub in summary.groupby("target", sort=False):
        row = {"target": target, "p_decisive_max_all_scenarios": float(sub["p_decisive"].max()),
               "scenario_at_max": str(sub.loc[sub["p_decisive"].idxmax(), "scenario"])}
        for simulation, part in sub.groupby("simulation", sort=False):
            row[f"p_decisive_max_{simulation}"] = float(part["p_decisive"].max())
        rows.append(row)
    return pd.DataFrame(rows)


def run_power(args: argparse.Namespace, *, log: Callable[[str], None] = print) -> dict[str, pd.DataFrame]:
    """Preregistered power simulation from FLT/GC scores only (pre-lock)."""
    prereg = load_prereg(Path(args.prereg))
    rules = H.parse_classification(prereg)
    with H.blinded():
        provider = RealData(prereg, Path(args.config))
        settings = _settings_from_args(prereg, provider.config, args)
        frozen = provider.frozen(sensitivity=False)
        lists = provider.gene_lists(frozen, settings)
        cohorts, informative, gates = power_cohorts(frozen, lists, settings, rules)
    inputs = []
    for cohort in cohorts:
        for p, program in enumerate(cohort.programs):
            row = {"cohort": cohort.mission, "program": program, "orientation": cohort.orientation[p],
                   "a_obs": cohort.a_obs()[p], "pooled_within_cell_sd": cohort.pooled_sd()[p]}
            for b in cohort.blocks:
                row[f"sd_FLT_{b}"] = cohort.cell_sd(H.FLT, b)[p]
                row[f"sd_GC_{b}"] = cohort.cell_sd(H.GC, b)[p]
                row[f"n_VIV_{b}"] = cohort.n_viv[b]
            corr = cohort.correlation()
            for q, other in enumerate(cohort.programs):
                row[f"within_cell_corr__{other}"] = corr[p, q]
            inputs.append(row)
    seed = settings.seed_for("power_simulation")
    log(f"power simulation: {settings.power_reps} replicates per scenario, seed {seed}")
    result = H.simulate_power(cohorts, rules, informative, reps=settings.power_reps, seed=seed, primary=settings.primary)
    outdir = Path(args.results) / OUTPUT_SUBDIR
    outdir.mkdir(parents=True, exist_ok=True)
    _write(pd.DataFrame(inputs), outdir / "power_inputs.tsv")
    _write(gates, outdir / "power_informative_gate.tsv")
    for key in ("mission", "program", "paper", "summary"):
        _write(result[key], outdir / f"power_{key}_labels.tsv" if key != "summary" else outdir / "power_summary.tsv")
    bound = decisive_bound(result["summary"])
    _write(bound, outdir / "power_decisive_bound.tsv")
    result["decisive_bound"] = bound
    manifest = {
        "analysis_id": prereg.get("analysis_id"),
        "mode": "power_only (FLT/GC frozen loaders; no VIV/BSL column read)",
        "seed": seed,
        "seed_stream": "SeedSequence(seed).spawn(n_missions); each mission child spawned once per scenario; "
                       "headline programs drawn jointly with the pooled FLT/GC within-cell correlation",
        "replicates": settings.power_reps,
        "scenarios": H.power_scenarios(),
        "rules": rules.as_dict(),
        "permutation_leg": "omitted (HC3 legs only), as preregistered",
        "deviations": list(settings.deviations),
        "prereg_sha256": sha256(Path(args.prereg)),
        "software": _software(),
    }
    (outdir / "power_manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")
    log(result["summary"].to_string(index=False))
    log(f"\nWrote {outdir}")
    result["inputs"] = pd.DataFrame(inputs)
    result["gates"] = gates
    return result


# --------------------------------------------------------------------------- validate (no data)


def run_validate(args: argparse.Namespace, *, log: Callable[[str], None] = print) -> dict[str, object]:
    """Parse and check the preregistration as a real run would; reads no expression data."""
    prereg = load_prereg(Path(args.prereg))
    rules = H.parse_classification(prereg)
    hashes = check_input_hashes(prereg)
    config = analysis_config(prereg, Path(args.config))
    settings = _settings_from_args(prereg, config, args)
    allocation = check_allocation_table(settings)
    guard = prereg_guard(Path(args.prereg), repo=REPO, parent_config=str(prereg["parent_config"]), refuse=False)
    # Keys only (no data): --reproduction-only compares filled values with the recomputed gate.
    values_check = informative_values_check(prereg["classification"]["informative_missions"].get("values"), settings)
    summary = {
        "mode": "validate_prereg_only (no expression data loaded)",
        "analysis_id": prereg.get("analysis_id"),
        "status": prereg.get("status"),
        "lock_date": prereg.get("lock_date"),
        "rules": rules.as_dict(),
        "settings": _settings_dict(settings),
        "allocation_counts_check": allocation,
        "preregistered_sha256": hashes,
        "gene_map_in_memory": config["gene_mapping"]["path"],
        "guard": guard,
        "full_run_would_refuse": guard["prereg_guard"] != "clean",
        "unfilled_fields": H.unfilled_fields(prereg),
        "informative_values_keys": {
            "status": sorted(set(values_check["status"])),
            "problems": informative_values_problems(values_check, allow_unfilled=True),
            "note": "keys only (no data read); --reproduction-only compares filled values with the recomputed FLT/GC gate",
        },
    }
    log(json.dumps(summary, indent=2, default=str))
    outdir = Path(args.results) / OUTPUT_SUBDIR
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "validate_prereg.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    return summary


# --------------------------------------------------------------------------- full run (post-lock)


@dataclass
class MissionAnalysis:
    """One analysis x cohort: scores, contrasts, QC, exact p and labels."""

    analysis: str
    cohort: str
    programs: tuple[str, ...]
    scores: pd.DataFrame
    estimate: H.ContrastEstimate
    label_estimate: H.ContrastEstimate
    qc: pd.DataFrame
    technical: bool
    secondary_flags: list[str]
    permutation: dict[str, H.RelabelingResult]
    labels: dict[str, dict[str, object]]
    informative: dict[str, bool]
    hc3_only: bool
    covariates: tuple[str, ...]


def analyze_mission(
    analysis: str,
    frame: H.ArmFrame,
    programs: Mapping[str, H.ProgramSpec],
    settings: Settings,
    rules: H.ClassificationRules,
    *,
    blocks: Sequence[str] | None,
    informative: Mapping[str, bool],
    labelled: Sequence[str],
    family: Sequence[str],
    counts: Mapping[str, int],
    pairs: Sequence[str] = THREE_PAIRS,
    method: str = "mean",
    reference_arms: Sequence[str] = H.REFERENCE_ARMS,
    covariates: Sequence[str] = (),
    technical_override: bool | None = None,
    log: Callable[[str], None] = print,
) -> MissionAnalysis:
    frame3 = frame.with_arms(H.ARMS3)
    orientation = {p: orientation_for(settings, p) for p in programs}
    scores = H.score_frame(frame3, programs, reference_arms=reference_arms, method=method)
    estimate = H.three_arm_contrasts(scores, frame3.metadata, orientation, blocks=blocks)
    qc = H.technical_qc_pairs(frame3, QC_PAIRS3, cohort=frame.cohort)
    qc.insert(0, "analysis", analysis)
    technical, secondary = H.qc_flags(qc, QC_PAIR_NAMES)
    if technical_override is not None:
        # The preregistration states this flag as known before the lock (S1: OSD-462 FLT-VIV
        # coverage); the label uses the stated value and the recomputed audit must agree.
        if bool(technical) != bool(technical_override):
            raise H.ContractError(f"{analysis}/{frame.cohort}: recomputed {H.PRIMARY_QC_METRIC} flag {technical} differs from "
                                  f"the preregistered known_before_lock value {technical_override}")
        technical = bool(technical_override)
    permutation = {}
    for pair in pairs:
        if pair not in counts:
            raise H.ContractError(f"{analysis}/{frame.cohort}: no preregistered allocation count for {pair}")
        problem = H.build_relabeling_problem(frame3, programs, pair, blocks=blocks or list(pd.unique(frame3.metadata["block"])),
                                             reference_arms=reference_arms, method=method)
        t_obs = H.observed_pair_t(scores, frame3.metadata, pair, blocks or list(pd.unique(frame3.metadata["block"])))
        permutation[pair] = H.exact_relabeling_test(
            problem, t_obs, expected_allocations=counts[pair], family=family, n_brute_force_checks=settings.brute_force_checks,
            check_seed=settings.seed, chunk=settings.chunk, log=log,
        )
    label_estimate, hc3_only = estimate, False
    if covariates:
        label_estimate = H.covariate_contrasts(scores, frame3.metadata, frame3.qc[list(covariates)], orientation, blocks=blocks)
        hc3_only = True
    labels = {}
    for program in labelled:
        j = list(programs).index(program)
        p = {pair: float(result.p_exact[j]) for pair, result in permutation.items()}
        values = H.mission_values(label_estimate, program, technical=technical, informative=bool(informative[program]), p=p)
        out = H.classify_missions(values, rules, permutation_leg=not hc3_only)
        labels[program] = {k: (v[0] if isinstance(v, np.ndarray) else v) for k, v in out.items()}
    return MissionAnalysis(analysis, frame.cohort, tuple(programs), scores, estimate, label_estimate, qc, technical, secondary,
                           permutation, labels, dict(informative), hc3_only, tuple(covariates))


def _contrast_rows(ma: MissionAnalysis, settings: Settings) -> pd.DataFrame:
    tables = [ma.estimate.table(extra={"analysis": ma.analysis, "cohort": ma.cohort, "estimator": "unadjusted"})]
    if ma.label_estimate is not ma.estimate:
        tables.append(ma.label_estimate.table(extra={"analysis": ma.analysis, "cohort": ma.cohort,
                                                     "estimator": "covariate:" + "+".join(ma.covariates)}))
    table = pd.concat(tables, ignore_index=True)
    table["role"] = [_role(p, settings) for p in table["program"]]
    table["pair"] = table["contrast"].map(H.CONTRAST_PAIR)
    p_exact, p_family = [], []
    for program, pair, estimator in zip(table["program"], table["pair"], table["estimator"]):
        result = ma.permutation.get(pair) if isinstance(pair, str) and estimator == "unadjusted" else None
        j = ma.programs.index(program)
        p_exact.append(float(result.p_exact[j]) if result is not None else np.nan)
        p_family.append(float(result.p_family[j]) if result is not None else np.nan)
    table["p_exact"] = p_exact
    table["p_family_max_t"] = p_family
    return table


def _role(program: str, settings: Settings) -> str:
    if program in settings.primary:
        return "primary"
    if program in settings.key_secondary:
        return "key_secondary"
    if program == H.HS_MINUS_BARRIER:
        return "S8_replacement"
    return "descriptive"


def _label_rows(ma: MissionAnalysis) -> list[dict[str, object]]:
    rows = []
    for program, out in ma.labels.items():
        rows.append({
            "analysis": ma.analysis, "cohort": ma.cohort, "program": program, "label": out["label"],
            "descriptive_label": out["descriptive_label"], "sublabels": out["sublabels"],
            "descriptive_sublabels": out["descriptive_sublabels"], "technical": ma.technical,
            "informative": ma.informative[program], "hc3_only_label": ma.hc3_only, "covariates": "+".join(ma.covariates),
            **{f"{k}": out[k] for k in out if k.startswith("ci_")},
        })
    return rows


def program_labels(analysis: str, missions: Sequence[MissionAnalysis], programs: Sequence[str],
                   rules: H.ClassificationRules, primary: Sequence[str]) -> tuple[pd.DataFrame, str]:
    rows, labels = [], {}
    for program in programs:
        votes = [np.array([m.labels[program]["label"]], dtype=object) for m in missions if program in m.labels]
        out = H.classify_program(votes, rules)
        labels[program] = out["label"][0]
        cast = {m.cohort: str(m.labels[program]["label"]) for m in missions if program in m.labels}
        rows.append({"analysis": analysis, "program": program, "label": out["label"][0], "n_votes": int(out["n_votes"][0]),
                     "sublabels": out["sublabels"][0], "missions": "|".join(m.cohort for m in missions),
                     "mission_labels": "|".join(f"{c}:{lab}" for c, lab in cast.items()),
                     "voting_missions": "|".join(c for c, lab in cast.items() if lab not in rules.gating_labels),
                     "gated_missions": "|".join(f"{c}:{lab}" for c, lab in cast.items() if lab in rules.gating_labels)})
    verdict = H.paper_verdict([np.array([labels[p]], dtype=object) for p in primary if p in labels], rules)[0] if all(p in labels for p in primary) else ""
    return pd.DataFrame(rows), verdict


def analyze_full(
    frames: Mapping[str, H.ArmFrame],
    lists: GeneLists,
    settings: Settings,
    rules: H.ClassificationRules,
    prereg_informative: Mapping[str, Mapping[str, bool]],
    gates: pd.DataFrame,
    *,
    technical_override_s1: bool | None = True,
    log: Callable[[str], None] = print,
) -> dict[str, object]:
    """Everything after the lock: primary, labels, permutation, Fieller, g, pooled, QC, S1-S8, context."""
    names = list(settings.programs)
    headline = list(settings.headline)

    def gate_for(cohort: str, method: str = "mean", program_names: Sequence[str] = names) -> dict[str, bool]:
        sub = gates[(gates["cohort"] == cohort) & (gates["method"] == method)].set_index("program")
        return {p: bool(sub.loc[p, "informative"]) for p in program_names}

    primary_gate = {m: {p: prereg_informative[p][m] for p in headline} for m in DECISION}
    for mission in DECISION:
        recomputed = gate_for(mission, program_names=headline)
        if recomputed != primary_gate[mission]:
            raise H.ContractError(f"{mission}: recomputed informative gate {recomputed} differs from the preregistered {primary_gate[mission]}")
    for mission in DECISION:
        n = settings.n(mission)
        H.check_design(frames[mission].with_arms(H.ARMS3), settings.blocks(mission), {H.FLT: n["FLT"], H.GC: n["GC"], H.VIV: n["VIV"]})

    analyses: dict[str, dict[str, MissionAnalysis]] = {}
    contrast_tables, label_rows, program_tables, verdicts, perm_tables, qc_tables = [], [], [], [], [], []

    def record(analysis: str, missions: Sequence[MissionAnalysis], programs: Sequence[str], primary: Sequence[str]) -> None:
        analyses[analysis] = {m.cohort: m for m in missions}
        for m in missions:
            if m.analysis != analysis:  # reused (e.g. the other decision mission's primary fit)
                continue
            contrast_tables.append(_contrast_rows(m, settings))
            label_rows.extend(_label_rows(m))
            for result in m.permutation.values():
                table = result.table()
                table.insert(0, "analysis", analysis)
                perm_tables.append(table)
            qc_tables.append(m.qc)
        table, verdict = program_labels(analysis, missions, programs, rules, primary)
        program_tables.append(table)
        verdicts.append({"analysis": analysis, "paper_verdict": verdict, "primary_programs": "|".join(primary)})

    def run(analysis, cohort, frame, programs, *, blocks, informative, labelled, family, counts, **kw) -> MissionAnalysis:
        log(f"[{analysis}] {cohort}")
        return analyze_mission(analysis, frame, programs, settings, rules, blocks=blocks, informative=informative,
                               labelled=labelled, family=family, counts=counts, log=log, **kw)

    # primary ---------------------------------------------------------------
    primary = [run("primary", m, frames[m], programs_for(lists, m, names), blocks=settings.blocks(m), informative=primary_gate[m],
                   labelled=headline, family=headline, counts=settings.allocation_counts[m]) for m in DECISION]
    record("primary", primary, headline, settings.primary)

    # S1: OSD-462 preparations (estimates only; technically not evaluable) ---------
    # technical_qc.known_before_lock: FLT-VIV coverage flagged in totRNA, mRNA and UPX, so S1
    # labels are NOT_EVALUABLE_TECHNICAL whatever the recomputed audit says (it must agree).
    s1_counts = settings.allocation_counts["S1_osd462"]
    s1_technical = technical_override_s1
    for cohort, prep in zip(S1_COHORTS, ("totRNA", "mRNA", "UPX")):
        if cohort not in frames:
            continue
        ma = run("S1_osd462_" + prep, cohort, frames[cohort], programs_for(lists, cohort, names), blocks=None,
                 informative=gate_for(cohort, program_names=headline), labelled=headline, family=headline,
                 counts={"FLT_VIV": s1_counts[prep], "GC_VIV": s1_counts[prep]}, pairs=VIV_PAIRS,
                 technical_override=s1_technical)
        record("S1_osd462_" + prep, primary + [ma], headline, settings.primary)

    # S2: drop the 35% ERCC VIV animal -----------------------------------------
    s2_frame = frames[H.OSD253_C57].drop([settings.s2_animal], cohort=H.OSD253_C57)
    s2 = run("S2_drop_osd253_v3", H.OSD253_C57, s2_frame, programs_for(lists, H.OSD253_C57, names), blocks=settings.blocks(H.OSD253_C57),
             informative=primary_gate[H.OSD253_C57], labelled=headline, family=headline,
             counts=settings.allocation_counts["S2_drop_osd253_v3"], pairs=VIV_PAIRS)
    record("S2_drop_osd253_v3", [s2, primary[1]], headline, settings.primary)

    # S3: secondary-flag covariates (HC3-only labels) ---------------------------
    s3 = []
    for m, ma in zip(DECISION, primary):
        if ma.secondary_flags:
            s3.append(run("S3_qc_covariate", m, frames[m], programs_for(lists, m, names), blocks=settings.blocks(m),
                          informative=primary_gate[m], labelled=headline, family=headline, counts={}, pairs=(),
                          covariates=ma.secondary_flags))
        else:
            s3.append(ma)
    record("S3_qc_covariate", s3, headline, settings.primary)

    # S4: symmetric reference ---------------------------------------------------
    s4 = [run("S4_symmetric_reference", m, frames[m], programs_for(lists, m, names), blocks=settings.blocks(m),
              informative=primary_gate[m], labelled=headline, family=headline, counts=settings.allocation_counts[m],
              reference_arms=H.ARMS3) for m in DECISION]
    record("S4_symmetric_reference", s4, headline, settings.primary)

    # S5: C3H in place of C57 (moderator) ----------------------------------------
    if H.OSD253_C3H in frames:
        c3h = run("S5_osd253_c3h", H.OSD253_C3H, frames[H.OSD253_C3H], programs_for(lists, H.OSD253_C3H, names),
                  blocks=settings.blocks(H.OSD253_C57), informative=gate_for(H.OSD253_C3H, program_names=headline),
                  labelled=headline, family=headline, counts=settings.allocation_counts["S5_osd253_c3h"], pairs=VIV_PAIRS,
                  covariates=("uniquely_mapped_percent",))
        record("S5_osd253_c3h", [c3h, primary[1]], headline, settings.primary)

    # S6: median score, brute-force permutation ----------------------------------
    # Same (program, mission) cells as the primary, so the preregistered primary gate applies
    # (as for S2-S4); the median-score FLT/GC gate is reported in habitat_informative_gate.tsv.
    s6 = [run("S6_median_score", m, frames[m], programs_for(lists, m, names), blocks=settings.blocks(m),
              informative=primary_gate[m], labelled=headline, family=headline,
              counts=settings.allocation_counts[m], method="median") for m in DECISION]
    record("S6_median_score", s6, headline, settings.primary)

    # S7: LAR in place of ISS-T (moderator) --------------------------------------
    if H.OSD771_LAR in frames:
        lar = run("S7_osd771_lar", H.OSD771_LAR, frames[H.OSD771_LAR], programs_for(lists, H.OSD771_LAR, names),
                  blocks=settings.blocks(H.OSD771_IST), informative=gate_for(H.OSD771_LAR, program_names=headline),
                  labelled=headline, family=headline, counts=settings.allocation_counts["S7_osd771_lar"], pairs=VIV_PAIRS,
                  covariates=("rin",))
        record("S7_osd771_lar", [primary[0], lar], headline, settings.primary)

    # S8: HS minus the barrier core -------------------------------------------------
    s8_names = [H.HS_MINUS_BARRIER if p == H.PODOCYTE_HS else p for p in headline]
    s8_primary = [H.HS_MINUS_BARRIER if p == H.PODOCYTE_HS else p for p in settings.primary]
    s8 = []
    for m in DECISION:
        informative = dict(primary_gate[m])
        informative[H.HS_MINUS_BARRIER] = gate_for(m, program_names=[H.HS_MINUS_BARRIER])[H.HS_MINUS_BARRIER]
        s8.append(run("S8_hs_minus_barrier", m, frames[m], programs_for(lists, m, s8_names), blocks=settings.blocks(m),
                      informative=informative, labelled=s8_names, family=s8_names, counts=settings.allocation_counts[m]))
    record("S8_hs_minus_barrier", s8, s8_names, s8_primary)

    contrasts = pd.concat(contrast_tables, ignore_index=True)
    mission_labels = pd.DataFrame(label_rows)
    programs_table = pd.concat(program_tables, ignore_index=True)
    verdict_table = pd.DataFrame(verdicts)
    programs_table = robustness_statements(programs_table, settings)

    # rho / Fieller, Hedges g, pooled ---------------------------------------------
    rho_rows, g_rows = [], []
    for analysis, per in analyses.items():
        for cohort, ma in per.items():
            if ma.analysis != analysis:
                continue
            rho = H.rho_fieller(ma.label_estimate)
            rho.insert(0, "analysis", analysis)
            rho.insert(1, "cohort", cohort)
            rho_rows.append(rho)
            if analysis != "primary":
                continue
            frame3 = frames[cohort].with_arms(H.ARMS3)
            for program in ma.programs:
                s = orientation_for(settings, program)
                for pair, (x, y) in H.PAIRS.items():
                    g = H.contrast_hedges_g(ma.scores[program], frame3.metadata, x, y, s)
                    g.pop("strata")
                    g_rows.append({"analysis": analysis, "cohort": cohort, "program": program, "pair": pair, "oriented": True, **g})
    pooled_rows = []
    prim = contrasts[(contrasts["analysis"] == "primary") & (contrasts["estimator"] == "unadjusted")]
    for (program, contrast), sub in prim.groupby(["program", "contrast"], sort=False):
        fit = H.pooled_fixed_effect(sub["estimate"], sub["standard_error"] ** 2)
        pooled_rows.append({"program": program, "contrast": contrast, "missions": "|".join(sub["cohort"]),
                            "method": "inverse-variance fixed effect (HC3 variances), k=2, descriptive", **fit})

    # descriptive context ----------------------------------------------------------
    basal = basal_context(frames, lists, settings)
    light = light_context(frames, lists, settings, contrasts)
    context_qc = context_qc_table(frames)

    scores = []
    for m in primary:
        table = m.scores.copy()
        table.insert(0, "cohort", m.cohort)
        table.insert(1, "condition", frames[m.cohort].metadata.loc[table.index, "condition"].to_numpy())
        table.insert(2, "block", frames[m.cohort].metadata.loc[table.index, "block"].to_numpy())
        scores.append(table.reset_index().rename(columns={"index": "animal"}))
    return {
        "contrasts": contrasts,
        "mission_labels": mission_labels,
        "program_labels": programs_table,
        "paper_verdict": verdict_table,
        "rho": pd.concat(rho_rows, ignore_index=True),
        "hedges_g": pd.DataFrame(g_rows),
        "pooled": pd.DataFrame(pooled_rows),
        "permutation": pd.concat(perm_tables, ignore_index=True),
        "technical_qc": pd.concat(qc_tables + [context_qc], ignore_index=True),
        "basal": basal,
        "light": light,
        "scores": pd.concat(scores, ignore_index=True),
        "analyses": analyses,
    }


ROBUSTNESS = ("S1_osd462_totRNA", "S1_osd462_mRNA", "S1_osd462_UPX", "S2_drop_osd253_v3", "S3_qc_covariate",
              "S4_symmetric_reference", "S6_median_score", "S8_hs_minus_barrier")
MODERATORS = {"S5_osd253_c3h": "C3H", "S7_osd771_lar": "LAR"}
SUBSTITUTED = {H.OSD253_C3H: H.OSD253_C57, H.OSD771_LAR: H.OSD771_IST}  # S5 / S7 cohort -> decision mission it replaces


def _gating_reason(gated: str) -> str:
    parts = []
    for item in filter(None, str(gated).split("|")):
        cohort, _, label = item.partition(":")
        parts.append(f"{cohort} {'not informative (FLT-GC gate)' if label == H.NOT_INFORMATIVE else 'technically not evaluable'}")
    return "; ".join(parts) if parts else "no vote"


def robustness_statements(table: pd.DataFrame, settings: Settings) -> pd.DataFrame:
    """'label not robust to <id>' (S1-S4, S6, S8) or 'differs in C3H/LAR' (S5, S7); never changes primary.

    A sensitivity whose program label is NOT_EVALUABLE only because its cells are gated
    (FLT-GC informative gate or technical flag; no vote) while the primary has a vote is
    reported as 'not evaluable under <id> (...)', not as non-robustness or a moderator
    difference. When the voting missions differ from the primary's (S5/S7 substitute a cohort
    with its own FLT-GC gate), the statement says so.
    """
    primary = table[table["analysis"] == "primary"].set_index("program")
    statements, same_votes = [], []
    for _, row in table.iterrows():
        analysis, program, label = row["analysis"], row["program"], row["label"]
        base_program = H.PODOCYTE_HS if program == H.HS_MINUS_BARRIER else program
        if analysis == "primary" or base_program not in primary.index:
            statements.append("")
            same_votes.append(np.nan)
            continue
        reference = primary.loc[base_program]
        votes = {SUBSTITUTED.get(c, c) for c in filter(None, str(row.get("voting_missions", "")).split("|"))}
        ref_votes = set(filter(None, str(reference.get("voting_missions", "")).split("|")))
        same = votes == ref_votes
        same_votes.append(bool(same))
        sid = MODERATORS.get(analysis) or analysis.split("_")[0]
        vote_note = "" if same else (f"; voting missions differ from primary ({'|'.join(sorted(ref_votes)) or 'none'} -> "
                                     f"{str(row.get('voting_missions', '')) or 'none'}; {_gating_reason(row.get('gated_missions', ''))})")
        if label == "NOT_EVALUABLE" and reference["label"] != "NOT_EVALUABLE":
            statements.append(f"not evaluable under {analysis.split('_')[0]} ({_gating_reason(row.get('gated_missions', ''))})")
        elif label == reference["label"]:
            statements.append("same label as primary" + vote_note)
        elif analysis in MODERATORS:
            statements.append(f"differs in {sid} (moderator; not non-robustness or replication)" + vote_note)
        else:
            statements.append(f"label not robust to {sid}" + vote_note)
    table = table.copy()
    table["versus_primary"] = statements
    table["same_voting_missions_as_primary"] = same_votes
    return table


def basal_context(frames: Mapping[str, H.ArmFrame], lists: GeneLists, settings: Settings) -> pd.DataFrame:
    """VIV-BSL and GC-BSL (age/time contrasts, not a habitat placebo); scores projected on FLT+GC."""
    plan = [(H.OSD771_IST, ("VIV", "GC")), (H.OSD253_C57, ("VIV", "GC")), (H.OSD462_TOT, ("VIV", "GC")), (H.OSD163, ("GC",))]
    names = list(settings.programs)
    rows = []
    for cohort, arms in plan:
        if cohort not in frames:
            continue
        frame = frames[cohort]
        scores = H.score_frame(frame, programs_for(lists, cohort, names))
        orientation = {p: orientation_for(settings, p) for p in names}
        for arm in arms:
            est = H.pair_contrast(scores, frame.metadata, arm, H.BSL, orientation=orientation)
            table = est.table()
            table.insert(0, "cohort", cohort)
            table["oriented"] = True
            table["model"] = ("one contrast of all " + arm + " animals (duration cells, equal weights) vs one BSL cell, HC3"
                              if cohort == H.OSD253_C57 else "cell means, HC3")
            gs = []
            for program in names:
                s = orientation[program]
                if cohort == H.OSD253_C57:
                    sub = frame.metadata[frame.metadata["condition"].isin([arm, H.BSL])]
                    x = scores.loc[sub.index[sub["condition"] == arm], program]
                    y = scores.loc[sub.index[sub["condition"] == H.BSL], program]
                    g = H.hedges_g(x, y)
                    gs.append((s * g.estimate, g.variance, "strata pooled"))
                else:
                    g = H.contrast_hedges_g(scores[program], frame.metadata, arm, H.BSL, s)
                    gs.append((g["estimate_g"], g["variance"], "per-block fixed effect"))
            qc = H.technical_qc_pairs(frame, [(arm, H.BSL)])
            primary_flag, secondary = H.qc_flags(qc, [f"{arm}-{H.BSL}"])
            table["qc_primary_metric_flag"] = primary_flag
            table["qc_secondary_flags"] = "|".join(secondary)
            table["hedges_g"] = [x[0] for x in gs]
            table["hedges_g_variance"] = [x[1] for x in gs]
            table["hedges_g_method"] = [x[2] for x in gs]
            rows.append(table)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def light_context(frames: Mapping[str, H.ArmFrame], lists: GeneLists, settings: Settings, contrasts: pd.DataFrame) -> pd.DataFrame:
    """OSD-253 C57 GCrerun blue - white (2021 batch, day25/day75, HC3), beside OSD-253 c. No label."""
    frame = frames.get(H.OSD253_C57)
    if frame is None or H.GCR_BLUE not in frame.arms():
        return pd.DataFrame()
    headline = list(settings.headline)
    scores = H.score_frame(frame, programs_for(lists, H.OSD253_C57, headline))
    orientation = {p: orientation_for(settings, p) for p in headline}
    table = H.pair_contrast(scores, frame.metadata, H.GCR_BLUE, H.GCR_WHITE, orientation=orientation,
                            blocks=settings.blocks(H.OSD253_C57)).table()
    c = contrasts[(contrasts["analysis"] == "primary") & (contrasts["cohort"] == H.OSD253_C57) & (contrasts["contrast"] == "c")
                  & (contrasts["estimator"] == "unadjusted")].set_index("program")
    table["osd253_c_estimate"] = [float(c.loc[p, "estimate"]) for p in table["program"]]
    table["osd253_c_ci_low"] = [float(c.loc[p, "ci_low"]) for p in table["program"]]
    table["osd253_c_ci_high"] = [float(c.loc[p, "ci_high"]) for p in table["program"]]
    table.insert(0, "cohort", H.OSD253_C57)
    table["note"] = "projected on the OSD-253 C57 FLT+GC reference; blue-LED component within the 2021 batch; no label"
    return table


def context_qc_table(frames: Mapping[str, H.ArmFrame]) -> pd.DataFrame:
    plan = [(H.OSD771_IST, ((H.VIV, H.BSL), (H.GC, H.BSL))), (H.OSD253_C57, ((H.VIV, H.BSL), (H.GC, H.BSL), (H.GCR_BLUE, H.GCR_WHITE))),
            (H.OSD462_TOT, ((H.VIV, H.BSL), (H.GC, H.BSL))), (H.OSD163, ((H.GC, H.BSL),))]
    rows = []
    for cohort, pairs in plan:
        if cohort in frames:
            pairs = [p for p in pairs if set(p) <= set(frames[cohort].arms())]
            table = H.technical_qc_pairs(frames[cohort], pairs)
            table.insert(0, "analysis", "descriptive_context")
            rows.append(table)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


DECISIVE_PROBABILITY_KEYS = ("p_decisive", "p_decisive_max", "p_decisive_bound")


def decisive_probability(prereg: Mapping[str, object], program: str) -> float:
    """The simulated decisive-label probability for ``program`` from ``power_simulated.results``.

    Accepted forms (first match): ``results.<key>`` a number, or ``results.<key>.<program>`` a
    number, for ``<key>`` in DECISIVE_PROBABILITY_KEYS. Raises ContractError otherwise, so the
    UNRESOLVED template's ``<power>`` slot is never filled with free text.
    """
    results = (prereg.get("power_simulated") or {}).get("results")
    if isinstance(results, Mapping):
        for key in DECISIVE_PROBABILITY_KEYS:
            value = results.get(key)
            if isinstance(value, Mapping):
                value = value.get(program)
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                return float(value)
    raise H.ContractError(
        f"power_simulated.results gives no numeric decisive-label probability for {program} "
        f"(expected results.p_decisive or results.p_decisive.<program>)"
    )


SLOT_PATTERN = re.compile(r"<[^<>]+>|\((?:m|c), CI\)|\b(?:m|c) \(CI\)")


def report_sentences(prereg: Mapping[str, object], result: Mapping[str, object], settings: Settings) -> pd.DataFrame:
    """Fill the preregistered reporting templates from labels and estimates (slots only, no free text).

    Every sentence names the program (podocyte HS with 'which overlaps the structural program
    (K0)'), the template with its slots filled, then -- in the same sentence -- m and c with
    95% CIs for each decision mission, n per arm per stratum, and the S1 (OSD-462 totRNA)
    estimate. Asserts that no slot or '(m, CI)' / '(c, CI)' token remains and that no phrase from
    ``reporting_language.never`` appears.
    """
    templates = prereg.get("reporting_language") or {}
    never = [str(x).lower() for x in templates.get("never") or []]
    contrasts = result["contrasts"]
    prim = contrasts[(contrasts["analysis"] == "primary") & (contrasts["estimator"] == "unadjusted")]
    labels = result["program_labels"]
    labels = labels[labels["analysis"] == "primary"].set_index("program")
    mission_labels = result["mission_labels"]
    rows = []

    def ci(program: str, cohort: str, contrast: str) -> str:
        r = prim[(prim["program"] == program) & (prim["cohort"] == cohort) & (prim["contrast"] == contrast)].iloc[0]
        return f"{r['estimate']:.3f} (95% CI {r['ci_low']:.3f} to {r['ci_high']:.3f})"

    def s1_text(program: str) -> str:
        sub = contrasts[(contrasts["analysis"] == "S1_osd462_totRNA") & (contrasts["cohort"] == H.OSD462_TOT)
                        & (contrasts["program"] == program) & (contrasts["estimator"] == "unadjusted")]
        if sub.empty:
            return "S1 (OSD-462 totRNA) not available"
        m = sub[sub["contrast"] == "m"].iloc[0]
        c = sub[sub["contrast"] == "c"].iloc[0]
        return (f"S1 (OSD-462 totRNA, technically not evaluable, estimates only) m = {m['estimate']:.3f} "
                f"(95% CI {m['ci_low']:.3f} to {m['ci_high']:.3f}), c = {c['estimate']:.3f} "
                f"(95% CI {c['ci_low']:.3f} to {c['ci_high']:.3f})")

    def n_text() -> str:
        parts = []
        for mission in DECISION:
            n, blocks = settings.n(mission), settings.blocks(mission)
            cells = ", ".join(f"{arm} {'/'.join(str(x) for x in n[arm])}" for arm in ("FLT", "GC", "VIV"))
            parts.append(f"{mission} ({'/'.join(blocks)}): {cells}")
        return "n per arm per stratum " + "; ".join(parts)

    for program in settings.headline:
        label = str(labels.loc[program, "label"])
        template = str(templates.get(label, ""))
        if not template:
            raise H.ContractError(f"reporting_language has no template for program label {label}")
        ml = mission_labels[(mission_labels["analysis"] == "primary") & (mission_labels["program"] == program)].set_index("cohort")["label"]
        decisive = [m for m in DECISION if ml.get(m) in (H.FLT_RETAINS, H.GC_DEVIATES)]
        mission = decisive[0] if decisive else DECISION[0]
        other = [m for m in DECISION if m != mission][0]
        both = label in ("COMPARATOR_ROBUST", "GC_DEPENDENT")
        cohorts = list(DECISION) if both else [mission]
        m_text = "; ".join(f"{c} m = {ci(program, c, 'm')}" for c in cohorts)
        c_text = "; ".join(f"{c} c = {ci(program, c, 'c')}" for c in cohorts)
        text = template
        text = text.replace("<mission>", mission).replace("<other mission>", other).replace("<other label>", str(ml.get(other)))
        text = text.replace("<mission A label>", f"{DECISION[0]} {ml.get(DECISION[0])}").replace("<mission B label>", f"{DECISION[1]} {ml.get(DECISION[1])}")
        text = text.replace("<votes>", str(labels.loc[program, "mission_labels"])).replace("<S1>", s1_text(program))
        if "<power>" in text:
            text = text.replace("<power>", f"{decisive_probability(prereg, program):.3f}")
        text = text.replace("(m, CI)", f"({m_text})").replace("(c, CI)", f"({c_text})").replace("c (CI)", c_text)
        overlap = ", which overlaps the structural program (K0)," if program == H.PODOCYTE_HS else ""
        estimates = "; ".join(f"{c} m = {ci(program, c, 'm')}, c = {ci(program, c, 'c')}" for c in DECISION)
        body = text.rstrip().rstrip(".")
        sentence = (f"For {program}{overlap} {label}: {body} [m and c with 95% CIs: {estimates}; {n_text()}; "
                    f"{s1_text(program)}].")
        leftover = SLOT_PATTERN.findall(sentence)
        if leftover:
            raise H.ContractError(f"{program}: unfilled reporting slots {leftover}")
        banned = [phrase for phrase in never if phrase in sentence.lower()]
        if banned:
            raise H.ContractError(f"{program}: sentence contains forbidden phrases {banned}")
        rows.append({"program": program, "label": label, "sentence": sentence, "n_note": n_text(),
                     "S1_same_sentence": s1_text(program)})
    return pd.DataFrame(rows)


def run_full(args: argparse.Namespace, *, provider=None, log: Callable[[str], None] = print) -> dict[str, object]:
    """Post-lock full run. Refuses unless the lock guard passes; there is no bypass."""
    prereg_path = Path(args.prereg)
    if provider is None:
        repo = REPO
        # Only the canonical preregistration can unlock real data: a committed copy elsewhere
        # would carry its own first-add commit and pass the blob check.
        if prereg_path.resolve() != DEFAULT_PREREG.resolve():
            raise PreregistrationError(f"refusing to run R1 on real data: the full run requires the canonical preregistration "
                                       f"{DEFAULT_PREREG} (got {prereg_path})")
    else:
        if isinstance(provider, RealData) or getattr(provider, "synthetic", False) is not True:
            raise PreregistrationError("refusing to run R1: a custom provider must declare synthetic = True; "
                                       "pass provider=None for real data (the guard then checks this repository)")
        repo = Path(provider.repo)
        if repo.resolve() == REPO.resolve() or prereg_path.resolve() == DEFAULT_PREREG.resolve():
            raise PreregistrationError("refusing to run R1: a synthetic provider may not use this repository or the "
                                       "canonical preregistration")
    prereg = load_prereg(prereg_path)
    guard = prereg_guard(prereg_path, repo=repo, parent_config=str(prereg["parent_config"]), refuse=True)
    if provider is None and prereg.get("analysis_id") != CANONICAL_ANALYSIS_ID:
        raise PreregistrationError(f"refusing to run R1: analysis_id {prereg.get('analysis_id')!r} is not {CANONICAL_ANALYSIS_ID!r}")
    rules = H.parse_classification(prereg)
    for program in prereg["targets"]["headline_family"]:
        try:
            decisive_probability(prereg, str(program))  # the <power> slot must be fillable before any VIV is read
        except H.ContractError as error:
            raise PreregistrationError(f"refusing to run R1: {error}") from error
    if provider is None:
        provider = RealData(prereg, Path(args.config))
        bad = [r for r in provider.hashes if not r["match"]]  # reference files included (reproduction_gate)
        if bad:
            raise PreregistrationError("refusing to run R1: preregistered sha256 differs for "
                                       + ", ".join(f"{r['item']} ({r['path']})" for r in bad))
    settings = _settings_from_args(prereg, provider.config, args)
    allocation = check_allocation_table(settings)
    raw_values = prereg["classification"]["informative_missions"]["values"]
    key_problems = informative_values_problems(informative_values_check(raw_values, settings), allow_unfilled=False)
    if key_problems:
        raise PreregistrationError("refusing to run R1: classification.informative_missions.values is incomplete: "
                                   + "; ".join(key_problems))
    informative = H.parse_informative_values(raw_values)
    outdir = Path(args.results) / OUTPUT_SUBDIR
    outdir.mkdir(parents=True, exist_ok=True)

    log("loading frozen FLT/GC data and freezing gene lists (before any VIV/BSL column is read)")
    frozen = provider.frozen(sensitivity=True, rerun=True)
    lists = provider.gene_lists(frozen, settings)
    gates = pd.concat([
        gate_table(frozen, lists, settings, list(DECISION), method="mean"),
        gate_table(frozen, lists, settings, list(DECISION), method="median"),
        gate_table(frozen, lists, settings, [c for c in (H.OSD253_C3H, H.OSD771_LAR) + S1_COHORTS if c in frozen.cohorts]),
    ], ignore_index=True)
    _write(lists.coverage, outdir / "habitat_gene_lists.tsv")
    _write(gates, outdir / "habitat_informative_gate.tsv")
    # The preregistered gate values must equal the production gate recomputed from FLT/GC
    # before any VIV/BSL column is read (analyze_full repeats the check as a second line).
    values_check = informative_values_check(raw_values, settings, gates)
    _write(values_check, outdir / "habitat_informative_values_check.tsv")
    value_problems = informative_values_problems(values_check, allow_unfilled=False)
    if value_problems:
        raise PreregistrationError("refusing to read VIV/BSL: preregistered informative_missions.values differ from the "
                                   "recomputed FLT/GC gate: " + "; ".join(value_problems))
    gate_check = provider.reproduction(frozen, lists, settings)
    if gate_check is not None:
        _write(gate_check["summary"], outdir / "habitat_reproduction_summary.tsv")
        _write(gate_check["orientation"], outdir / "habitat_orientation.tsv")
        if not gate_check["summary"]["pass"].all():
            failed = ", ".join(gate_check["summary"].loc[~gate_check["summary"]["pass"], "check"])
            raise ReproductionError(f"refusing to read VIV/BSL: FLT/GC reproduction checks failed ({failed})")

    log("loading the VIV/BSL arms (post-lock)")
    cohorts = [c for c in H.ARM_COHORTS if c in frozen.cohorts]
    frames, frame_audit = provider.arm_frames(frozen, cohorts)
    result = analyze_full(frames, lists, settings, rules, informative, gates, log=log)
    result["frame_audit"] = frame_audit
    result["cohort_manifest"] = pd.concat([H.arm_counts(f) for f in frames.values()], ignore_index=True)
    manifest = {
        "analysis_id": prereg.get("analysis_id"),
        "analysis": "R1 comparator robustness of the cross-mission kidney shift",
        "mode": "full",
        "guard": guard,
        "lock_commit": guard.get("lock_commit"),
        "prereg_sha256": guard.get("prereg_sha256"),
        "prereg_status": prereg.get("status"),
        "prereg_lock_date": prereg.get("lock_date"),
        "config": str(args.config),
        "gene_map": {"path": prereg["gene_map"]["primary"], "sha256": prereg["gene_map"]["primary_sha256"], "applied": "in memory"},
        "preregistered_sha256": getattr(provider, "hashes", None),
        "rules": rules.as_dict(),
        "settings": _settings_dict(settings),
        "allocation_counts_check": allocation,
        "informative_values_check": values_check.to_dict("records"),
        "permutation_contract": result["permutation"][["analysis", "cohort", "pair", "n_allocations", "path", "identity_max_abs_diff",
                                                         "brute_force_max_abs_diff", "n_brute_force_checked"]].drop_duplicates().to_dict("records"),
        "paper_verdict": result["paper_verdict"].to_dict("records"),
        "deviations": list(settings.deviations) + ["no second gene-map sensitivity (declared in gene_map.note)"],
        "interpretations": list(INTERPRETATIONS),
        "guarded_code_paths": list(GUARDED_CODE_PATHS),
        "reporting_language_never": (prereg.get("reporting_language") or {}).get("never"),
        "input_sha256": provider.input_hashes(),
        "software": _software(),
        "interpretation_boundary": prereg.get("question"),
    }
    # Tables are written before the report sentences: the run is single-shot, so a reporting-contract
    # failure after unblinding must not discard the computed results.
    write_full_outputs(outdir, result, manifest)
    try:
        result["sentences"] = report_sentences(prereg, result, settings)
    except H.ContractError as error:
        manifest["sentences_error"] = str(error)
        (outdir / "habitat_manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")
        raise
    _write(result["sentences"], outdir / "habitat_sentences.tsv")
    show = result["program_labels"]
    log(show[show["analysis"] == "primary"][["program", "label", "n_votes", "mission_labels"]].to_string(index=False))
    log(result["paper_verdict"].to_string(index=False))
    log(f"\nWrote {outdir}")
    return result


INTERPRETATIONS = (
    "z-reference SD floor: SD <= statistics.EPS (100 * machine epsilon, as v15's genewise_z_scores and the preregistered "
    "scoring text) gets weight 0. The minimum FLT/GC reference SD over every cohort's program genes is 0.0376 (OSD-163) "
    "and >= 0.078 in the decision missions, so no gene is affected.",
    "Informative-gate df = n - (number of FLT/GC cells); equals the preregistered n_FLT + n_GC - 4 for the two-block "
    "decision missions; single-block cohorts (OSD-462, S1, descriptive only) get n - 2.",
    "S6 (median score) uses the preregistered primary informative gate (same program x mission cells, as S2-S4); the "
    "median-score FLT/GC gate is reported in habitat_informative_gate.tsv only.",
    "S5 (C3H), S7 (LAR) and S8 (HS minus barrier core) gates are computed from FLT/GC data with the production gate "
    "before any VIV column is read (habitat_informative_gate.tsv); the preregistration records them in "
    "sensitivities.gates_at_lock (checked only for the headline x decision cells in informative_missions.values).",
    "Robustness wording: a sensitivity whose program label is NOT_EVALUABLE only because no cell votes (FLT-GC gate or "
    "technical flag) is reported as 'not evaluable under <id> (...)'; a changed voting set is stated beside the label.",
    "OSD-253 basal context: VIV (or GC) - BSL is the equal-weight mean of the day25 and day75 cell means minus the BSL "
    "mean (cell-means HC3, df n - 3); its Hedges g pools the arm's animals over durations (animal-weighted), so the two "
    "weightings differ for GC (5/4).",
    "Guarded code paths include scripts/clinical_axes/run_compartment_context.py (imported for apply_gene_map_override "
    "and prepare_family); the guard also refuses assume-unchanged/skip-worktree index flags and any working-tree blob "
    "that differs from HEAD.",
    "S1 technical flag: the preregistered known_before_lock value (NOT_EVALUABLE_TECHNICAL) is used and the recomputed "
    "audit must agree.",
    "Mission sublabels attach to the governing label ('sublabels') and, separately, to the descriptive label "
    "('descriptive_sublabels').",
    "<power> slot: power_simulated.results.p_decisive[.<program>] from the preregistration.",
)


# --------------------------------------------------------------------------- IO


def _write(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, sep="\t", index=False)


def write_full_outputs(outdir: Path, result: Mapping[str, object], manifest: Mapping[str, object]) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    for key in ("contrasts", "mission_labels", "program_labels", "paper_verdict", "rho", "hedges_g", "pooled", "permutation",
                "technical_qc", "basal", "light", "scores", "frame_audit", "cohort_manifest"):
        _write(result[key], outdir / f"habitat_{key}.tsv")
    (outdir / "habitat_manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")


def _software() -> dict[str, str]:
    return {"python": sys.version, "platform": platform.platform(), "numpy": np.__version__, "pandas": pd.__version__,
            "scipy": scipy.__version__, "pyyaml": yaml.__version__}


def _settings_dict(settings: Settings) -> dict[str, object]:
    return {
        "seed_base": settings.seed,
        "seeds": {name: settings.seed_for(name) for name in settings.offsets},
        "cpm_threshold": settings.cpm_threshold,
        "primary": list(settings.primary),
        "key_secondary": list(settings.key_secondary),
        "descriptive": list(settings.descriptive),
        "headline_family": list(settings.headline),
        "orientation": dict(settings.orientation),
        "decision_set": {k: dict(v) for k, v in settings.decision.items()},
        "allocation_counts": {k: dict(v) for k, v in settings.allocation_counts.items()},
        "power_replicates": settings.power_reps,
        "s2_animal": settings.s2_animal,
        "brute_force_checks": settings.brute_force_checks,
        "deviations": list(settings.deviations),
    }


# --------------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--prereg", type=Path, default=DEFAULT_PREREG)
    parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS, help=f"run directory; outputs go to <results>/{OUTPUT_SUBDIR}/")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--validate-prereg-only", action="store_true", help="parse/check the preregistration; reads no expression data")
    mode.add_argument("--reproduction-only", action="store_true", help="FLT/GC-only reproduction gate (pre-lock)")
    mode.add_argument("--power-only", action="store_true", help="FLT/GC-only power simulation (pre-lock)")
    parser.add_argument("--power-reps", type=int, default=None, help="power replicates (default: preregistered)")
    parser.add_argument("--chunk-size", type=int, default=4096)
    parser.add_argument("--brute-force-checks", type=int, default=MIN_BRUTE_FORCE_CHECKS,
                        help=f"random allocations re-computed by brute force per contrast (>= {MIN_BRUTE_FORCE_CHECKS})")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.validate_prereg_only:
            run_validate(args)
        elif args.reproduction_only:
            run_reproduction(args)
        elif args.power_only:
            run_power(args)
        else:
            run_full(args)
    except PreregistrationError as error:
        print(str(error.code if isinstance(error.code, str) else error), file=sys.stderr)
        return 2
    except ReproductionError as error:
        print(str(error), file=sys.stderr)
        return 3
    except H.ContractError as error:
        print(f"contract check failed: {error}", file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
