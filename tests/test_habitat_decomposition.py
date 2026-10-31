"""Tests for R1 habitat decomposition (``src/clinical_axes/habitat.py`` and its driver).

Blinding: no test computes any statistic from real VIV or BSL values. The one real-data test
that loads VIV/BSL columns (``test_real_three_arm_loader_*``) asserts only shapes, labels, sample
names and the bitwise equality of the FLT/GC block with the frozen loaders. Every other
real-data test uses the frozen FLT/GC loaders only. Statistical contracts are checked on
synthetic data.
"""

from __future__ import annotations

import argparse
import copy
import itertools
import math
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from conftest import requires_paths
from scripts.clinical_axes import run_habitat_decomposition as driver
from src.clinical_axes import habitat as H
from src.clinical_axes.analysis import score_mission_axes
from src.clinical_axes.data import MissionData
from src.clinical_axes.persistence import fieller_ratio

REPO = Path(__file__).resolve().parents[1]
PREREG = REPO / "config/clinical_axes_habitat_decomposition.yaml"
RUN = "data/archive/results/run_20260811_clinical_renal_axes_cross_mission"
REAL_INPUTS = (
    "config/clinical_renal_axes_cross_mission.yaml",
    "config/clinical_axes_habitat_decomposition.yaml",
    "data/processed/resources/id_map.tsv",
    "data/processed/v13_compartment_audit/frozen_compartment_tiers.tsv",
    "data/external/osdr/OSD-253",
    "data/external/osdr/OSD-462",
    "data/raw/metadata/s_OSD-771.txt",
    RUN,
    "data/results/podocyte_scaffold_specificity",
)
needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git not installed")
needs_prereg = requires_paths("config/clinical_axes_habitat_decomposition.yaml")


# --------------------------------------------------------------------------- synthetic data


def _animals(cohort: str, design: dict[tuple[str, str], int], names: dict[tuple[str, str, int], str] | None = None):
    rows = []
    for (arm, block), n in design.items():
        for i in range(n):
            animal = (names or {}).get((arm, block, i), f"{cohort}_{arm}_{block}_{i}")
            rows.append({"animal": animal, "condition": arm, "block": block, "source_sample": animal})
    return pd.DataFrame(rows).set_index("animal")


def synthetic_frame(cohort, design, rng, *, genes=80, shift=None, names=None) -> H.ArmFrame:
    meta = _animals(cohort, design, names)
    n = len(meta)
    base = rng.normal(8.0, 1.0, (genes, 1))
    expr = base + rng.normal(0.0, 0.5, (genes, n))
    for arm, delta in (shift or {}).items():
        expr[:, (meta["condition"] == arm).to_numpy()] += delta
    index = pd.Index([f"g{i}" for i in range(genes)], name="gene")
    expression = pd.DataFrame(expr, index=index, columns=meta.index)
    counts = pd.DataFrame(rng.integers(50, 500, (genes, n)).astype(float), index=index, columns=meta.index)
    qc = pd.DataFrame(
        {
            "ratio_genebody_cov_3_to_5": rng.normal(1.2, 0.05, n),
            "rin": rng.normal(9.0, 0.3, n),
            "read_depth": rng.normal(7e7, 5e6, n),
            "uniquely_mapped_percent": rng.normal(85.0, 2.0, n),
        },
        index=meta.index,
    )
    return H.ArmFrame(cohort, expression, counts, meta, qc)


def frozen_part(frame: H.ArmFrame) -> MissionData:
    fg = frame.metadata.index[frame.metadata["condition"].isin([H.FLT, H.GC])]
    data = MissionData(frame.cohort, frame.expression.loc[:, fg], frame.counts.loc[:, fg], frame.metadata.loc[fg],
                       frame.qc.loc[fg], frame.context)
    data.validate()
    return data


def synthetic_programs() -> dict[str, H.ProgramSpec]:
    def spec(name, subdomains, sign=1.0):
        directions = {g: sign for genes in subdomains.values() for g in genes}
        return H.ProgramSpec(name, directions, {k: tuple(v) for k, v in subdomains.items()})

    g = lambda a, b: [f"g{i}" for i in range(a, b)]  # noqa: E731
    return {
        H.BARRIER: spec(H.BARRIER, {"barrier_core": g(0, 6)}, -1.0),
        H.PODOCYTE_HS: spec(H.PODOCYTE_HS, {"atlas_markers": g(0, 40)}),
        H.STRUCTURAL_481: spec(H.STRUCTURAL_481, {"atlas_markers": g(40, 70)}),
        "tubular_epithelial_injury_induction": spec("tubular_epithelial_injury_induction", {"injury_core": g(70, 72)}),
        "fibrosis_maladaptive_remodeling": spec("fibrosis_maladaptive_remodeling", {"a": g(72, 75), "b": g(75, 78)}),
        "distal_transport_identity_loss": spec("distal_transport_identity_loss", {"a": g(78, 80), "b": g(60, 63)}, -1.0),
        H.STRUCTURAL_488: spec(H.STRUCTURAL_488, {"atlas_markers": g(35, 70)}),
        H.HS_MINUS_BARRIER: spec(H.HS_MINUS_BARRIER, {"atlas_markers": g(6, 40)}),
    }


ORIENT = {H.BARRIER: -1.0, H.PODOCYTE_HS: 1.0, H.STRUCTURAL_481: 1.0, "tubular_epithelial_injury_induction": 1.0,
          "fibrosis_maladaptive_remodeling": 1.0, "distal_transport_identity_loss": -1.0, H.STRUCTURAL_488: 1.0,
          H.HS_MINUS_BARRIER: 1.0}
OSD253_DESIGN = {(a, b): n for (a, b, n) in [("FLT", "day25", 5), ("FLT", "day75", 5), ("GC", "day25", 5), ("GC", "day75", 4),
                                             ("VIV", "day25", 5), ("VIV", "day75", 5)]}
OSD771_DESIGN = {(a, b): 5 for a in H.ARMS3 for b in ("YNG", "OLD")}


def _cell_design(meta, blocks):
    layout = H.Layout.from_metadata(meta, H.ARMS3, blocks)
    X = np.column_stack([((meta["block"] == b) & (meta["condition"] == a)).to_numpy(float) for b, a in layout.cells])
    return layout, X


# --------------------------------------------------------------------------- projection = v15


def test_projection_equals_v15_scores_and_ignores_projected_animals():
    rng = np.random.default_rng(11)
    frame = synthetic_frame("SYN", OSD771_DESIGN, rng, shift={"FLT": 0.3, "VIV": -0.4})
    programs = synthetic_programs()
    data = frozen_part(frame)
    family = {name: {"subdomains": {sub: {"genes": {g: spec.directions[g] for g in genes}, "minimum_present": 1}
                                    for sub, genes in spec.subdomains.items()}} for name, spec in programs.items()}
    v15, _, _ = score_mission_axes(data, family, cpm_threshold=0.1)
    fg_only = H.score_frame(H.frame_from_mission(data), programs)
    three = H.score_frame(frame, programs)
    assert np.max(np.abs(fg_only.to_numpy() - v15[list(programs)].to_numpy())) <= 1e-12
    assert np.max(np.abs(three.loc[data.metadata.index].to_numpy() - v15[list(programs)].to_numpy())) <= 1e-12
    # Changing VIV expression moves only VIV scores (z reference is FLT+GC).
    shifted = copy.deepcopy(frame)
    viv = frame.metadata.index[frame.metadata["condition"] == "VIV"]
    shifted.expression.loc[:, viv] += 5.0
    again = H.score_frame(shifted, programs)
    assert np.array_equal(again.loc[data.metadata.index].to_numpy(), three.loc[data.metadata.index].to_numpy())
    assert not np.allclose(again.loc[viv].to_numpy(), three.loc[viv].to_numpy())


def test_projected_z_matches_genewise_rule_including_constant_genes():
    from src.clinical_axes.statistics import genewise_z_scores

    rng = np.random.default_rng(2)
    values = rng.normal(0, 1, (5, 12))
    values[2, :8] = 3.0  # constant across the reference columns
    ref = list(range(8))
    z = H.projected_z(values, ref)
    expected = genewise_z_scores(pd.DataFrame(values[:, :8])).to_numpy()
    assert np.allclose(z[:, :8], expected, atol=1e-14, rtol=0)
    assert np.all(z[2] == 0.0)


def test_viv_values_never_change_gene_lists():
    rng = np.random.default_rng(5)
    frame = synthetic_frame("SYN", OSD771_DESIGN, rng)
    family = {H.PODOCYTE_HS: {"subdomains": {"atlas_markers": {"genes": {f"g{i}": 1 for i in range(40)}, "minimum_present": 8}}}}
    data = frozen_part(frame)
    before, _ = H.frozen_gene_lists({"SYN": data}, {}, family, [f"g{i}" for i in range(40, 70)], 0.1)
    # Zero out every VIV count and push VIV expression around: lists come from FLT/GC MissionData only.
    viv = frame.metadata.index[frame.metadata["condition"] == "VIV"]
    frame.counts.loc[:, viv] = 0.0
    frame.expression.loc[:, viv] = -50.0
    after, _ = H.frozen_gene_lists({"SYN": frozen_part(frame)}, {}, family, [f"g{i}" for i in range(40, 70)], 0.1)
    assert {k: v.signature() for k, v in before["SYN"].items()} == {k: v.signature() for k, v in after["SYN"].items()}
    three = MissionData("SYN", frame.expression, frame.counts, frame.metadata, frame.qc)
    with pytest.raises(ValueError, match="expected FLT/GC"):
        H.frozen_gene_lists({"SYN": three}, {}, family, None, 0.1)


# --------------------------------------------------------------------------- estimator


def test_hc3_contrast_covariance_equals_statsmodels_and_additivity():
    sm = pytest.importorskip("statsmodels.api")
    rng = np.random.default_rng(7)
    frame = synthetic_frame("SYN", OSD253_DESIGN, rng, shift={"FLT": 0.5})
    programs = synthetic_programs()
    scores = H.score_frame(frame, programs)
    est = H.three_arm_contrasts(scores, frame.metadata, ORIENT, blocks=["day25", "day75"])
    layout, X = _cell_design(frame.metadata, ["day25", "day75"])
    L = H.oriented_contrast_matrix(layout)
    for j, program in enumerate(scores.columns):
        fit = sm.OLS(scores[program].to_numpy(), X).fit(cov_type="HC3")
        s = ORIENT[program]
        assert np.max(np.abs(s * (L @ fit.params) - est.estimate[:, j])) <= 1e-12
        assert np.max(np.abs(L @ fit.cov_params() @ L.T - est.covariance[j])) <= 1e-12
        a, b, c, m = est.estimate[:, j]
        assert abs(b - (a + c)) <= 1e-12  # theta_FV = theta_FG + theta_GV
        assert abs(m - (b - a / 2)) <= 1e-12
    assert est.df == len(frame.metadata) - 6


def test_cell_hc3_variance_is_s2_over_n_minus_1_and_gate_df():
    rng = np.random.default_rng(1)
    frame = synthetic_frame("SYN", OSD253_DESIGN, rng)
    scores = H.score_frame(frame, synthetic_programs())
    layout = H.Layout.from_metadata(frame.metadata, H.ARMS3, ["day25", "day75"])
    means, var, sizes, positions = H.cell_statistics(scores.to_numpy(), frame.metadata, layout)
    for k, pos in enumerate(positions):
        cell = scores.to_numpy()[pos]
        assert np.allclose(var[k], cell.var(axis=0, ddof=1) / (len(pos) - 1), rtol=0, atol=1e-15)
    gate = H.informative_gate(scores, frame.metadata, ORIENT, blocks=["day25", "day75"])
    assert set(gate["df"]) == {5 + 5 + 5 + 4 - 4}
    est = H.three_arm_contrasts(scores, frame.metadata, ORIENT, blocks=["day25", "day75"])
    a_row = est.table().query("contrast == 'a'").set_index("program")
    assert np.allclose(gate.set_index("program")["a"], a_row["estimate"], atol=1e-15)


def test_covariate_model_equals_statsmodels_hc3():
    sm = pytest.importorskip("statsmodels.api")
    rng = np.random.default_rng(9)
    frame = synthetic_frame("SYN", OSD253_DESIGN, rng)
    scores = H.score_frame(frame, synthetic_programs())
    est = H.covariate_contrasts(scores, frame.metadata, frame.qc[["uniquely_mapped_percent"]], ORIENT, blocks=["day25", "day75"])
    layout, X = _cell_design(frame.metadata, ["day25", "day75"])
    X = np.column_stack([X, frame.qc["uniquely_mapped_percent"].to_numpy()])
    L = np.column_stack([H.oriented_contrast_matrix(layout), np.zeros(4)])
    for j, program in enumerate(scores.columns):
        fit = sm.OLS(scores[program].to_numpy(), X).fit(cov_type="HC3")
        assert np.max(np.abs(ORIENT[program] * (L @ fit.params) - est.estimate[:, j])) <= 1e-12
        assert np.max(np.abs(L @ fit.cov_params() @ L.T - est.covariance[j])) <= 1e-12
    assert est.df == len(frame.metadata) - 7


def test_fieller_with_covariance_matches_brute_force_inversion():
    from scipy import stats

    a, va, b, vb, cov, df = 0.62, 0.035, 0.41, 0.05, 0.021, 23.0
    for level in (0.90, 0.95):
        low, high, bounded = fieller_ratio(a, va, b, vb, df, level, cov=cov)
        assert bounded
        q = stats.t.ppf(1 - (1 - level) / 2, df)
        grid = np.linspace(-3, 4, 70001)
        t = (b - grid * a) / np.sqrt(vb + grid**2 * va - 2 * grid * cov)
        accepted = grid[np.abs(t) <= q]
        assert abs(accepted.min() - low) < 2e-4 and abs(accepted.max() - high) < 2e-4
        for rho in (low, high):
            assert abs(abs((b - rho * a) / np.sqrt(vb + rho**2 * va - 2 * rho * cov)) - q) < 1e-9
    assert fieller_ratio(0.05, 0.04, 0.3, 0.05, df, 0.95, cov=0.01)[2] is False


# --------------------------------------------------------------------------- exact relabeling


SMALL_DESIGN = {(a, b): 3 for a in H.ARMS3 for b in ("YNG", "OLD")}


@pytest.mark.parametrize("pair", ["FLT_VIV", "GC_VIV", "FLT_GC"])
@pytest.mark.parametrize("reference", [H.REFERENCE_ARMS, H.ARMS3])
def test_vectorized_enumeration_equals_brute_force_everywhere(pair, reference):
    rng = np.random.default_rng(3)
    frame = synthetic_frame("SYN", SMALL_DESIGN, rng, shift={"FLT": 0.4})
    programs = synthetic_programs()
    problem = H.build_relabeling_problem(frame, programs, pair, blocks=["YNG", "OLD"], reference_arms=reference)
    allocations = problem.allocations()
    assert len(allocations.masks) == 400
    fast = H.relabel_t_fast(problem, allocations.masks)
    brute = np.vstack([H.relabel_t_bruteforce(problem, m) for m in allocations.masks])
    assert np.max(np.abs(fast - brute)) <= 1e-10
    scores = H.score_frame(frame, programs, reference_arms=reference)
    t_obs = H.observed_pair_t(scores, frame.metadata, pair, ["YNG", "OLD"])
    assert np.max(np.abs(fast[allocations.observed_index] - t_obs)) <= 1e-10
    result = H.exact_relabeling_test(problem, t_obs, expected_allocations=400, family=list(ORIENT)[:3])
    tol = H.TIE_RTOL * np.maximum(1.0, np.abs(t_obs))
    assert np.allclose(result.p_exact, np.mean(np.abs(brute) >= np.abs(t_obs) - tol, axis=0))
    fam = np.abs(brute[:, :3]).max(axis=1)
    assert np.allclose(result.p_family[:3], [np.mean(fam >= abs(t_obs[j]) - tol[j]) for j in range(3)])
    assert np.isnan(result.p_family[3:]).all()
    assert result.n_brute_force_checked == 50 and result.brute_force_max_abs_diff <= 1e-10


def test_median_scoring_uses_brute_force_and_identity_matches():
    rng = np.random.default_rng(4)
    frame = synthetic_frame("SYN", SMALL_DESIGN, rng)
    programs = synthetic_programs()
    problem = H.build_relabeling_problem(frame, programs, "GC_VIV", blocks=["YNG", "OLD"], method="median")
    scores = H.score_frame(frame, programs, method="median")
    t_obs = H.observed_pair_t(scores, frame.metadata, "GC_VIV", ["YNG", "OLD"])
    result = H.exact_relabeling_test(problem, t_obs, expected_allocations=400, family=[H.BARRIER])
    assert result.path == "brute_force" and result.identity_max_abs_diff <= 1e-10
    with pytest.raises(ValueError, match="mean scoring only"):
        H.relabel_t_fast(problem, problem.allocations().masks[:2])


def test_wrong_allocation_count_is_refused():
    rng = np.random.default_rng(4)
    frame = synthetic_frame("SYN", SMALL_DESIGN, rng)
    programs = synthetic_programs()
    problem = H.build_relabeling_problem(frame, programs, "FLT_VIV", blocks=["YNG", "OLD"])
    scores = H.score_frame(frame, programs)
    with pytest.raises(H.ContractError, match="preregistered 401"):
        H.exact_relabeling_test(problem, H.observed_pair_t(scores, frame.metadata, "FLT_VIV", ["YNG", "OLD"]),
                                expected_allocations=401, family=[H.BARRIER])
    with pytest.raises(H.ContractError, match="identity"):
        H.exact_relabeling_test(problem, np.zeros(len(programs)), expected_allocations=400, family=[H.BARRIER])


def test_allocation_counts_table():
    rng = np.random.default_rng(0)
    for design, pair, expected in [
        (OSD771_DESIGN, "FLT_VIV", 63504), (OSD771_DESIGN, "GC_VIV", 63504), (OSD771_DESIGN, "FLT_GC", 63504),
        (OSD253_DESIGN, "FLT_VIV", 63504), (OSD253_DESIGN, "GC_VIV", 31752), (OSD253_DESIGN, "FLT_GC", 31752),
    ]:
        frame = synthetic_frame("SYN", design, rng, genes=10)
        programs = {"p": H.ProgramSpec("p", {"g0": 1.0, "g1": 1.0}, {"s": ("g0", "g1")})}
        blocks = list(dict.fromkeys(b for _, b in design))
        problem = H.build_relabeling_problem(frame, programs, pair, blocks=blocks)
        assert len(problem.allocations().masks) == expected
    # S2 (V3 dropped) and the preregistered sensitivity counts.
    assert H.allocation_count([5, 5], [5, 4]) == 31752 and H.allocation_count([5, 4], [5, 4]) == 17640
    assert H.allocation_count([10], [11]) == 352716 and H.allocation_count([10], [12]) == 646646
    assert H.allocation_count([5, 5], [5, 5]) == 63504


@needs_prereg
def test_preregistered_allocation_table_matches_decision_n():
    prereg = driver.load_prereg(PREREG)
    settings = driver.prereg_settings(prereg, {"seed": 20260811, "eligibility": {"cpm_threshold": 0.1}})
    rows = driver.check_allocation_table(settings)
    assert all(r["match"] for r in rows) and len(rows) == 8
    counts = settings.allocation_counts
    assert counts["S1_osd462"] == {"totRNA": math.comb(21, 10), "mRNA": math.comb(22, 10), "UPX": math.comb(22, 10)}
    assert counts["S5_osd253_c3h"] == counts["S7_osd771_lar"] == {"FLT_VIV": 63504, "GC_VIV": 63504}
    assert settings.power_reps == 5000 and settings.seed_for("power_simulation") == 20260811 + 303
    assert settings.s2_animal == "Mmus_C57-6J_KDN_VIV_75days_Rep1_V3"


def test_gc_viv_exact_test_is_calibrated_under_large_flt_shift():
    """H0: GC and VIV exchangeable within block while FLT is shifted by 2 SD (z reference includes FLT)."""
    rng = np.random.default_rng(20260811)
    programs = {"p": H.ProgramSpec("p", {f"g{i}": 1.0 for i in range(20)}, {"s": tuple(f"g{i}" for i in range(20))})}
    rejections = 0
    n_sets = 300
    for _ in range(n_sets):
        frame = synthetic_frame("SYN", SMALL_DESIGN, rng, genes=20, shift={"FLT": 2.0})
        problem = H.build_relabeling_problem(frame, programs, "GC_VIV", blocks=["YNG", "OLD"])
        masks = problem.allocations()
        T = H.relabel_t_fast(problem, masks.masks)[:, 0]
        t_obs = T[masks.observed_index]
        p = np.mean(np.abs(T) >= abs(t_obs) - H.TIE_RTOL * max(1.0, abs(t_obs)))
        rejections += p < 0.05
    rate = rejections / n_sets
    assert 0.02 <= rate <= 0.08, rate


# --------------------------------------------------------------------------- classification


PREREG_CLASSIFICATION = """
classification:
  alpha: 0.05
  ci_level: 0.95
  mission_labels:
    FLT_RETAINS_VS_VIV: "m CI lower > 0 AND b CI lower > 0 AND exact p(FLT-VIV) < alpha"
    GC_DEVIATES_FROM_VIV: "m CI upper < 0 AND c CI upper < 0 AND exact p(GC-VIV) < alpha"
    BOTH_DIFFER: "b CI lower > 0 AND p(FLT-VIV) < alpha AND c CI upper < 0 AND p(GC-VIV) < alpha AND m CI includes 0"
    FLT_VIV_PRESENT: "b CI lower > 0 AND p(FLT-VIV) < alpha; m CI includes 0 (split not resolved)"
    GC_VIV_PRESENT: "c CI upper < 0 AND p(GC-VIV) < alpha; m CI includes 0 (split not resolved)"
    UNRESOLVED: "otherwise"
  mission_precedence: [NOT_EVALUABLE_TECHNICAL, NOT_INFORMATIVE, FLT_RETAINS_VS_VIV, GC_DEVIATES_FROM_VIV,
                       BOTH_DIFFER, FLT_VIV_PRESENT, GC_VIV_PRESENT, UNRESOLVED]
  mission_sublabels:
    WITH_GC_DEVIATION: "on FLT_RETAINS_VS_VIV when c CI upper < 0"
    WITH_FLT_VIV_DIFFERENCE: "on GC_DEVIATES_FROM_VIV when b CI lower > 0"
    GC_BEYOND_VIV_IN_FLIGHT_DIRECTION: "any label when c CI lower > 0 (the GC arm masks rather than creates the shift)"
  program_labels:
    NOT_EVALUABLE: "no vote"
    CONFLICTING: "at least one FLT_RETAINS_VS_VIV and at least one GC_DEVIATES_FROM_VIV"
    COMPARATOR_ROBUST: "every vote FLT_RETAINS_VS_VIV, with at least 2 votes"
    GC_DEPENDENT: "every vote GC_DEVIATES_FROM_VIV, with at least 2 votes"
    COMPARATOR_ROBUST_ONE_MISSION: "at least one FLT_RETAINS_VS_VIV and no GC_DEVIATES_FROM_VIV (and not COMPARATOR_ROBUST)"
    GC_DEPENDENT_ONE_MISSION: "at least one GC_DEVIATES_FROM_VIV and no FLT_RETAINS_VS_VIV (and not GC_DEPENDENT)"
    UNRESOLVED: "otherwise; carries the vote labels (e.g. FLT_VIV_PRESENT) as sublabels"
  program_precedence: [NOT_EVALUABLE, CONFLICTING, COMPARATOR_ROBUST, GC_DEPENDENT,
                       COMPARATOR_ROBUST_ONE_MISSION, GC_DEPENDENT_ONE_MISSION, UNRESOLVED]
  paper_verdict:
    rule: >-
      COMPARATOR_ROBUST only if both primary programs are COMPARATOR_ROBUST. COMPARATOR_ROBUST_ONE_MISSION if
      both primaries are COMPARATOR_ROBUST or COMPARATOR_ROBUST_ONE_MISSION and at least one is ONE_MISSION.
      GC_DEPENDENT_CAVEAT if either primary is GC_DEPENDENT or GC_DEPENDENT_ONE_MISSION. Otherwise UNRESOLVED.
    precedence: [GC_DEPENDENT_CAVEAT, COMPARATOR_ROBUST, COMPARATOR_ROBUST_ONE_MISSION, UNRESOLVED]
"""


@pytest.fixture(scope="module", params=["embedded", "real_preregistration"])
def rules(request) -> H.ClassificationRules:
    """Embedded copy of the classification block, and the rules the full run will actually use."""
    if request.param == "embedded":
        return H.parse_classification(yaml.safe_load(PREREG_CLASSIFICATION))
    if not PREREG.exists():
        pytest.skip("real preregistration not present")
    return H.parse_classification(driver.load_prereg(PREREG))


def _values(b=(0.0, 1.0), c=(0.0, 1.0), m=(0.0, 1.0), a=(1.0, 0.2), p_fv=1.0, p_gv=1.0, technical=0, informative=1, df=1e9):
    out = {"technical": technical, "informative": informative, "p_FLT_VIV": p_fv, "p_GC_VIV": p_gv, "p_FLT_GC": 0.01}
    for name, (est, se) in zip("abcm", (a, b, c, m)):
        out[f"est_{name}"], out[f"se_{name}"], out[f"df_{name}"] = est, se, df
    return out


POS, NEG, ZERO = (3.0, 1.0), (-3.0, 1.0), (0.0, 1.0)  # CI lower > 0 / upper < 0 / includes 0 (df -> normal)

MISSION_CASES = [
    (dict(b=POS, m=POS, p_fv=0.01), "FLT_RETAINS_VS_VIV", ""),
    (dict(b=POS, m=POS, p_fv=0.20), "UNRESOLVED", ""),
    (dict(b=POS, m=POS, c=NEG, p_fv=0.01, p_gv=0.01), "FLT_RETAINS_VS_VIV", "WITH_GC_DEVIATION"),
    (dict(c=NEG, m=NEG, p_gv=0.01), "GC_DEVIATES_FROM_VIV", ""),
    (dict(c=NEG, m=NEG, b=POS, p_gv=0.01, p_fv=0.01), "GC_DEVIATES_FROM_VIV", "WITH_FLT_VIV_DIFFERENCE"),
    (dict(b=POS, c=NEG, m=ZERO, p_fv=0.01, p_gv=0.01), "BOTH_DIFFER", ""),
    (dict(b=POS, m=ZERO, p_fv=0.01), "FLT_VIV_PRESENT", ""),
    (dict(c=NEG, m=ZERO, p_gv=0.01), "GC_VIV_PRESENT", ""),
    (dict(b=POS, c=POS, m=POS, p_fv=0.01), "FLT_RETAINS_VS_VIV", "GC_BEYOND_VIV_IN_FLIGHT_DIRECTION"),
    (dict(), "UNRESOLVED", ""),
    (dict(b=POS, m=POS, p_fv=0.01, technical=1), "NOT_EVALUABLE_TECHNICAL", ""),
    (dict(b=POS, m=POS, p_fv=0.01, informative=0), "NOT_INFORMATIVE", ""),
    (dict(b=POS, m=POS, p_fv=0.01, informative=0, technical=1), "NOT_EVALUABLE_TECHNICAL", ""),
]


@pytest.mark.parametrize("kwargs,label,sublabel", MISSION_CASES)
def test_mission_labels_are_table_driven(rules, kwargs, label, sublabel):
    out = H.classify_missions(_values(**kwargs), rules)
    assert out["label"][0] == label
    assert out["sublabels"][0] == sublabel
    if label in ("NOT_INFORMATIVE", "NOT_EVALUABLE_TECHNICAL"):
        assert out["descriptive_label"][0] == "FLT_RETAINS_VS_VIV"


def test_named_sublabels_follow_the_governing_label(rules):
    # Not informative, but the estimates would read FLT_RETAINS_VS_VIV with a GC deviation.
    out = H.classify_missions(_values(b=POS, m=POS, c=NEG, p_fv=0.01, p_gv=0.01, informative=0), rules)
    assert out["label"][0] == "NOT_INFORMATIVE" and out["descriptive_label"][0] == "FLT_RETAINS_VS_VIV"
    assert out["sublabels"][0] == "" and out["descriptive_sublabels"][0] == "WITH_GC_DEVIATION"
    # "any label" sublabels attach to gated cells too (literal prereg rule).
    out = H.classify_missions(_values(b=POS, m=POS, c=POS, p_fv=0.01, technical=1), rules)
    assert out["label"][0] == "NOT_EVALUABLE_TECHNICAL" and out["sublabels"][0] == "GC_BEYOND_VIV_IN_FLIGHT_DIRECTION"


def test_hc3_only_labels_ignore_the_permutation_leg(rules):
    v = _values(b=POS, m=POS, p_fv=0.9)
    assert H.classify_missions(v, rules)["label"][0] == "UNRESOLVED"
    assert H.classify_missions(v, rules, permutation_leg=False)["label"][0] == "FLT_RETAINS_VS_VIV"


def _reference_program(labels):
    votes = [x for x in labels if x not in ("NOT_EVALUABLE_TECHNICAL", "NOT_INFORMATIVE")]
    retain, deviate = votes.count("FLT_RETAINS_VS_VIV"), votes.count("GC_DEVIATES_FROM_VIV")
    if not votes:
        return "NOT_EVALUABLE"
    if retain and deviate:
        return "CONFLICTING"
    if retain == len(votes) and len(votes) >= 2:
        return "COMPARATOR_ROBUST"
    if deviate == len(votes) and len(votes) >= 2:
        return "GC_DEPENDENT"
    if retain:
        return "COMPARATOR_ROBUST_ONE_MISSION"
    if deviate:
        return "GC_DEPENDENT_ONE_MISSION"
    return "UNRESOLVED"


def test_program_labels_for_every_two_mission_combination(rules):
    labels = list(rules.mission_precedence)
    combos = list(itertools.product(labels, repeat=2))
    assert len(combos) == 64
    first = np.array([x for x, _ in combos], dtype=object)
    second = np.array([y for _, y in combos], dtype=object)
    out = H.classify_program([first, second], rules)
    for (x, y), got, subs in zip(combos, out["label"], out["sublabels"]):
        assert got == _reference_program([x, y]), (x, y, got)
        if got == "UNRESOLVED":
            assert set(filter(None, subs.split("|"))) <= set(labels[2:])


def _reference_paper(p1, p2):
    if {p1, p2} & {"GC_DEPENDENT", "GC_DEPENDENT_ONE_MISSION"}:
        return "GC_DEPENDENT_CAVEAT"
    if p1 == p2 == "COMPARATOR_ROBUST":
        return "COMPARATOR_ROBUST"
    if {p1, p2} <= set(H.ROBUST_FAMILY) and "COMPARATOR_ROBUST_ONE_MISSION" in (p1, p2):
        return "COMPARATOR_ROBUST_ONE_MISSION"
    return "UNRESOLVED"


def test_paper_verdict_precedence_for_every_program_pair(rules):
    combos = list(itertools.product(rules.program_precedence, repeat=2))
    verdict = H.paper_verdict([np.array([x for x, _ in combos], dtype=object), np.array([y for _, y in combos], dtype=object)], rules)
    for (x, y), got in zip(combos, verdict):
        assert got == _reference_paper(x, y), (x, y)


@pytest.mark.parametrize("edit", [
    ("m CI lower > 0 AND b CI lower > 0", "m CI lower >= 0 AND b CI lower > 0"),
    ("exact p(GC-VIV) < alpha", "exact p(GC-VIV) <= alpha"),
    ("every vote FLT_RETAINS_VS_VIV, with at least 2 votes", "most votes FLT_RETAINS_VS_VIV"),
    ("Otherwise UNRESOLVED.", "Otherwise COMPARATOR_ROBUST."),
    ("[GC_DEPENDENT_CAVEAT, COMPARATOR_ROBUST,", "[COMPARATOR_ROBUST, GC_DEPENDENT_CAVEAT,"),
])
def test_unsupported_rule_text_is_refused(edit):
    text = PREREG_CLASSIFICATION.replace(*edit)
    assert text != PREREG_CLASSIFICATION
    with pytest.raises(H.RuleParseError):
        H.parse_classification(yaml.safe_load(text))


@needs_prereg
def test_real_preregistration_parses_without_data():
    prereg = driver.load_prereg(PREREG)
    rules = H.parse_classification(prereg)
    assert rules.mission_precedence[2:4] == ("FLT_RETAINS_VS_VIV", "GC_DEVIATES_FROM_VIV")
    settings = driver.prereg_settings(prereg, {"seed": 20260811, "eligibility": {"cpm_threshold": 0.1}})
    assert settings.headline == (H.BARRIER, H.PODOCYTE_HS, H.STRUCTURAL_481)
    assert H.parse_informative_values({H.BARRIER: {"OSD-253": "informative", "OSD-771": "not_informative"}}) == {
        H.BARRIER: {"OSD-253": True, "OSD-771": False}}
    # The guard prose mentions the placeholder token; prose keys are exempt, any other value containing it counts.
    assert "guard" not in H.unfilled_fields(prereg)
    assert set(H.unfilled_fields(prereg)) <= {"classification.informative_missions.values", "power_simulated.results",
                                             "power_simulated.expected_modal_label", "reproduction_gate.result"}
    assert H.unfilled_fields({"a": {"b": "see table; S6 TO_BE_FILLED_BEFORE_LOCK"}}) == ["a.b"]
    assert H.empty_lock_fields({"classification": {"informative_missions": {"values": {}}}, "power_simulated": {"results": "",
                                "expected_modal_label": None}, "reproduction_gate": {}}) == [
        "classification.informative_missions.values", "power_simulated.results", "power_simulated.expected_modal_label",
        "reproduction_gate.result"]


# --------------------------------------------------------------------------- guard


def _git(repo: Path, *args: str) -> None:
    subprocess.run(["git", "-c", "user.email=test@example.invalid", "-c", "user.name=test", *args],
                   cwd=repo, check=True, capture_output=True)


def _guard(repo, prereg):
    return driver.prereg_guard(prereg, repo=repo, parent_config="config/parent.yaml")


LOCKED_FIELDS = ("classification: {informative_missions: {values: {a: informative}}}\n"
                 "power_simulated: {results: {p_decisive: 0.4}, expected_modal_label: UNRESOLVED}\n"
                 "reproduction_gate: {result: passed}\n"
                 "guard: no field still reads TO_BE_FILLED_BEFORE_LOCK\n")


@needs_git
def test_guard_refusals_in_a_temporary_repository(tmp_path):
    repo = tmp_path / "repo"
    (repo / "config").mkdir(parents=True)
    (repo / "src/clinical_axes").mkdir(parents=True)
    _git(repo, "init", "-q")
    (repo / "config/parent.yaml").write_text("seed: 1\n")
    (repo / "src/clinical_axes/habitat.py").write_text("# code\n")
    _git(repo, "add", "config/parent.yaml", "src/clinical_axes/habitat.py")
    _git(repo, "commit", "-q", "-m", "code")
    prereg = repo / "config/prereg.yaml"
    prereg.write_text("analysis_id: x\nvalues: TO_BE_FILLED_BEFORE_LOCK\n" + LOCKED_FIELDS)
    with pytest.raises(driver.PreregistrationError, match="not tracked"):
        _guard(repo, prereg)  # untracked
    _git(repo, "add", "config/prereg.yaml")
    with pytest.raises(driver.PreregistrationError, match="uncommitted"):
        _guard(repo, prereg)  # staged
    _git(repo, "commit", "-q", "-m", "lock with placeholder")
    with pytest.raises(driver.PreregistrationError, match="TO_BE_FILLED"):
        _guard(repo, prereg)
    record = driver.prereg_guard(prereg, repo=repo, parent_config="config/parent.yaml", refuse=False)
    assert record["unfilled_fields"] == ["values"] and record["prereg_guard"] == "refused"

    # A clean lock in a fresh repository passes.
    repo2 = tmp_path / "repo2"
    shutil.copytree(repo / "config", repo2 / "config")
    shutil.copytree(repo / "src", repo2 / "src")
    _git(repo2, "init", "-q")
    prereg2 = repo2 / "config/prereg.yaml"
    prereg2.write_text("analysis_id: x\nvalues: {a: informative}\n" + LOCKED_FIELDS)
    _git(repo2, "add", ".")
    _git(repo2, "commit", "-q", "-m", "lock")
    record = _guard(repo2, prereg2)
    assert record["prereg_guard"] == "clean" and record["lock_commit"] == record["git_head"]
    assert record["lock_blob"] == record["head_blob"]

    prereg2.write_text(prereg2.read_text() + "# dirty\n")
    with pytest.raises(driver.PreregistrationError, match="uncommitted"):
        _guard(repo2, prereg2)  # dirty working copy
    _git(repo2, "commit", "-q", "-am", "edit after lock")
    with pytest.raises(driver.PreregistrationError, match="edited after lock"):
        _guard(repo2, prereg2)  # clean and committed, but the blob differs from the lock commit
    _git(repo2, "revert", "--no-edit", "HEAD")
    assert _guard(repo2, prereg2)["prereg_guard"] == "clean"
    (repo2 / "src/clinical_axes/habitat.py").write_text("# changed\n")
    with pytest.raises(driver.PreregistrationError, match="code paths"):
        _guard(repo2, prereg2)
    _git(repo2, "checkout", "--", "src/clinical_axes/habitat.py")
    (repo2 / "src/clinical_axes/new.py").write_text("# untracked\n")
    with pytest.raises(driver.PreregistrationError, match="code paths"):
        _guard(repo2, prereg2)
    (repo2 / "src/clinical_axes/new.py").unlink()
    assert _guard(repo2, prereg2)["prereg_guard"] == "clean"

    # Dirty parent config.
    (repo2 / "config/parent.yaml").write_text("seed: 2\n")
    with pytest.raises(driver.PreregistrationError, match="code paths or parent config not clean"):
        _guard(repo2, prereg2)
    _git(repo2, "checkout", "--", "config/parent.yaml")

    # assume-unchanged / skip-worktree hide edits from git status; the guard still refuses.
    for flag in ("--assume-unchanged", "--skip-worktree"):
        _git(repo2, "update-index", flag, "config/prereg.yaml", "src/clinical_axes/habitat.py")
        original = prereg2.read_text()
        prereg2.write_text(original.replace("a: informative", "a: not_informative"))
        (repo2 / "src/clinical_axes/habitat.py").write_text("# edited behind an index flag\n")
        assert subprocess.run(["git", "status", "--porcelain"], cwd=repo2, capture_output=True, text=True).stdout.strip() == ""
        record = driver.prereg_guard(prereg2, repo=repo2, parent_config="config/parent.yaml", refuse=False)
        assert record["prereg_guard"] == "refused"
        text = "; ".join(record["problems"])
        assert "index flags" in text and "working file differs" in text and "working tree differs from HEAD" in text, text
        _git(repo2, "update-index", flag.replace("--", "--no-"), "config/prereg.yaml", "src/clinical_axes/habitat.py")
        prereg2.write_text(original)
        _git(repo2, "checkout", "--", "src/clinical_axes/habitat.py")
        assert _guard(repo2, prereg2)["prereg_guard"] == "clean"

    # Partly filled or emptied lock fields are refused.
    for edit in (("results: {p_decisive: 0.4}", "results: 'S6 TO_BE_FILLED_BEFORE_LOCK'"), ("result: passed", "result: ''")):
        prereg2.write_text(prereg2.read_text().replace(*edit))
        _git(repo2, "commit", "-q", "-am", "edit")
        record = driver.prereg_guard(prereg2, repo=repo2, parent_config="config/parent.yaml", refuse=False)
        assert record["prereg_guard"] == "refused" and (record["unfilled_fields"] or record["empty_lock_fields"])
        _git(repo2, "revert", "--no-edit", "HEAD")


@needs_git
def test_guard_ignores_git_environment_redirection(tmp_path, monkeypatch):
    """GIT_DIR / GIT_INDEX_FILE in the caller's environment cannot point the guard at another repository."""
    other = tmp_path / "other"
    (other / "config").mkdir(parents=True)
    _git(other, "init", "-q")
    (other / "config/prereg.yaml").write_text("analysis_id: x\n" + LOCKED_FIELDS)
    (other / "config/parent.yaml").write_text("seed: 1\n")
    _git(other, "add", ".")
    _git(other, "commit", "-q", "-m", "lock")
    target = tmp_path / "target"
    (target / "config").mkdir(parents=True)
    _git(target, "init", "-q")
    (target / "config/prereg.yaml").write_text("analysis_id: x\n" + LOCKED_FIELDS)
    (target / "config/parent.yaml").write_text("seed: 1\n")
    monkeypatch.setenv("GIT_DIR", str(other / ".git"))
    monkeypatch.setenv("GIT_WORK_TREE", str(other))
    with pytest.raises(driver.PreregistrationError, match="not tracked"):
        _guard(target, target / "config/prereg.yaml")


@needs_git
def test_full_run_on_real_data_refuses_an_unlocked_preregistration(tmp_path, monkeypatch, capsys):
    record = driver.prereg_guard(PREREG, repo=REPO, parent_config="config/clinical_renal_axes_cross_mission.yaml", refuse=False)
    if record["prereg_guard"] == "clean":
        pytest.skip("the real preregistration is locked; refusal is covered by the temporary-repo test")
    monkeypatch.setattr(driver, "RealData", lambda *a, **k: (_ for _ in ()).throw(AssertionError("data touched")))
    assert driver.main(["--results", str(tmp_path)]) == 2
    assert not (tmp_path / driver.OUTPUT_SUBDIR).exists()
    assert "refusing to run R1" in capsys.readouterr().err
    assert "--allow-uncommitted-prereg" not in driver.build_parser().format_help()


@needs_git
def test_full_run_on_real_data_requires_the_canonical_preregistration(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(driver, "RealData", lambda *a, **k: (_ for _ in ()).throw(AssertionError("data touched")))
    other = REPO / "config/clinical_renal_axes_cross_mission.yaml"  # a committed YAML that is not the preregistration
    assert driver.main(["--prereg", str(other), "--results", str(tmp_path)]) == 2
    assert "canonical preregistration" in capsys.readouterr().err
    assert not (tmp_path / driver.OUTPUT_SUBDIR).exists()


def test_full_run_refuses_a_provider_that_is_not_declared_synthetic(tmp_path):
    class Impostor:
        repo = tmp_path

    args = argparse.Namespace(prereg=tmp_path / "prereg.yaml", config=driver.DEFAULT_CONFIG, results=tmp_path / "out",
                              power_reps=None, chunk_size=4096, brute_force_checks=50)
    with pytest.raises(driver.PreregistrationError, match="synthetic"):
        driver.run_full(args, provider=Impostor(), log=lambda *_: None)
    Impostor.synthetic = True
    Impostor.repo = REPO
    with pytest.raises(driver.PreregistrationError, match="may not use this repository"):
        driver.run_full(args, provider=Impostor(), log=lambda *_: None)


def test_robustness_statements_separate_gating_from_label_changes():
    settings = driver.prereg_settings(
        {"seed_base_from_parent": True, "seed_offsets": {"power_simulation": 303},
         "targets": {"primary": [H.BARRIER, H.PODOCYTE_HS], "key_secondary": [H.STRUCTURAL_481], "descriptive": [],
                     "headline_family": [H.BARRIER, H.PODOCYTE_HS, H.STRUCTURAL_481]},
         "orientation": {H.BARRIER: -1, H.PODOCYTE_HS: 1, H.STRUCTURAL_481: 1},
         "power_simulated": {"method": "5,000 replicates"}, "sensitivities": {"S2_drop_osd253_v3": "drop X"},
         "inference": {"allocation_counts": {}}, "missions": {"decision_set": {}}},
        {"seed": 1, "eligibility": {"cpm_threshold": 0.1}})
    rows = [
        ("primary", H.PODOCYTE_HS, "COMPARATOR_ROBUST_ONE_MISSION", "OSD-771", "OSD-253:NOT_INFORMATIVE"),
        ("S7_osd771_lar", H.PODOCYTE_HS, "NOT_EVALUABLE", "", "OSD-253:NOT_INFORMATIVE|OSD-771-LAR:NOT_INFORMATIVE"),
        ("S5_osd253_c3h", H.PODOCYTE_HS, "COMPARATOR_ROBUST", "OSD-253-C3H|OSD-771", ""),
        ("S2_drop_osd253_v3", H.PODOCYTE_HS, "UNRESOLVED", "OSD-771", "OSD-253:NOT_INFORMATIVE"),
        ("S4_symmetric_reference", H.PODOCYTE_HS, "COMPARATOR_ROBUST_ONE_MISSION", "OSD-771", "OSD-253:NOT_INFORMATIVE"),
    ]
    table = pd.DataFrame(rows, columns=["analysis", "program", "label", "voting_missions", "gated_missions"])
    out = driver.robustness_statements(table, settings).set_index("analysis")["versus_primary"]
    assert out["S7_osd771_lar"].startswith("not evaluable under S7 (") and "OSD-771-LAR not informative (FLT-GC gate)" in out["S7_osd771_lar"]
    assert out["S5_osd253_c3h"].startswith("differs in C3H") and "voting missions differ" in out["S5_osd253_c3h"]
    assert out["S2_drop_osd253_v3"] == "label not robust to S2"
    assert out["S4_symmetric_reference"] == "same label as primary"


def test_viv_loader_raises_inside_blinded_modes():
    with H.blinded():
        assert H.is_blinded()
        with pytest.raises(H.BlindingError):
            H.load_arm_frames({}, REPO, {}, [H.OSD253_C57])
    assert not H.is_blinded()


# --------------------------------------------------------------------------- QC audit


def test_generic_qc_audit_relabels_pairs():
    rng = np.random.default_rng(12)
    frame = synthetic_frame("SYN", OSD771_DESIGN, rng)
    audit = H.technical_qc_pairs(frame, [(H.GC, H.VIV), (H.FLT, H.GC)])
    assert list(audit["pair"].unique()) == ["GC-VIV", "FLT-GC"]
    row = audit[(audit["pair"] == "GC-VIV") & (audit["metric"] == "rin")].iloc[0]
    gc = frame.qc.loc[frame.metadata["condition"] == "GC", "rin"]
    viv = frame.qc.loc[frame.metadata["condition"] == "VIV", "rin"]
    assert row["n_x"] == 10 and abs(row["mean_x"] - gc.mean()) < 1e-12 and abs(row["mean_y"] - viv.mean()) < 1e-12
    primary, secondary = H.qc_flags(audit, ["GC-VIV"])
    assert isinstance(primary, bool) and isinstance(secondary, list)


# --------------------------------------------------------------------------- real data (FLT/GC only)


@pytest.fixture(scope="module")
def real_frozen():
    prereg = driver.load_prereg(PREREG)
    provider = driver.RealData(prereg, driver.DEFAULT_CONFIG)
    settings = driver.prereg_settings(prereg, provider.config)
    with H.blinded():
        frozen = provider.frozen(sensitivity=False)
        lists = provider.gene_lists(frozen, settings)
    return provider, settings, frozen, lists


@requires_paths(*REAL_INPUTS)
def test_real_projection_equals_v15_scores_flt_gc(real_frozen):
    provider, settings, frozen, lists = real_frozen
    for mission in driver.DECISION:
        data = frozen.cohorts[mission]
        axes = {p: provider.config["primary_family"][p] for p in driver.AXIS_TARGETS}
        v15, _, _ = score_mission_axes(data, axes, cpm_threshold=settings.cpm_threshold)
        mine = driver.flt_gc_scores(data, driver.programs_for(lists, mission, driver.AXIS_TARGETS))
        assert np.max(np.abs(mine.to_numpy() - v15[list(driver.AXIS_TARGETS)].to_numpy())) <= 1e-12
    # Set programs: podocyte HS and structural_disjoint_481 against the K0 per-animal scores (5 missions).
    k0 = pd.read_csv(REPO / "data/results/podocyte_scaffold_specificity/podocyte_scaffold_scores.tsv", sep="\t")
    for mission, data in frozen.primary.items():
        mine = driver.flt_gc_scores(data, driver.programs_for(lists, mission, [H.PODOCYTE_HS, H.STRUCTURAL_481]))
        ref = k0[k0["mission"] == mission].set_index("animal").loc[mine.index]
        assert np.max(np.abs(mine[H.PODOCYTE_HS].to_numpy() - ref["podocyte_score"].to_numpy())) <= 1e-9
        assert np.max(np.abs(mine[H.STRUCTURAL_481].to_numpy() - ref["structural_score"].to_numpy())) <= 1e-9


@requires_paths(*REAL_INPUTS)
def test_real_generic_qc_audit_reproduces_run_flt_gc_rows(real_frozen):
    _, _, frozen, _ = real_frozen
    ref = pd.read_csv(REPO / RUN / "technical_qc.tsv", sep="\t")
    mine = pd.concat([H.technical_qc_pairs(H.frame_from_mission(d), [(H.FLT, H.GC)]) for d in frozen.primary.values()])
    merged = mine.merge(ref, left_on=["cohort", "metric"], right_on=["mission", "metric"], suffixes=("", "_ref"))
    assert len(merged) == len(ref) == 20
    for a, b in [("mean_x", "mean_flight"), ("mean_y", "mean_control"), ("hedges_g", "hedges_g_ref"), ("welch_p", "welch_p_ref")]:
        assert np.allclose(merged[a], merged[b], rtol=1e-12, atol=1e-12)
    assert (merged["imbalance_flag"].astype(bool) == merged["imbalance_flag_ref"].astype(bool)).all()


@requires_paths(*REAL_INPUTS)
def test_prelock_modes_never_read_viv_or_bsl(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("a VIV/BSL loader was called in a pre-lock mode")

    for name in ("load_arm_frames", "assemble_arm_frame", "_selection_for", "_select_osd253", "_select_osd771",
                 "_select_osd462", "_select_simple"):
        monkeypatch.setattr(H, name, forbidden)
    monkeypatch.setattr(driver.RealData, "arm_frames", forbidden)
    args = driver.build_parser().parse_args(["--power-only", "--results", str(tmp_path), "--power-reps", "200"])
    result = driver.run_power(args, log=lambda *_: None)
    assert set(result["summary"]["target"]) == set(driver.prereg_settings(
        driver.load_prereg(PREREG), {"seed": 20260811, "eligibility": {"cpm_threshold": 0.1}}).headline) | {"paper_verdict"}
    args = driver.build_parser().parse_args(["--reproduction-only", "--results", str(tmp_path)])
    tables = driver.run_reproduction(args, log=lambda *_: None)
    assert tables["summary"]["pass"].all()
    args = driver.build_parser().parse_args(["--validate-prereg-only", "--results", str(tmp_path)])
    summary = driver.run_validate(args, log=lambda *_: None)
    assert summary["analysis_id"] == "clinical_axes_habitat_decomposition_v1"


@requires_paths(*REAL_INPUTS)
def test_real_three_arm_loader_flt_gc_blocks_equal_frozen_and_arm_counts():
    """Loads VIV/BSL columns: shapes, labels and sample names only; no statistic on their values."""
    prereg = driver.load_prereg(PREREG)
    provider = driver.RealData(prereg, driver.DEFAULT_CONFIG)
    frozen = provider.frozen(sensitivity=True, rerun=True)
    frames, audit = provider.arm_frames(frozen, list(H.ARM_COHORTS))
    assert audit["flt_gc_block_equals_frozen"].astype(bool).all() and len(audit) == len(H.ARM_COHORTS) + 1
    expected = {
        H.OSD253_C57: {("VIV", "day25"): 5, ("VIV", "day75"): 5, ("BSL", "day0"): 9, ("GCR_BLUE", "day25"): 4,
                       ("GCR_BLUE", "day75"): 3, ("GCR_WHITE", "day25"): 4, ("GCR_WHITE", "day75"): 5,
                       ("FLT", "day25"): 5, ("FLT", "day75"): 5, ("GC", "day25"): 5, ("GC", "day75"): 4},
        H.OSD253_C3H: {**{(a, b): 5 for a in ("FLT", "GC", "VIV") for b in ("day25", "day75")}, ("BSL", "day0"): 9},
        H.OSD771_IST: {(a, b): 5 for a in ("FLT", "GC", "VIV", "BSL") for b in ("YNG", "OLD")},
        H.OSD771_LAR: {(a, b): 5 for a in ("FLT", "GC", "VIV", "BSL") for b in ("YNG", "OLD")},
        H.OSD462_TOT: {("FLT", "all"): 10, ("GC", "all"): 10, ("VIV", "all"): 11, ("BSL", "all"): 10},
        H.OSD462_MRNA: {("FLT", "all"): 10, ("GC", "all"): 10, ("VIV", "all"): 12, ("BSL", "all"): 10},
        H.OSD462_UPX: {("FLT", "all"): 10, ("GC", "all"): 10, ("VIV", "all"): 12, ("BSL", "all"): 10},
        H.OSD163: {("FLT", "all"): 6, ("GC", "all"): 6, ("BSL", "all"): 6},
    }
    for cohort, cells in expected.items():
        frame = frames[cohort]
        counts = frame.metadata.groupby(["condition", "block"]).size().to_dict()
        assert counts == cells, cohort
        data = frozen.cohorts[cohort]
        fg = list(data.metadata.index)
        assert list(frame.metadata.index[: len(fg)]) == fg
        assert np.array_equal(frame.expression.loc[:, fg].to_numpy(), data.expression.to_numpy(), equal_nan=True)
        assert np.array_equal(frame.counts.loc[:, fg].to_numpy(), data.counts.to_numpy(), equal_nan=True)
        assert frame.expression.shape == (len(data.expression.index), len(frame.metadata))
        assert frame.expression.index.equals(data.expression.index)
    tot = frames[H.OSD462_TOT].metadata
    assert "RR10_KDN_WT_VIV_V1" in tot.index and "RR10_KDN_WT_VIV_V4" not in tot.index
    ist = frames[H.OSD771_IST].metadata
    assert all("_ISS-T_" in a for a in ist.index)
    lar = frames[H.OSD771_LAR].metadata
    assert all("_LAR_" in a for a in lar.index) and not set(lar.index) & set(ist.index)
    assert "Mmus_C57-6J_KDN_VIV_75days_Rep1_V3" in frames[H.OSD253_C57].metadata.index


# --------------------------------------------------------------------------- synthetic end-to-end full run


def synthetic_cohorts(rng):
    d3 = {(a, b): 3 for a in ("FLT", "GC", "VIV") for b in ("day25", "day75")}
    names = {("VIV", "day75", 0): "Mmus_C57-6J_KDN_VIV_75days_Rep1_V3"}
    frames = {
        H.OSD253_C57: synthetic_frame(H.OSD253_C57, {**d3, ("BSL", "day0"): 4, (H.GCR_BLUE, "day25"): 3, (H.GCR_BLUE, "day75"): 3,
                                                      (H.GCR_WHITE, "day25"): 3, (H.GCR_WHITE, "day75"): 3}, rng,
                                      shift={"FLT": 0.6}, names=names),
        H.OSD253_C3H: synthetic_frame(H.OSD253_C3H, d3, rng, shift={"FLT": 0.6}),
        H.OSD771_IST: synthetic_frame(H.OSD771_IST, {(a, b): 3 for a in ("FLT", "GC", "VIV", "BSL") for b in ("YNG", "OLD")}, rng,
                                      shift={"FLT": 0.6}),
        H.OSD771_LAR: synthetic_frame(H.OSD771_LAR, {(a, b): 3 for a in ("FLT", "GC", "VIV") for b in ("YNG", "OLD")}, rng),
        H.OSD163: synthetic_frame(H.OSD163, {("FLT", "all"): 3, ("GC", "all"): 3, ("BSL", "all"): 3}, rng),
    }
    for cohort in (H.OSD462_TOT, H.OSD462_MRNA, H.OSD462_UPX):
        frame = synthetic_frame(cohort, {("FLT", "all"): 3, ("GC", "all"): 3, ("VIV", "all"): 4, ("BSL", "all"): 3}, rng)
        # As preregistered (known_before_lock): OSD-462 FLT-VIV coverage is flagged.
        viv = frame.metadata.index[frame.metadata["condition"] == "VIV"]
        frame.qc.loc[viv, "ratio_genebody_cov_3_to_5"] += 1.0
        frames[cohort] = frame
    return frames


class SyntheticProvider:
    """Stands in for RealData: synthetic FLT/GC MissionData, gene lists and VIV/BSL frames."""

    synthetic = True

    def __init__(self, repo: Path, frames):
        self.repo = repo
        self.frames = frames
        self.config = {"seed": 20260811, "eligibility": {"cpm_threshold": 0.1}}
        self.hashes = []
        self.calls = []

    def frozen(self, *, sensitivity=True, rerun=False):
        cohorts = {c: frozen_part(f) for c, f in self.frames.items()}
        return driver.FrozenInputs(primary=dict(cohorts), cohorts=cohorts)

    def gene_lists(self, frozen, settings):
        programs = synthetic_programs()
        rows = [{"cohort": c, "program": p, "subdomain": s, "n_used": len(g), "genes_used": "|".join(g)}
                for c in frozen.cohorts for p, spec in programs.items() for s, g in spec.subdomains.items()]
        return driver.GeneLists({c: dict(programs) for c in frozen.cohorts}, pd.DataFrame(rows), [])

    def arm_frames(self, frozen, cohorts):
        self.calls.append(list(cohorts))
        return {c: self.frames[c] for c in cohorts}, pd.DataFrame([{"cohort": c, "flt_gc_block_equals_frozen": True} for c in cohorts])

    def reproduction(self, frozen, lists, settings):
        return None  # RUN/K0 references describe the real missions, not synthetic data

    def input_hashes(self):
        return {}


def _synthetic_setup(tmp_path):
    """Synthetic cohorts, a temporary git repo and a fully filled copy of the real preregistration."""
    rng = np.random.default_rng(20261030)
    frames = synthetic_cohorts(rng)
    repo = tmp_path / "repo"
    (repo / "config").mkdir(parents=True)
    _git(repo, "init", "-q")
    provider = SyntheticProvider(repo, frames)

    prereg = driver.load_prereg(PREREG)
    prereg["missions"]["decision_set"] = {
        H.OSD253_C57: {"strain": "C57BL/6J", "blocks": ["day25", "day75"], "n": {"FLT": [3, 3], "GC": [3, 3], "VIV": [3, 3]}},
        H.OSD771_IST: {"mission_arm": "ISS-T", "blocks": ["YNG", "OLD"], "n": {"FLT": [3, 3], "GC": [3, 3], "VIV": [3, 3]}},
    }
    prereg["inference"]["allocation_counts"] = {
        H.OSD771_IST: {"FLT_VIV": 400, "GC_VIV": 400, "FLT_GC": 400},
        H.OSD253_C57: {"FLT_VIV": 400, "GC_VIV": 400, "FLT_GC": 400},
        "S2_drop_osd253_v3": {"FLT_VIV": 200, "GC_VIV": 200},
        "S1_osd462": {"totRNA": 35, "mRNA": 35, "UPX": 35},
        "S5_osd253_c3h": {"FLT_VIV": 400, "GC_VIV": 400},
        "S7_osd771_lar": {"FLT_VIV": 400, "GC_VIV": 400},
    }
    settings = driver.prereg_settings(prereg, provider.config)
    frozen = provider.frozen()
    lists = provider.gene_lists(frozen, settings)
    gate = driver.gate_table(frozen, lists, settings, list(driver.DECISION))
    prereg["classification"]["informative_missions"]["values"] = {
        p: {m: ("informative" if bool(gate[(gate["cohort"] == m) & (gate["program"] == p)]["informative"].iloc[0]) else "not_informative")
            for m in driver.DECISION} for p in settings.headline}
    prereg["power_simulated"]["results"] = {"p_decisive": {p: 0.25 for p in settings.headline}}
    prereg["power_simulated"]["expected_modal_label"] = "synthetic"
    prereg["reproduction_gate"]["result"] = "synthetic"
    assert H.unfilled_fields(prereg) == []
    path = repo / "config/prereg.yaml"
    path.write_text(yaml.safe_dump(prereg, sort_keys=False))
    args = argparse.Namespace(prereg=path, config=REPO / "config/clinical_renal_axes_cross_mission.yaml",
                              results=tmp_path / "out", power_reps=None, chunk_size=4096, brute_force_checks=50)
    return provider, prereg, settings, gate, repo, path, args


@needs_prereg
def test_informative_values_check_statuses():
    settings = driver.prereg_settings(driver.load_prereg(PREREG), {"seed": 20260811, "eligibility": {"cpm_threshold": 0.1}})
    gates = pd.DataFrame([{"cohort": m, "method": "mean", "program": p, "informative": (i + j) % 2 == 0, "a": 1.0, "ci_low": 0.1,
                           "ci_high": 2.0, "df": 15.0} for i, p in enumerate(settings.headline) for j, m in enumerate(driver.DECISION)])
    truth = {p: {m: ("informative" if (i + j) % 2 == 0 else "not_informative") for j, m in enumerate(driver.DECISION)}
             for i, p in enumerate(settings.headline)}
    for value in ("TO_BE_FILLED_BEFORE_LOCK", None, {}):
        check = driver.informative_values_check(value, settings, gates)
        assert set(check["status"]) == {"unfilled"}
        assert driver.informative_values_problems(check, allow_unfilled=True) == []
        assert driver.informative_values_problems(check, allow_unfilled=False)
    check = driver.informative_values_check(truth, settings, gates)
    assert set(check["status"]) == {"match"} and len(check) == len(settings.headline) * len(driver.DECISION)
    assert set(driver.informative_values_check(truth, settings)["status"]) == {"filled"}  # keys only, no data
    wrong = copy.deepcopy(truth)
    first = settings.headline[0]
    wrong[first][driver.DECISION[0]] = "not_informative" if truth[first][driver.DECISION[0]] == "informative" else "informative"
    check = driver.informative_values_check(wrong, settings, gates)
    assert (check["status"] == "mismatch").sum() == 1 and driver.informative_values_problems(check, allow_unfilled=True)
    missing = copy.deepcopy(truth)
    del missing[first][driver.DECISION[1]]
    missing["not_a_program"] = {"OSD-253": "informative"}
    check = driver.informative_values_check(missing, settings)
    assert (check["status"] == "missing").sum() == 1 and (check["status"] == "extra_key_ignored").sum() == 1
    assert len(driver.informative_values_problems(check, allow_unfilled=True)) == 1
    check = driver.informative_values_check({first: {"OSD-253": "maybe"}}, settings)
    assert check["status"].str.startswith("unparseable").all()


@needs_git
@needs_prereg
@pytest.mark.parametrize("edit", ["mismatch", "missing_key"])
def test_full_run_refuses_wrong_informative_values_before_any_viv_read(tmp_path, edit):
    provider, prereg, settings, gate, repo, path, args = _synthetic_setup(tmp_path)
    values = prereg["classification"]["informative_missions"]["values"]
    first, mission = settings.headline[0], driver.DECISION[0]
    if edit == "mismatch":
        values[first][mission] = "not_informative" if values[first][mission] == "informative" else "informative"
    else:
        del values[first][mission]
    path.write_text(yaml.safe_dump(prereg, sort_keys=False))
    _git(repo, "add", "config/prereg.yaml")
    _git(repo, "commit", "-q", "-m", "lock")
    with pytest.raises(driver.PreregistrationError, match="informative_missions.values"):
        driver.run_full(args, provider=provider, log=lambda *_: None)
    assert provider.calls == []  # arm_frames (the VIV/BSL loader) was never called


@needs_git
@needs_prereg
def test_synthetic_full_run_end_to_end_with_lock_guard(tmp_path):
    provider, prereg, settings, gate, repo, path, args = _synthetic_setup(tmp_path)

    with pytest.raises(driver.PreregistrationError, match="not tracked"):
        driver.run_full(args, provider=provider, log=lambda *_: None)
    assert provider.calls == [] and not (tmp_path / "out").exists()

    _git(repo, "add", "config/prereg.yaml")
    _git(repo, "commit", "-q", "-m", "lock")
    result = driver.run_full(args, provider=provider, log=lambda *_: None)
    assert provider.calls and H.OSD253_C57 in provider.calls[0]
    outdir = tmp_path / "out" / driver.OUTPUT_SUBDIR
    for name in ("contrasts", "mission_labels", "program_labels", "paper_verdict", "rho", "hedges_g", "pooled", "permutation",
                 "technical_qc", "basal", "light", "scores", "sentences"):
        assert (outdir / f"habitat_{name}.tsv").exists(), name
    assert (outdir / "habitat_gene_lists.tsv").exists() and (outdir / "habitat_informative_gate.tsv").exists()
    values_check = pd.read_csv(outdir / "habitat_informative_values_check.tsv", sep="\t")
    assert set(values_check["status"]) == {"match"} and len(values_check) == len(settings.headline) * len(driver.DECISION)
    manifest = yaml.safe_load((outdir / "habitat_manifest.json").read_text())
    assert manifest["lock_commit"] and manifest["guard"]["prereg_guard"] == "clean"
    analyses = set(result["program_labels"]["analysis"])
    assert {"primary", "S1_osd462_totRNA", "S2_drop_osd253_v3", "S3_qc_covariate", "S4_symmetric_reference",
            "S5_osd253_c3h", "S6_median_score", "S7_osd771_lar", "S8_hs_minus_barrier"} <= analyses
    perm = result["permutation"]
    assert (perm["identity_max_abs_diff"] <= 1e-10).all()
    assert (perm.loc[perm["path"] == "vectorized", "brute_force_max_abs_diff"] <= 1e-10).all()
    assert set(perm.loc[perm["analysis"] == "S6_median_score", "path"]) == {"brute_force"}
    labels = result["program_labels"]
    assert set(labels["label"]) <= set(H.parse_classification(prereg).program_precedence)
    assert set(result["paper_verdict"]["paper_verdict"]) <= set(H.PAPER_PRECEDENCE)
    contrasts = result["contrasts"]
    prim = contrasts[(contrasts["analysis"] == "primary") & (contrasts["estimator"] == "unadjusted")]
    for (cohort, program), sub in prim.groupby(["cohort", "program"]):
        est = sub.set_index("contrast")["estimate"]
        assert abs(est["b"] - est["a"] - est["c"]) <= 1e-12
    gate_rows = gate.set_index(["cohort", "program"])
    for cohort in driver.DECISION:
        for program in settings.headline:
            a = prim[(prim["cohort"] == cohort) & (prim["program"] == program) & (prim["contrast"] == "a")]["estimate"].iloc[0]
            assert abs(a - gate_rows.loc[(cohort, program), "a"]) <= 1e-12  # a uses FLT and GC animals only
    assert not result["light"].empty and not result["basal"].empty
    mission_labels = result["mission_labels"]
    s1 = mission_labels[mission_labels["analysis"].str.startswith("S1_")]
    assert set(s1.loc[s1["cohort"].str.startswith("OSD-462"), "label"]) == {"NOT_EVALUABLE_TECHNICAL"}
    sentences = result["sentences"].set_index("program")["sentence"]
    never = [p.lower() for p in prereg["reporting_language"]["never"]]
    for program, sentence in sentences.items():
        assert driver.SLOT_PATTERN.findall(sentence) == [] and "(c, CI)" not in sentence and "(m, CI)" not in sentence, sentence
        assert not [p for p in never if p in sentence.lower()]
        assert "m = " in sentence and "c = " in sentence and "S1 (OSD-462 totRNA" in sentence and "n per arm per stratum" in sentence
    assert "which overlaps the structural program (K0)" in sentences[H.PODOCYTE_HS]
    assert "which overlaps" not in sentences[H.BARRIER]
    assert "versus_primary" in result["program_labels"] and "voting_missions" in result["program_labels"]
