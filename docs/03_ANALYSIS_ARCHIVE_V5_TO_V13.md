# Analysis archive, v5 to v13 (retired branches)

Plans, results, and audits for the analysis branches that preceded Workflow D: network rewiring (v5), v10/v11 phenotype anchoring and OSD-462 multi-omics, the LayerScore/methods-paper idea, the OSD-462 Stage-0 provenance audit and the v13 DCT2/ASDN phospho reanalysis, and Grey60. Kept for provenance; none of these is a current claim.

Consolidated on 2026-10-30: each section reproduces one original document verbatim (headings demoted one level). Originals are recoverable from git at commit `a550d39`; the full old-to-new map is in `docs/01_PROJECT_STATUS_AND_DECISIONS.md`.

## Contents

- **Workflow A network rewiring and manuscript v5 (retired)**
  - [Statistical Robustness & Biological-Claim Assessment — RRRM-2 Kidney Transcriptome (Manuscript v5)](#statistical-assessment-v5) — `statistical_assessment_v5.md` (historical)
  - [Annotated Issues — LAR Reversal Analysis & Manuscript v5](#annotated-issues-v5) — `annotated_issues_v5.md` (historical)
  - [Data-provenance audit — hardcoded values masquerading as computed results](#provenance-audit-2026-06-06) — `provenance_audit_2026-06-06.md` (historical audit)
- **v10/v11 phenotype anchoring and OSD-462 multi-omics (retired; v11/v12 phospho headline retracted by the Stage-0 audit)**
  - [Phenotype-Anchoring Reframe — Plan](#phenotype-anchoring-plan) — `phenotype_anchoring_plan.md` (historical)
  - [Regulator-Activity Prioritization — Pre-registration (v10)](#regulator-activity-prioritization-plan) — `regulator_activity_prioritization_plan.md` (historical preregistration (v10))
  - [OSD-462 Multi-Omics Anchor — Analysis Plan](#osd462-multiomics-analysis-plan) — `osd462_multiomics_analysis_plan.md` (historical)
  - [OSD-462 Local Data Manifest](#osd462-data-manifest) — `osd462_data_manifest.md` (reference (OSD-462 local data))
  - [Resolving the upstream driver of spaceflight WNK–SPAK–NCC dephosphorylation](#mechanism-experiment-design) — `mechanism_experiment_design.md` (historical)
  - [V11 Execution Research Plan](#v11-execution-research-plan) — `v11_execution_research_plan.md` (historical; hashed as a manifest input by the v11-core code)
  - [V11 Execution Results](#v11-execution-results) — `v11_execution_results.md` (historical)
  - [v11 Novelty-Extension Implementation Plan](#v11-novelty-extensions-implementation-plan-2026-06-06) — `v11_novelty_extensions_implementation_plan_2026-06-06.md` (historical)
  - [v11 Layer-Specificity Execution Summary](#v11-layer-specificity-execution-summary-2026-06-07) — `v11_layer_specificity_execution_summary_2026-06-07.md` (historical)
  - [v11 Module 4 — Gate 0 verdict: non-kidney matched multi-omic spaceflight data](#v11-gate0-negative-control-search-2026-06-07) — `v11_gate0_negative_control_search_2026-06-07.md` (historical)
  - [V11 Perturbation Triangulation Analysis](#v11-perturbation-triangulation-analysis) — `v11_perturbation_triangulation_analysis.md` (historical)
  - [V11 Reviewer-Ready Revision Packet](#v11-reviewer-ready-revision-packet) — `v11_reviewer_ready_revision_packet.md` (historical)
  - [DCT2-leaning enrichment — score-robustness hardening pass (2026-07-10)](#v11-dct2-score-hardening-2026-07-10) — `v11_dct2_score_hardening_2026-07-10.md` (historical)
  - [Prose & Tone Audit — `manuscript_v11.tex`](#manuscript-v11-prose-audit) — `manuscript_v11_prose_audit.md` (historical)
  - [Final-draft prose audit — `manuscript_v12` (version / pipeline "artifact" language)](#manuscript-v12-prose-audit) — `manuscript_v12_prose_audit.md` (historical)
- **LayerScore and methods-paper planning (retired)**
  - [LayerScore and spaceflight-kidney literature review](#layerscore-literature-review-2026-07-19) — `layerscore_literature_review_2026-07-19.md` (historical)
  - [Methods paper: analysis plan](#methods-paper-analysis-plan-2026-07-29) — `METHODS_PAPER_ANALYSIS_PLAN_2026-07-29.md` (historical)
- **OSD-462 Stage 0 provenance and v13 DCT2/ASDN phospho reanalysis (retired)**
  - [OSD-462 Stage 0 provenance audit](#osd462-stage0-provenance-audit-2026-07-28) — `OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md` (current fact: condition aliased with reporter-tag block)
  - [OSD-462 Stage 0 manuscript reporting](#osd462-stage0-manuscript-reporting-2026-07-29) — `OSD462_STAGE0_MANUSCRIPT_REPORTING_2026-07-29.md` (historical)
  - [Stage 0 go/no-go — protocol eligibility and effect-size anchor](#stage0-go-no-go-2026-07-29) — `STAGE0_GO_NO_GO_2026-07-29.md` (historical)
  - [Flight-blind DCT subtype reference rebuild](#dct-subtype-reference-rebuild-2026-07-28) — `DCT_SUBTYPE_REFERENCE_REBUILD_2026-07-28.md` (historical; frozen reference)
  - [Prospective DCT2/CNT–ASDN phosphoproteomic reanalysis](#dct-asdn-phospho-reanalysis-plan-2026-07-28) — `DCT_ASDN_PHOSPHO_REANALYSIS_PLAN_2026-07-28.md` (historical plan)
  - [V13 continuous parent-gene phosphoproteomic inference](#v13-continuous-phospho-inference) — `v13_continuous_phospho_inference.md` (historical)
  - [V13 inference reporting](#v13-reporting) — `v13_reporting.md` (historical)
  - [V13 kidney-compartment adversarial audit](#v13-compartment-adversarial-audit-plan-2026-08-02) — `V13_COMPARTMENT_ADVERSARIAL_AUDIT_PLAN_2026-08-02.md` (historical)
- **Grey60 (retired, no-go)**
  - [Grey60 adversarial go/no reanalysis](#grey60-adversarial-reanalysis-plan-2026-07-29) — `GREY60_ADVERSARIAL_REANALYSIS_PLAN_2026-07-29.md` (historical)
  - [Grey60 adversarial go/no report](#grey60-go-no-go-report-2026-07-29) — `GREY60_GO_NO_GO_REPORT_2026-07-29.md` (historical; no-go)

---

# Part: Workflow A network rewiring and manuscript v5 (retired)

<a id="statistical-assessment-v5"></a>

> **Source:** `docs/statistical_assessment_v5.md` · **Status:** historical

## Statistical Robustness & Biological-Claim Assessment — RRRM-2 Kidney Transcriptome (Manuscript v5)

**Reviewer pass:** May 2026 · **Production run reviewed:** `run_20260519_000547_2500g` · **Manuscript:** `latex_paper/manuscript_v5.tex` (and v4 for comparison)
**Code reviewed:** `src/networks/lar_reversal.py`, `scripts/run_lar_reversal_analysis.py`, `scripts/plot_lar_reversal_dashboard.py`, `tests/test_lar_reversal.py`, plus the state-space / mechanism-axis inputs that feed them.
**Verification:** all 15 unit tests re-run (pass); the LAR reversal vector statistics, component effects, and interaction tests were re-executed and re-derived independently. Numbers below were reproduced, not taken on trust.

---

### 1. Executive verdict

The project is **not** "we did DE and WGCNA and found this." It is a genuinely thoughtful cross-cohort contrast-vector study, and the manuscript is, in most places, honestly hedged. But the headline that v5 is built around — the **age-specific LAR reversal / three-program story** — is the weakest-supported part of the paper, and it is currently *over-promoted relative to what the statistics support*.

Three findings drive that verdict, all verified against the code and outputs:

1. **The single number the v5 Results section and the chat discourse treat as the sharpest result — young LAR matrix-minus-DCT effect = −0.782 — is not statistically distinguishable from zero** (Welch p = 0.36, BH q = 0.54). The "young LAR goes the other way" claim rests on a non-significant point estimate.
2. **The young state-space cosine of −0.993 has a bootstrap 95% CI of roughly [−0.99, +0.78]** — it spans almost the entire possible range and crosses zero. The manuscript reports the permutation p (0.0025) and q (0.0375) for this result but **omits the bootstrap CI**, which tells the opposite story. When the two resampling schemes disagree this hard, "robust" is not a defensible word.
3. **The statistically defensible part of the LAR analysis — the component arm×flight interactions — is exactly reproducible by a one-line ordinary-least-squares interaction model.** I verified this: `lm(score ~ flight*arm + age)` gives matrix interaction β = +1.738, p = 0.0006 and matrix−DCT β = +2.366, p = 0.011, matching the script's permutation output (q = 0.005 and 0.032) to within rounding. The permutation/bootstrap wrapper does not add discovery power; it re-prices a standard differential gene-set-score test.

None of this kills the project. The cross-cohort ISS-T/OSD-513 alignment (the v4 core) is real and modestly supported. But the claim hierarchy needs to be re-leveled: the LAR section should be demoted from "biological center of the paper" to "an arm-divergence observation with one suggestive, underpowered age interaction."

---

### 2. What the dataset can and cannot support

RRRM-2 (OSD-771) is **n = 5 per Age × Arm × Environment cell** (verified from `state_space_scores.tsv`: 16 cells × 5 = 80 RRRM-2 samples). The LAR reversal analysis uses only FLT and GC, so:

- Pooled arm effect: 10 FLT vs 10 GC per arm (age-balanced average of two 5-vs-5 contrasts).
- **Age-stratified arm effect: 5 FLT vs 5 GC.** Every "young LAR" / "old LAR" number in the manuscript and dashboard rests on a 5-vs-5 difference of means.

A 5-vs-5 mean difference can support a *large, consistent* main effect. It cannot support a **three-way Age × Arm × Flight interaction** as a confirmatory claim — that estimand divides the already-small signal across 8 cells. The manuscript's own Limitations section says exactly this ("age-stratified LAR results [are] descriptive even when the effect size is large"). The problem is that the **Results section and the abstract do not honor that caveat** — they present −0.782 and the −0.993 cosine as findings, and the title and claim hierarchy are reorganized around them.

So the honest framing of the data envelope:

| Estimand | Supportable? |
|---|---|
| ISS-T flight effect (matrix up, DCT down), pooled | Yes — large, consistent, externally echoed |
| LAR flight effect, pooled | Yes — and it is ≈ 0 (attenuation), see §4.5 |
| ISS-T vs OSD-513 directional alignment | Yes, modestly (bootstrap CI excludes 0; permutation p = 0.127) |
| Arm × Flight interaction (pooled), matrix axis | Yes — but it is ordinary DE on a gene-set score (§4.6) |
| **Age × Arm × Flight interaction (the young-LAR-reversal claim)** | **No — underpowered; the key number is n.s.** |

---

### 3. Statistical robustness — detailed findings

#### 3.1 `matrix_minus_dct` is a redundant feature and it inflates the state-space cosine

`STATE_FEATURES` (`src/networks/lar_reversal.py:29`) contains five features, but I verified that one is a deterministic linear combination of two others:

```
matrix_minus_dct  ==  matrix_component − dct_transport_component
(max abs residual across all 219 samples = 8.9e-16)
```

So the "5-dimensional state space" is really **rank 4**, and the matrix and DCT directions are **double-counted** in every cosine and norm computed over `STATE_FEATURES`. Because the ISS-T flight effect loads almost entirely on the matrix↑/DCT↓ contrast, including `matrix_minus_dct` mechanically pushes `cos(v_LAR, v_ISS)` toward ±1. The young-cohort cosine of −0.993 is *partly an artifact of this redundancy*: when both arms' effect vectors are dominated by one shared axis that happens to point opposite ways, near-perfect anti-alignment is almost guaranteed in a rank-4 space.

**Fix:** drop `matrix_minus_dct` from any feature *set* used for cosine/projection (keep it only as a scalar readout), or compute the cosine on the genuinely independent components only.

#### 3.2 The cosine is computed over far too few effective dimensions

`cos(v_LAR, v_ISS)` is reported for `state_space` (5 features, eff. rank 4), `mechanism_scores` (11 features), and `special_clock_s1p_rbm3` (12). These are not 5–12 *independent* measurements. `matrix_component`, `ecm_organization`, `fibrosis_tgfb_emt`, `integrin_cell_adhesion`, `mmp_adam_proteolysis` are all matrix/ECM gene-set scores and are strongly mutually correlated. The effective dimensionality of the mechanism vector is closer to **2–3** (a matrix/ECM/innate axis, a DCT/transport axis, maybe a clock axis). A cosine over ~2–3 effective dimensions is a high-variance statistic, and its sign is essentially set by the matrix axis. That is why the cosine "result" so closely tracks the gene-set-mean comparison the user already did by hand in chat.

#### 3.3 The central problem: bootstrap and permutation disagree, and the manuscript reports only the favorable one

Re-derived from the actual code (`reversal_summary_for_features`, seed 20260520, 2000×2000):

| Feature set | Age | cos(LAR,ISS) | Bootstrap 95% CI | Permutation p | Manuscript reports |
|---|---|---|---|---|---|
| state_space | pooled | −0.493 | **[−0.962, +0.623]** | 0.258 | "weak … attenuation" ✓ |
| state_space | **YNG** | **−0.993** | **[−0.99, +0.78]** | **0.0025** | cosine, perm p, q — **CI omitted** |
| state_space | OLD | −0.133 | [−0.886, +0.672] | 0.439 | "weak, inconclusive" ✓ |
| mechanism_scores | pooled | −0.725 | [−0.879, −0.082] | 0.014 | cosine + CI + p ✓ |
| mechanism_scores | YNG | −0.766 | [−0.876, −0.114] | 0.012 | — |
| mechanism_scores | OLD | −0.495 | [−0.808, +0.282] | 0.106 | — |

The young state-space row is the engine of the v5 reframing, and it is **internally contradictory**: the permutation null says the FLT/GC labels are not exchangeable (p = 0.0025), but the bootstrap says the *direction* of the effect — the −0.993 cosine itself — is not a stable estimate (CI runs from −0.99 all the way to +0.78). Both came out of the same function call; the manuscript cites the permutation/q from that row and silently drops the CI.

Why they disagree: with n = 5 per cell, a bootstrap resample routinely triples one mouse and drops two others. The cosine is a ratio, so one or two influential mice flip it. The permutation null, by contrast, is narrow because shuffling labels within n = 5 cells produces small, structureless effect vectors — so *any* structured observed vector lands in the tail. The correct reading is **"there is a flight effect, but the −0.993 anti-alignment is driven by a couple of mice and is not a stable directional estimate."**

A defensible paper cannot report q = 0.0375 for a quantity whose own bootstrap CI crosses zero. Either both are shown side by side with the contradiction discussed, or the claim is downgraded.

#### 3.4 The headline young-LAR effect size is not significant

From `lar_reversal_component_effects.tsv` (re-confirmed):

```
matrix_minus_dct  ISS-T  YNG   effect = +3.204   Welch p = 0.0046   q = 0.025   (significant)
matrix_minus_dct  LAR    YNG   effect = −0.782   Welch p = 0.361    q = 0.542   (NOT significant)
matrix_minus_dct  LAR    pooled effect = −0.112   Welch p = 0.865    q = 0.895   (≈ zero)
```

The young ISS-T shift is real. The young LAR −0.782 — the number the chat discourse called "GOING THE OTHER WAY" and the number v5's Results calls "moves in the opposite direction" — has p = 0.36. It is noise around zero. The *pooled* LAR effect is −0.11 (p = 0.87): textbook **Model A attenuation**, not reversal.

So the strongest honest statement is: *"LAR shows no detectable matrix−DCT flight response (pooled effect ≈ 0); the Arm×Flight interaction is significant because ISS-T responds and LAR does not."* That is attenuation. "Reversal," and especially "young-specific reversal," is not supported by the effect-level statistics.

#### 3.5 The component interaction tests are ordinary least squares with extra steps (verified)

I ran a plain OLS model `score ~ flight + arm + age + flight:arm` on the RRRM-2 FLT/GC samples:

```
matrix_minus_dct        Arm×Flight interaction  β = +2.366   t = +2.68   p = 0.011
matrix_component        Arm×Flight interaction  β = +1.738   t = +3.76   p = 0.0006
dct_transport_component Arm×Flight interaction  β = −0.628   t = −1.02   p = 0.314
```

These match `lar_reversal_pathway_interactions.tsv` (matrix β = 1.738, q = 0.005; matrix−DCT β = 2.366, perm p = 0.019, q = 0.032; DCT q = 0.344) essentially exactly. **The permutation + bootstrap apparatus reproduces a standard linear-model interaction term** — the same term `limma`/`DESeq2` fit per gene. This is important for the "could DGEA do this?" question (§5): the *defensible* layer of the LAR analysis is differential gene-set testing. The custom machinery is a re-implementation, not a new capability.

A subtler point: because pooled LAR effects are ≈ 0 for nearly every feature, `interaction = ISS_effect − LAR_effect ≈ ISS_effect`. The interaction permutation test is therefore largely **detecting "ISS-T has a flight effect"** — pure DGEA — and `lar_opposes_iss` (set whenever the two signs merely differ, `lar_reversal.py:489`) flags small noise-level LAR values (−0.12, −0.15, −0.27) as "opposes," which over-reads attenuation as reversal.

#### 3.6 The mechanism-switch decomposition is circular and carries no uncertainty

`mechanism_axis_definitions` (`lar_reversal.py:689`) hand-defines axes (`matrix_high_dct_low`, `circadian_dct_state`, `s1p_matrix`, `transport_rebound`, …) as weighted sums of **the same features** being decomposed. Projecting an effect vector onto hand-weighted combinations of its own components is descriptive bookkeeping, not a test. Three concrete problems:

- **No uncertainty.** `lar_mechanism_switch_scores.tsv` has point estimates only — no CI, no p, no q. The v5 "Panel D" numbers (circadian_dct ISS −1.94 / LAR +0.31; s1p_matrix +1.40 / −0.91; transport_rebound −0.35 / −0.91) are unquantified point estimates presented as a "three-program" finding.
- **Collinear, ill-conditioned basis.** The axes overlap heavily, so `np.linalg.lstsq` is ill-posed; `simple_projection_coefficient` and `multi_axis_regression_coefficient` disagree badly (transport_rebound ISS-T: −1.53 vs −0.35). Which one is "the" coefficient is arbitrary.
- **Poor fit.** For ISS-T, `residual_norm_all_axes = 4.88` vs `effect_norm = 5.92` → the six axes explain only ~32% of the effect-vector variance. The "decomposition into three clean programs" framing is not what the numbers show; two-thirds of the signal is residual.

#### 3.7 `node2vec_displacement_magnitude_summary` cosine = +0.997 is a non-result

`node_summary_rows` computes `cos(D_ISS, D_LAR)` where `D` are **displacement *magnitudes*** — non-negative by construction. The cosine of two all-positive vectors is trivially near +1; the observed +0.9972 carries no information. It is labeled "exploratory" and the manuscript explains it away ("as expected for a non-directional movement metric"), which is fine — but it should not sit in `lar_reversal_vector_summary.tsv` as if it were a comparable measurement. Either drop it or compute a directional quantity.

#### 3.8 Multiple-testing correction is applied across non-independent rows

`add_q_values` (`run_lar_reversal_analysis.py:156`) BH-corrects across all 17 rows of the vector summary. Those rows are not independent tests: `state_space` pooled/YNG/OLD are nested subsets of the same samples; `mechanism_scores`, `special_clock_s1p_rbm3`, and `all_gene_expression` are overlapping views of one expression matrix. BH assumes independence or positive dependence across *distinct* hypotheses; nested age scopes of one feature set violate the spirit of the family. The q-values are therefore optimistic, and they are also the q-values the manuscript quotes (e.g. young state-space q = 0.0375). Define the test family explicitly and correct within it, or report raw p with the family stated.

#### 3.9 Cross-run input provenance

`run_lar_reversal_analysis.py` defaults mix runs: state scores from `run_20260519_000547_2500g`, WGCNA eigengenes from `run_20260505_remediated_2500g` (`:49`), cross-OSDR summary from `run_20260519_cosine_perm_null` (`:50`). The manifest records SHA-256 of each input, so it is auditable — but a single manuscript figure built from three different pipeline runs is a reproducibility smell and a reviewer will ask. Pin all inputs to one run, or document why each differs.

#### 3.10 A shared RNG threads all resampling

One `np.random.default_rng(seed)` is created in `main()` and passed through every `reversal_summary_for_features` and `interaction_table` call in sequence (`run_lar_reversal_analysis.py:263` onward). Results are reproducible as a whole, but a single feature set's bootstrap is not independently reproducible, and reordering feature sets changes every downstream draw. Minor, but for a paper, give each analysis block its own seeded child generator (`rng.spawn`).

#### 3.11 What is statistically solid

To be fair to the work — these parts hold up:

- **ISS-T pooled flight effect.** matrix +1.25 (p = 0.002), DCT −1.00 (p = 0.035), matrix−DCT +2.25 (p = 0.003). Large, consistent, age-robust at the pooled level.
- **ISS-T / OSD-513 alignment.** cosine +0.641, bootstrap CI [0.351, 0.814] excludes zero. The label-permutation p = 0.127 does not reach 0.05, and the manuscript says so plainly. "Robust under bootstrap, not significant under the external-label null" is a fair, correctly stated claim.
- **Pooled mechanism-score anti-alignment.** cosine −0.725, CI [−0.879, −0.082] excludes zero, perm p = 0.014. This is the *one* LAR-divergence number that survives its own bootstrap. It supports "LAR diverges from ISS-T at mechanism-score scale" — i.e. arm divergence — but **not** "reversal" and **not** "young-specific."
- **The unit tests pass** (15/15) and the manifest/SHA discipline is genuinely good practice.
- The manuscript's Methods, Limitations, and the OSD-253 "association not requirement" framing are careful and honest.

---

### 4. Are the biological claims sound?

Going down the v5 claim hierarchy (Results §"Claim hierarchy", lines 552–560):

**Claim 1 — "RRRM-2 cannot resolve the original age-rewiring contrast."** Sound and honestly stated. Good scientific hygiene to lead with a negative result.

**Claim 2 — "ISS-T aligns with OSD-513; LAR anti-aligns."** The ISS-T half is sound (bootstrap-supported, permutation-suggestive). The LAR "anti-aligns" half is weaker than stated: cosine −0.511 with CI [−0.726, −0.231] excludes zero, but permutation p = 0.178. "Anti-aligns" is acceptable as a directional description if paired with "not significant under the permutation null" — which the manuscript does do in the abstract. Acceptable, borderline.

**Claim 3 — "The aligned ISS-T direction is a matrix-high / DCT-low tubulointerstitial state."** Sound. This is the strongest, most defensible claim in the paper and should be the headline.

**Claim 4 — "Young LAR moves opposite to young ISS-T; old LAR does not."** **Not sound as stated.** The young LAR effect (−0.782) is not significant (p = 0.36); the young cosine (−0.993) has a bootstrap CI crossing zero. What the data support is: *ISS-T responds and LAR does not, and the failure-to-respond may be larger in young mice* — an attenuation-with-possible-age-modulation observation, not a reversal.

**Claim 5 — "Three separable programs (matrix/S1P/innate reversal, clock-DCT rebound, persistent transport disruption)."** **Not sound as a confirmatory claim.** It rests on the circular, uncertainty-free mechanism-switch decomposition (§3.6) that explains only ~32% of the effect variance. As a *hypothesis* it is interesting and worth stating — but it is currently written as a result.

**Claim 6 — "OSD-253: TLR4 association, not requirement."** Sound and carefully hedged. The strain-delta CIs cross zero and the manuscript says so.

**Claim 7 — "WGCNA / LIONESS / node2vec are annotation and prioritization."** Sound — correctly demoted, FDR-weak signals honestly reported.

**Net:** Claims 1, 3, 6, 7 are sound. Claim 2 is borderline-but-defensible. **Claims 4 and 5 — the entire reason v5 exists — are over-stated.** They should be reworded as hypotheses, or supported with the analyses in §6.

---

### 5. Are the claims novel — and could plain DGEA/DGEA recover them?

This is the question the user keeps circling, so directly:

**The matrix↑ / DCT↓ ISS-T signal: yes, DGEA recovers it.** The mechanism/state scores *are* gene-set mean expression scores; a FLT-vs-GC contrast on them is gene-set differential expression. The chat discourse already showed this by hand ("ISS-T matrix +0.201"). The component-effects table is Welch tests on gene-set scores. Verified equivalence in §3.5.

**The Arm × Flight interaction: yes, DGEA recovers it.** A one-line `lm(score ~ flight*arm + age)` reproduces the permutation interaction estimates and p-values exactly (§3.5). The custom permutation framework adds no discovery power over standard limma/DESeq2 with an interaction term.

**What is NOT trivially DGEA:**
- The **cross-cohort directional alignment** (ISS-T vs OSD-513 cosine, with bootstrap CI and a label-permutation null). This genuinely needs the vector framing — a per-gene DE table does not give you "the RRRM-2 ISS-T pathway vector points the same way as the OSD-513 pathway vector." This is the real methodological contribution and it is under-sold relative to the LAR section.
- The **explicit three-model competition** (attenuation vs reversal vs switch) as an *analysis design* is a good idea and is not standard DGEA. But as currently executed it does not actually adjudicate the models — the data land on Model A (attenuation) at the pooled level, and the script's own classifier returns three different model calls for three feature sets (`state_space`→A, `mechanism`→B, `special`→A; see `lar_reversal_model_calls.tsv`). An honest reading of the framework's own output is "attenuation, with one underpowered age interaction," not "reversal/switch."

**Novelty bottom line.** The novel, defensible contribution is the **cross-OSDR arm-specific remodeling-axis recurrence** — ISS-T captures a matrix/DCT remodeling direction that recurs in an independent flight cohort, while the live-return arm does not. That is more than "DE + WGCNA," and it is biologically interesting (it reframes spaceflight kidney response as arm/recovery-context-dependent). The "network rewiring discovery engine" and the "LAR three-program reversal" framings are *not* where the novelty is, and the v5 reframing unfortunately moved the spotlight onto the weakest material. The user's own instinct in the chat — "the novelty is the arm-specific remodeling geometry, especially the LAR decoupling phenotype" — is right; the execution just over-claimed the LAR half.

---

### 6. How to fix it — concrete, in priority order

**A. Re-level the claim hierarchy (no new computation).** Make Claim 3 (matrix-high/DCT-low recurrent state) the headline. Demote LAR to: *"the live-return arm shows no detectable matrix−DCT flight response (pooled effect ≈ 0); whether this is attenuation or active reversal, and whether it is age-modulated, is not resolved at n = 5."* Retitle away from "diverge along … programs" toward the v4-style recurrence framing or the "safer title" the chat itself proposed.

**B. Report the bootstrap CI everywhere the permutation p is reported.** Specifically, the young state-space row must show CI [−0.99, +0.78] next to p = 0.0025, with one sentence explaining the disagreement. Reviewers will find this; better to own it.

**C. Drop `matrix_minus_dct` from feature *sets*** used for cosine/projection (§3.1). Keep it only as a scalar. Re-run; expect the state-space cosines to move toward the (more honest, less extreme) mechanism-score values.

**D. Replace the mechanism-switch decomposition with a real test or label it exploratory.** Either attach bootstrap CIs to the projection coefficients and report the fraction of variance explained, or move the whole "three programs" panel to Supplementary and call it a hypothesis. Do not present a rank-deficient, 32%-fit projection as a result.

**E. Formalize the age interaction properly.** The chat already identified the right move: an explicit **age-stratified Arm × Flight interaction table** for `matrix_minus_dct`, `s1p_matrix`, `circadian_dct_state`, `transport_rebound`, with CIs and q-values — and then *report it as underpowered*. If the young-specific Age×Arm×Flight term is not significant (it almost certainly will not be at n = 5), say so. A clearly-stated underpowered interaction is publishable; a non-significant number presented as a finding is not.

**F. Run a genuine DGEA confirmation arm.** `limma`-voom or `DESeq2` with `~ age + arm + flight + arm:flight` on counts. Make the ISS-T vs LAR gene-level logFC scatter (the data already exist in `lar_reversal_gene_scatter.tsv` — note the quadrants are ~50/50: 4440 ISS-up/LAR-down vs 4345 ISS-down/LAR-up, which itself argues *against* a genome-wide reversal and *for* "LAR ≈ noise"). Showing DGEA agrees is a strength, not a weakness; it pre-empts the reviewer's first question.

**G. Fix `node2vec_displacement_magnitude_summary`** — drop it from the vector summary or replace the magnitude cosine with a signed/directional quantity (§3.7).

**H. Pin all inputs to one run** (§3.9) and give each resampling block its own child RNG (§3.10).

**I. Power/sensitivity statement.** Add an explicit note: with n = 5/cell, the minimum detectable Age×Arm×Flight interaction effect size is large; the young-LAR observation is hypothesis-generating and needs an independent cohort or a within-RRRM-2 replication design to confirm.

---

### 7. Verification log

- Environment: repo `venv` symlink is broken in this sandbox; used system Python 3 with `scipy 1.15.3`, `pandas`, `pytest` installed.
- `pytest tests/test_lar_reversal.py tests/test_tubulointerstitial_state.py tests/test_mechanism_axis.py` → **15 passed**.
- Re-ran `reversal_summary_for_features` for `state_space` and `mechanism_scores` (pooled/YNG/OLD, 2000 bootstrap × 2000 permutation, seed 20260520) → reproduced `lar_reversal_vector_summary.tsv` cosines, CIs, and permutation p-values to 3 decimals.
- Verified `matrix_minus_dct == matrix_component − dct_transport_component` (max abs residual 8.9e-16 over 219 rows).
- Re-derived component effects: young LAR `matrix_minus_dct` = −0.782, Welch p = 0.361, q = 0.542 (matches `lar_reversal_component_effects.tsv`).
- Independently fit OLS `score ~ flight*arm + age` on RRRM-2 FLT/GC: matrix interaction β = +1.738 (p = 0.0006), matrix−DCT β = +2.366 (p = 0.011), DCT β = −0.628 (p = 0.314) — matches the script's permutation interaction table.
- Confirmed RRRM-2 design is n = 5 per Age×Arm×condition cell (80 samples; FLT/GC contrasts are 10v10 pooled, 5v5 age-stratified).
- Sample-size and quadrant counts read directly from `state_space_scores.tsv` and `lar_reversal_gene_scatter.tsv`.

See `docs/annotated_issues_v5.md` for the file-and-line issue list.

<a id="annotated-issues-v5"></a>

> **Source:** `docs/annotated_issues_v5.md` · **Status:** historical

## Annotated Issues — LAR Reversal Analysis & Manuscript v5

Companion to `docs/statistical_assessment_v5.md`. Severity: **[BLOCKER]** must fix before submission · **[MAJOR]** materially affects a claim · **[MINOR]** correctness/hygiene.

---

### Code issues

#### [BLOCKER] Redundant feature inflates the state-space cosine
- **File:** `src/networks/lar_reversal.py:29-35` (`STATE_FEATURES`)
- `matrix_minus_dct` == `matrix_component − dct_transport_component` exactly (verified, residual 8.9e-16). The 5-feature "state space" is rank 4; matrix & DCT are double-weighted in every `cosine_similarity` / `vector_stats` / `projection_beta` call over `STATE_FEATURES`.
- **Effect:** pushes `cos(v_LAR, v_ISS)` artificially toward ±1, especially the young −0.993.
- **Fix:** remove `matrix_minus_dct` from `STATE_FEATURES`; keep it only as a scalar readout. Re-run the vector summary.

#### [BLOCKER] Bootstrap CI and permutation p contradict each other for the young state-space result
- **File:** `src/networks/lar_reversal.py:341-354` (`reversal_summary_for_features`, bootstrap vs permutation blocks)
- For `state_space / YNG`: cosine −0.993, permutation p = 0.0025, **bootstrap 95% CI ≈ [−0.99, +0.78]** (crosses zero).
- The two resampling schemes disagree because n = 5/cell makes the cosine sample-driven. Manuscript reports the permutation/q, omits the CI.
- **Fix:** always report both; downgrade any claim where the bootstrap CI crosses zero.

#### [MAJOR] `lar_opposes_iss` flags noise-level attenuation as reversal
- **File:** `src/networks/lar_reversal.py:489`
- `bool(np.sign(iss) != np.sign(lar) and abs(lar) > EPS and abs(iss) > EPS)` — set `True` whenever signs merely differ, so LAR values of −0.12 / −0.15 / −0.27 (not distinguishable from 0) are labeled "opposes ISS-T."
- **Fix:** require LAR to be significantly non-zero (CI excludes 0) before calling it opposition; otherwise label "attenuation."

#### [MAJOR] Mechanism-switch decomposition is circular, ill-conditioned, and uncertainty-free
- **File:** `src/networks/lar_reversal.py:689-781` (`mechanism_axis_definitions`, `mechanism_switch_decomposition`)
- Axes are hand-weighted sums of the same features being decomposed; `np.linalg.lstsq` (`:766`) is ill-posed because axes are collinear (`simple_` vs `multi_axis_` coefficients disagree badly); output has no CI/p/q; `residual_norm_all_axes` (4.88) is ~82% of `effect_norm` (5.92) → axes explain only ~32% of variance.
- **Fix:** attach bootstrap CIs to projection coefficients and report variance explained, or move "three programs" to Supplementary as an explicitly exploratory hypothesis.

#### [MAJOR] `node2vec_displacement_magnitude_summary` cosine is a meaningless +0.997
- **File:** `scripts/run_lar_reversal_analysis.py:345` + `src/networks/lar_reversal.py:114` (`node_summary_rows`)
- `D_ISS` / `D_LAR` are displacement *magnitudes* (non-negative); the cosine of two all-positive vectors is trivially ≈ +1.
- **Fix:** drop from `lar_reversal_vector_summary.tsv` or replace with a signed/directional metric.

#### [MAJOR] BH correction applied across non-independent vector-summary rows
- **File:** `scripts/run_lar_reversal_analysis.py:156-163` (`add_q_values`)
- BH runs over all 17 rows; `state_space` pooled/YNG/OLD are nested subsets, and `mechanism`/`special`/`all_gene` are overlapping views of one matrix. q-values (incl. the cited young q = 0.0375) are optimistic.
- **Fix:** define the test family explicitly; correct within it (or report raw p with family stated).

#### [MINOR] Cross-run input provenance
- **File:** `scripts/run_lar_reversal_analysis.py:47-50`
- State scores from `run_20260519_000547_2500g`, WGCNA from `run_20260505_remediated_2500g`, cross-OSDR from `run_20260519_cosine_perm_null`. Auditable via manifest SHAs, but one figure spans three runs.
- **Fix:** pin all inputs to a single run or document the divergence.

#### [MINOR] Single shared RNG threads all resampling blocks
- **File:** `scripts/run_lar_reversal_analysis.py:263` (one `rng`, reused across every call at `:325-371`)
- Reproducible globally, but no block is independently reproducible; reordering feature sets changes all downstream draws.
- **Fix:** `rng.spawn()` a child generator per analysis block.

#### [MINOR] Interaction ≈ ISS-T effect because pooled LAR ≈ 0
- **File:** `src/networks/lar_reversal.py:455-456` (`interaction_vec`)
- Since pooled LAR effects ≈ 0, `interaction = ISS − LAR ≈ ISS`; the permutation interaction test largely re-detects "ISS-T has a flight effect" (standard DGEA). Verified: OLS `lm(score ~ flight*arm + age)` reproduces the permutation interaction estimates/p-values.
- **Fix:** state in Methods that the component interaction is equivalent to a linear-model interaction term; do not present it as a network method.

#### [MINOR] Unit tests cover math, not inference
- **File:** `tests/test_lar_reversal.py`
- Tests verify cosine/classification on toy inputs; none check false-positive rate of the permutation test or bootstrap-CI coverage.
- **Fix:** add a null-simulation test (random labels → permutation p uniform; effect ≈ 0).

---

### Manuscript issues (`latex_paper/manuscript_v5.tex`)

#### [BLOCKER] Young-LAR headline rests on a non-significant number
- **Lines 102, 444, 477, 486, 556** — young LAR `matrix_minus_dct` = −0.782 is presented as "moves in the opposite direction." Actual Welch p = 0.361, q = 0.542. Pooled LAR effect = −0.112 (p = 0.865).
- **Fix:** reword to attenuation (pooled LAR ≈ 0); present the young-specific value only as an underpowered, non-significant observation.

#### [BLOCKER] Young state-space cosine cited without its bootstrap CI
- **Line 477** — "cosine = −0.993, directional permutation p = 0.0025, BH q = 0.0375." Bootstrap CI [−0.99, +0.78] (same output row) is omitted.
- **Fix:** report the CI; discuss the bootstrap/permutation disagreement.

#### [MAJOR] Title and claim hierarchy over-weight the LAR result
- **Lines 53-54** (title), **552-560** (claim hierarchy), abstract **99-103**.
- v5 reframes around "diverge along matrix/S1P, clock-DCT, and tubular-transport remodeling programs" — Claims 4 & 5 are the weakest material.
- **Fix:** make the matrix-high/DCT-low recurrent state (Claim 3) the headline; adopt a recurrence-framed or the chat's "safer" arm-divergence title.

#### [MAJOR] "Three separable programs" presented as a result
- **Lines 77, 103, 488-492, 557, 567-577** — built on the circular, 32%-fit mechanism-switch decomposition.
- **Fix:** label as hypothesis; move Panel D logic to Supplementary or attach uncertainty.

#### [MINOR] Age-stratified interaction asserted but not tabulated
- **Lines 486, 556** reference the age pattern; no age-stratified Arm×Flight interaction table with CIs/q exists (only descriptive effects + one pooled interaction).
- **Fix:** add the explicit age-stratified interaction table; report it as underpowered.

#### [MINOR] No standalone DGEA confirmation
- A `limma`/`DESeq2` `~ age + arm + flight + arm:flight` model and the ISS-T-vs-LAR gene logFC scatter would pre-empt the "is this just DE?" question. (Scatter data already in `lar_reversal_gene_scatter.tsv`; quadrants are ~50/50, itself evidence against a genome-wide reversal.)
- **Fix:** add a DGEA confirmation paragraph + figure.

<a id="provenance-audit-2026-06-06"></a>

> **Source:** `docs/provenance_audit_2026-06-06.md` · **Status:** historical audit

## Data-provenance audit — hardcoded values masquerading as computed results

**Date:** 2026-06-06
**Scope:** `src/`, `scripts/`, `config/`, `data/external/`, `latex_paper/`
**Trigger:** review of `src/v11/human_concordance.py` flagged hand-typed marker
buckets, scoring rules, and figure-evidence directions presented as analysis output.

The goal of this pass is to separate three very different things that all look
alike in code: (1) **asserted results** — numbers/directions that feed a claim but
were typed in, not computed; (2) **buried curation** — defensible analyst choices
(predictions, gene sets) with no recorded provenance; and (3) **legitimate config**
— file paths, design constants, and already-sourced gene sets. Only (1) and (2) are
problems. Blanket "delete all hardcoded values" would destroy legitimate config and
preregistered predictions, so each item is classified individually.

---

### Tier 1 — Asserted results that feed a claim (highest priority)

These are numbers or directions that enter a reported result or figure but are not
computed from data.

#### 1.1 `src/v11/human_concordance.py` — AQP2 figure direction — **FIXED & VERIFIED**
- **Was:** `FIGURE_EVIDENCE_ROWS` hardcoded AQP2 `observed_direction="up"`,
  `scored=True`, flowing into `concordance_verdict()` as a Bernoulli trial. The code
  itself admitted "no numeric digitization."
- **Fix:** Digitized Twins SM Fig. S4A from the on-disk PDF
  (`aau8650_garrett-bakelman_sm.pdf`, p.26, rendered ~432 dpi). Flight-twin (TW)
  in-flight vs pre-flight medians: **AQP2 up** (~0.43→0.62), **AGT down**
  (~30000→10000), **RENR down** (~0.40→0.27). Directions now live in
  `config/human_concordance_prereg.yaml` with provenance pointing at
  `data/external/human_spaceflight/figS4A_provenance/` (rendered panel crops +
  `figS4A_digitization.json` carrying the source PDF SHA-256).
- **Effect on results:** none — AQP2's direction was already `up`, so the verdict is
  byte-for-byte preserved (3/3 axes concordant, exact two-sided p=0.25, 4/4 scored
  analytes). RENR resolved from `requires_digitization`→`down` (still unscored
  context). All 7 `tests/test_human_concordance.py` pass.

#### 1.2 `scripts/integration/plot_sixrec_integration.py:125` — hardcoded figure caption — **OPEN (recommend fix next)**
- **Issue:** the panel title hardcodes `"endo vs NCC phospho rho=-0.76, p<.001"`.
  The script reads `phospho_axis_summary.tsv` but **never computes** an endothelial-
  vs-NCC-phospho Spearman correlation, and no results file documents −0.76. This is
  a statistic baked into a figure label with no traceable computation.
- **Recommended fix:** either (a) compute the correlation from the cell-type
  deconvolution vs NCC-phospho data in-script and format the caption from the
  computed value (`f"rho={rho:.2f}, p={p:.1e}"`), or (b) if that correlation is not
  actually part of the analysis, remove the numeric claim from the caption. Do not
  leave a typed-in coefficient in a published figure.

---

### Tier 2 — Buried predictions / curation lacking provenance — **FIXED**

Defensible analyst choices that were correct in substance but undocumented and
editable-in-code. All moved to version-controlled, cited config.

#### 2.1 `human_concordance.py` `TABLE_ANALYTE_SPECS` (prediction + scoring table)
- **Note:** this was *half* the critique — the observed directions are genuinely
  computed from Table S8; only the `expected_direction` and `scored/excluded` flags
  were analyst predictions. The real defect was that a de-facto **preregistration**
  sat in Python where it could be silently edited.
- **Fix:** moved to `config/human_concordance_prereg.yaml` with `prediction_basis`
  and `source` per analyte, under a documented prereg discipline. Code loads it via
  `load_prereg()`. Behavior unchanged.

#### 2.2 `human_concordance.py` OSD-656 marker buckets + `CCL/CXCL/IL/MMP/TIMP` prefix heuristic
- **Note:** lower-stakes than it looks — these only label/sort an **optional context
  table** that never enters the sign test. But they were hand-typed biology with no
  source, plus a `startswith()` heuristic.
- **Fix:** moved to `config/human_urine_marker_panel.yaml`. The distal/RAAS category
  is now **composed from the already-sourced gene sets** in
  `config/mechanism_gene_sets.yaml` (`dct_ncc_wnk_transport`, `macrophage_inflammation`,
  `mmp_adam_proteolysis`) plus explicitly cited extra members. The prefix match is
  retained only as an **explicit, toggleable, citation-noted** nomenclature fallback
  (`family_prefix_fallback.enabled`), not buried logic. Context counts unchanged
  (203 markers, 92 recovery, 0 direct).

---

### Tier 3 — Gene-set duplication / single-source-of-truth violations — **OPEN (itemized)**

Lower stakes: these are duplication, not fabrication. The repo already has a correct
externalization pattern (`config/gene_sets.yaml`, `config/mechanism_gene_sets.yaml`,
`config/anchor_genes.yaml`, resolved through the Ensembl-backed
`src/enrichment/gene_set_loader.py`). The following files re-declare gene sets as
Python literals instead of loading from config. Recommended fix: load from config so
there is one sourced definition per program.

| File | Constant(s) | Note |
|---|---|---|
| `src/v11/core_analysis.py` | `ANCHOR_GENES` | DCT anchor; overlaps `config/gene_sets.yaml:dct_ncc_wnk` |
| `scripts/v11/02_run_v11_core_analysis.py` | `ANCHOR_GENES`, `TRANSPORT_TARGETS` | duplicates core_analysis + config |
| `src/v11/spatial_dct_transport_check.py` | `DCT_TRANSPORT_GENES` | duplicates config dct set |
| `scripts/osd462/02_phospho_axis.py` | `AXIS_GENES`, `GATE_GENES`, `NCC_REGULATORY_SITES` | axis genes duplicate config; sites should cite a phosphosite source |
| `scripts/osd462/01_protein_concordance.py` | `TARGET_SETS` | overlaps mechanism_gene_sets |
| `scripts/regulator_activity/run_phenotype_anchor.py` | `DCT_GENES` | duplicates config dct set |
| `src/networks/lar_reversal.py` | `CORE_CLOCK_GENES`, `PER_CRY_GENES`, `BMAL_CLOCK_GENES`, `DCT_WNK_GENES`, `ALDOSTERONE_ENAC_GENES`, `S1P_AXIS_GENES`, `RBM3_PRESERVATION_GENES` | clock genes are textbook but uncited; others duplicate config |
| `src/visualization/publication_figures.py` | `RETINOL_GENES` | hand-typed; should cite a GO/KEGG retinol set or move to config |
| `src/v11/spatial_reference_projection.py`, `scripts/v11/04_*` | `NICHE_MARKERS` | spatial niche markers; need a cited source |
| `src/v11/perturbation_gse228367_lowk.py`, `h2_occupancy_normalized_phospho.py`, `dct_continuous_gradient.py`, `aldosterone_axis.py` | `TARGET_GENES` etc. | confirm each cites or loads from config |

These should each `from src.enrichment.gene_set_loader import load_gene_sets` (or read
the relevant `config/*.yaml`) rather than hold a private copy. Textbook sets (core
clock) still want a one-line citation comment.

---

### Tier 4 — Non-functional stubs / scaffolding — **OPEN (low risk, label or remove)**

- `scripts/run_full_pipeline.py` — every phase is a `logger.info("[Placeholder] ...")`
  with no computation. Not imported anywhere and not referenced by the manuscript.
  The real analyses live in `scripts/v11/`, `scripts/osd462/`, etc. **Risk:** someone
  mistakes it for the production pipeline. Recommend renaming to
  `run_full_pipeline_skeleton.py` / moving to `docs/`, or deleting.
- `src/validation/multi_study_pool.py:67` — "Guarded placeholder for ComBat-seq."
  Confirm it raises or is clearly inert rather than silently returning unbatched data.

---

### Cleared — NOT problems (do not "fix")

- `src/validation/osd_external_validation.py` `STUDY_SPECS` — legitimate dataset
  config (VST filenames, ISA zips, FLT/GC regex). Correct as-is.
- `src/visualization/publication_figures.py` `CONTRAST_DE_NAMES` — DE output filenames.
- `src/markers/discover_markers.py`, `discover_dct.py` `p_value = 2.0 * sf(...)` —
  computed two-sided p-values, not literals.
- `src/validation/external_replication.py:182` — **good practice**: raises if the
  hypothesis registry contains placeholder features (a guard *against* fabrication).
- `config/*.yaml` gene sets — already sourced and resolver-backed; this is the model
  the Tier-3 offenders should follow.

---

### Verification performed for the fixed items

- `python -m py_compile src/v11/human_concordance.py` → OK.
- Baseline vs refactor run diff: all scored metrics identical (status, 3 axes, p=0.25,
  4 scored analytes); only RENR's unscored direction changed (the intended fix).
- `pytest tests/test_human_concordance.py` → 7 passed.
- AQP2 direction independently re-read from the rendered Fig. S4A panel (saved in
  `data/external/human_spaceflight/figS4A_provenance/`).

### Suggested order for the remaining work

1. **Tier 1.2** (figure caption `rho=-0.76`) — highest integrity priority.
2. **Tier 3** gene-set dedup — mechanical; do per-file with a test run each.
3. **Tier 4** stub labeling.

---

# Part: v10/v11 phenotype anchoring and OSD-462 multi-omics (retired; v11/v12 phospho headline retracted by the Stage-0 audit)

<a id="phenotype-anchoring-plan"></a>

> **Source:** `docs/phenotype_anchoring_plan.md` · **Status:** historical

## Phenotype-Anchoring Reframe — Plan

**Status:** plan · May 2026 · **Companion:** `docs/regulator_activity_prioritization_plan.md`, `docs/v10_route_assessment_and_plan.md`

### Idea

Reframe the paper around a **measured phenotype endpoint** rather than a moved
pathway score — the way the retinal paper predicted measured 4-HNE / TUNEL.
The endpoint here is **loss of NCC/SPAK regulatory phosphorylation** (a measured
transporter-activity readout), with DCT remodeling as a second, established
anchor. The question becomes: *does the DCT/NCC-low RNA state align with a
measured NCC-activity phenotype, animal by animal?*

### Honest tiering of "phenotype" — state this explicitly in the paper

| Tier | Endpoint | Status | What it is |
|---|---|---|---|
| 1 | NCC/SPAK regulatory phosphorylation | **available, animal-matched** | a *molecular activity* phenotype (mass spec) — strong, but still an omic layer of the same tissue homogenate, not imaging/histology |
| 2 | DCT remodeling (segment size, density, pNCC) | **established by Siew 2024** | a *tissue morphology* phenotype — cite as literature anchor unless numeric source data are obtained |
| 3 | Urine/serum electrolytes, stone-risk | **not available** | a *physiology* phenotype — name explicitly as the missing rung / future work |

Be candid: this is **molecular-activity-phenotype anchoring**, one rung below the
retinal paper's imaging anchor. That honesty is a strength, not a weakness.

### Feasibility (verified)

RR-10 RNA-seq and phosphoproteomics were run on the **same animals**: all 30
phospho samples (`RR10_KDN_WT_*`) match RNA samples by animal ID. FL + GC gives
~20 animals with matched RNA + phospho; +BL gives ~30. Per-sample phospho
intensities (`siteQuant_360` channels) and per-sample RNA (VST matrix) are both
available, so a sample-level comparison is constructible.

### Score definitions

**NCC activity phenotype score (per animal).** Pre-specified regulatory sites
only: Slc12a3 pThr53, pThr58, pThr65, pThr68 and SPAK/Stk39 regulatory Ser
sites; Slc12a3 pThr89 included as a sensitivity variant. Per-animal score =
mean of z-scored per-channel phospho intensities across those sites. Where total
Slc12a3 protein is quantified per animal, also compute a protein-normalized
variant (phospho minus total-protein z) and report both — total NCC protein was
shown flat, so this should change little, which is itself the point.
Non-regulatory NCC sites (Ser96/120/122/124) are kept as a **negative-control
score**, not part of the phenotype.

**RNA DCT/NCC-low state score (per animal).** Per-sample mean z of the
DCT/NCC-WNK transport gene set from the OSD-462 VST matrix (and the
matrix-minus-DCT state score as a secondary). **Circularity control:** compute a
variant with Slc12a3 transcript removed from the gene set — the RNA score must
not be carried by the one gene whose phospho is the endpoint.

### The comparison — done rigorously

Join the two scores by animal. Then, in order:

1. **Group level (primary, robust).** Both scores, FL vs GC. The defensible
   claim lives here: flight animals are lower on the RNA DCT/NCC-low state *and*
   lower on NCC regulatory phosphorylation.
2. **Sample level, all animals.** Spearman correlation of RNA-state vs
   NCC-activity score. Report it — but flag that it is inflated by the BL/FL/GC
   group means.
3. **Sample level, condition-adjusted (the real test).** Correlation of the two
   scores *after removing condition means* (within-condition / partial
   correlation). This asks whether the RNA–phospho link holds beyond the shared
   flight response. With ~7–10 animals per condition it is underpowered — report
   the estimate and say so plainly. Do **not** claim per-animal "prediction"
   unless this survives.
4. **Negative control.** Repeat with the non-regulatory NCC phosphosite score;
   it should *not* track the RNA state as strongly. And repeat the RNA score
   with Slc12a3 transcript removed; the relationship should persist.

Honest claim ceiling: "animals and groups lower in the DCT/NCC-low RNA state are
lower in measured NCC regulatory phosphorylation; the relationship is clearest
at the group level, the condition-adjusted test is underpowered." That is a
phenotype-anchored statement and it is defensible.

### Phenotype-anchor figure

One multi-panel figure: (A) RNA state recurrence across RRRM-2 / OSD-513 /
OSD-462; (B) NCC activity phenotype — regulatory pNCC/SPAK down, total NCC
protein flat, non-regulatory sites flat; (C) animal-matched RNA-state vs
NCC-activity scatter, colored by condition, with condition-adjusted fit; (D) DCT
morphology direction from Siew 2024 (literature anchor, clearly labelled); (E)
evidence ladder: RNA state → phospho activity → tissue morphology → physiology,
with rungs 1–2 filled and rung 3 marked as future work.

### Reframed central claim

> Using the established spaceflight DCT/NCC tubulopathy as a phenotype anchor,
> we identify RNA programs that co-vary with measured NCC/SPAK regulatory
> phosphorylation suppression — animal-matched within RR-10 — and with known DCT
> remodeling across public mouse kidney spaceflight datasets.

"Established," "co-vary," "measured," "known DCT remodeling [cite Siew]" — all
honest. It is a genuine step up from "we define a transcriptomic context."

### What this is and is not

- **Is:** a measured-endpoint reframe; an animal-matched RNA↔activity linkage
  that no prior analysis here had; an honest evidence ladder.
- **Is not:** new biology (the NCC phenotype is Siew's), and not a
  tissue/physiology anchor (rungs 2–3 are literature / absent). The phospho
  endpoint and the RNA state are two omic layers of the same homogenate — say so.
- **No new data required**; this reorganizes existing OSD-462 data around a
  phenotype spine. If Siew numeric source data become available, Tier 2 upgrades
  from literature anchor to quantitative anchor.

### Implementation sketch

Add to `src/multiomics/`: per-animal score construction from `siteQuant_360`
channels and the OSD-462 VST matrix; the matched join; group / all-sample /
condition-adjusted comparisons; negative-control variants. One script under
`scripts/regulator_activity/`, unit tests for the scoring and the
condition-adjustment, a manifest, and the phenotype-anchor figure. Estimated:
one focused module + script, comparable in size to the OSD-462 anchor layer.

<a id="regulator-activity-prioritization-plan"></a>

> **Source:** `docs/regulator_activity_prioritization_plan.md` · **Status:** historical preregistration (v10)

## Regulator-Activity Prioritization — Pre-registration (v10)

**Status:** pre-registration · May 2026 · **Companion:** `docs/v10_route_assessment_and_plan.md`

### Purpose

Upgrade v9 from a state map around an established phenotype into an
**activity-anchored candidate-mechanism map**. Central question: *which
regulatory and signaling activity axes plausibly organize the recurring
DCT/NCC-low RNA state around the established spaceflight NCC/DCT phenotype?*

This is **computational mechanism prioritization, not causal discovery**. All
outputs use constrained wording: "candidate upstream organizer", "activity
anchor", "negative boundary" — never "mechanism" or "causal axis". Suggestive,
clearly-labelled results and ranked candidate lists are acceptable and intended
deliverables; the requirement is honest labelling of confidence, not certainty.

### Layers (trimmed from the original six)

**Layer A — kinase activity (KSEA).** Classic Casado et al. (2013) z-score
enrichment on the OSD-462 genome-wide phosphosite flight effects. Curated
renal core kinase-substrate net ships in-repo (`data/external/kinase_substrate/`);
a PhosphoSitePlus-format table can be supplied for the full panel.
*Positive control (pre-registered):* WNK and SPAK_OSR1 must return
`inferred_activity_down` at p < 0.05. **Outcome: passed** — SPAK_OSR1
z = −6.31 (p = 2.8×10⁻¹⁰), WNK z = −4.12 (p = 3.7×10⁻⁵).

**Layer B — TF / pathway activity.** decoupler ULM with PROGENy (pathway) and
DoRothEA/CollecTRI (TF) mouse priors, run **within each cohort** (RRRM-2 ISS-T,
RRRM-2 LAR, OSD-513, OSD-253, OSD-462 RNA) — never by raw cross-study pooling.
Cross-cohort recurrence is classified per regulator. Priors are network-fetched
at run time.

**Dropped from the original v10 plan:** perturbation-signature matching
(LINCS = human cell lines vs mouse DCT — generic, fishable, low defensible
yield) and the histology "audit" (no tissue/raw images available — it is
literature review, kept as a Discussion paragraph citing Siew et al., not a
layer). Rationale in `docs/v10_route_assessment_and_plan.md` §5.

### Integration

One mechanism-evidence ranking table grading candidate axes (WNK/SPAK/NCC;
S1P/adhesion/integrin; TGF-β/ECM; TLR/innate/macrophage; stress/preservation;
hypoxia/NRF2) on RNA recurrence, OSD-462 phospho support, and protein-abundance
boundary, with evidence grades: `activity_anchor`,
`candidate_upstream_organizer`, `candidate_context_axis`,
`technical_or_biological_caution`, `negative_boundary`. Failed/null axes are
retained, not dropped.

### Honest scope

- The kinase layer's top result (WNK-SPAK/OSR1 down) reproduces the Cosmic
  Kidney Disease NCC finding and is the positive control, not a discovery.
- Any kinase axis beyond WNK-SPAK/OSR1 is exploratory nomination.
- TF/pathway activity is RNA-level inference (regulator nomination), not
  measured protein activity.
- Mouse-site numbering in the curated kinase net is approximate for the WNK→
  SPAK/OSR1 sites; the NCC N-terminal SPAK/OSR1 cluster is well established.

### Code and reproducibility

- Module: `src/multiomics/regulator_activity.py`
- Orchestrator: `scripts/regulator_activity/run_regulator_activity.py`
- Tests: `tests/test_regulator_activity.py` (8 tests, offline machinery)
- Curated net: `data/external/kinase_substrate/renal_kinase_substrate_core.tsv`
- Layer A is fully offline and verified. Layer B requires one-time network
  access to fetch decoupler priors; the orchestrator prints the run recipe and
  skips gracefully if priors are unreachable.

<a id="osd462-multiomics-analysis-plan"></a>

> **Source:** `docs/osd462_multiomics_analysis_plan.md` · **Status:** historical

## OSD-462 Multi-Omics Anchor — Analysis Plan

**Status:** plan / pre-registration draft · May 2026
**Backbone:** the existing RRRM-2 pathway / state / mechanism-axis analysis (`run_20260519_000547_2500g`) is *not* re-derived here; it is the fixed input. This plan only adds an independent protein/phosphoprotein anchor.
**Companion docs:** `docs/statistical_assessment_v5.md`, `docs/osd462_data_manifest.md`.

---

### 0. Purpose in one sentence

Test whether the RNA-level matrix-high / DCT-low remodeling signal — especially the DCT/WNK-SPAK/OSR1-NCC transport axis — corresponds to **protein-level and phosphoprotein-level** evidence of renal transporter remodeling in an independent spaceflight kidney cohort (OSD-462 / RR-10), so that the central claim moves from "a co-expression network shifted" to "a transcript-, protein-, and signaling-concordant remodeling phenotype."

---

### 1. Why this is the right move, stated plainly

An RNA co-expression / embedding shift is weak standalone evidence: it moves with cell composition, batch, stress, sampling time, and mean-expression correlation. "WNK/NCC network rewiring" is not a biological claim until it connects to the actual signaling chain:

> WNK kinases → SPAK/OSR1 phosphorylation → NCC (Slc12a3) phosphorylation → Na-Cl reabsorption in the DCT → electrolyte/volume/Ca handling → (clinically) stone-risk context.

RNA-seq can only see transcript abundance. The anchor adds two independent layers: **proteomics** ("do the transport proteins themselves move?") and **phosphoproteomics** ("did signaling *activity* change?"). This does not make "ECM up / DCT down after spaceflight" a surprising discovery — it is not. It converts a weak-inference result into a defensible, falsifiable, mechanistically specific one, and the DCT/WNK/NCC framing supplies the clinical hook (electrolyte handling, stone risk) that justifies publishing a non-surprising result.

---

### 2. What OSD-462 is — and its hard constraints

OSD-462 = NASA **RR-10** kidney multi-omic study. Verified from the local ISA metadata and data files:

| Property | OSD-462 / RR-10 | RRRM-2 / OSD-771 |
|---|---|---|
| Tissue | Left kidney | Kidney |
| Sex | Female | Female |
| Strain | B6129SF2/J (WT) | C57BL/6NTac |
| Age | 14–15 wk at launch (single age) | Young + Old |
| Arms | Single collection arm (terminal, cryo-preserved) | ISS-T + LAR |
| Conditions | Basal, Ground Control, Space Flight, Vivarium | FLT, HGC, VIV, BSL |
| Modalities | RNA-seq (UPX/mRNA/totRNA), TMT proteomics, phosphoproteomics | RNA-seq only |

**Constraint 1 — it validates the ISS-T side only.** OSD-462 has no LAR-type arm and no old animals. It can corroborate the ISS-T matrix-high/DCT-low *flight* signal. It **cannot** validate the LAR attenuation/divergence finding or the age-stratified observation. Be explicit in the manuscript: the multi-omics anchor strengthens the part of the paper that was already strongest, and the LAR section remains RNA-only and underpowered.

**Constraint 2 — cross-study, cross-strain, cross-modality.** No sample-level pooling. The comparison is **direction of effect** (flight − ground), exactly the cosine/contrast-vector logic already used for OSD-513. This is a *recurrence/concordance* test, not a replication in the strict sense.

**Constraint 3 — bulk whole-kidney mass spec.** DCT is a small fraction of kidney mass, so flight effects on DCT proteins are diluted. Mitigated here (see §3) because NCC is unexpectedly well-quantified, but quantification noise will still cap power.

**Constraint 4 — TMT 2-plex batch structure.** Proteomics is two TMT plexes ("Samp1-5", "Samp6-10"), each containing BL/FL/GC channels. Plex must be handled as a batch factor.

---

### 3. Data inventory — what is confirmed present

All paths under `data/external/osdr/OSD-462/`.

**RNA-seq (downloaded):** VST count matrices and OSDR differential-expression tables for UPX / mRNA / totRNA. mRNA VST = 26,966 genes × 42 samples, **ENSMUSG-indexed** → direct join to RRRM-2 (also ENSMUSG). DE table carries `Log2fc_(Ground Control)v(Space Flight)` and the reverse contrast. Sample table conditions: VIV 12, BSL 10, SF 10, GC 10.

**Proteomics (downloaded):** `GLDS-462_proteomics_..._Protein_WorkUp.xlsx`, sheet `protein_quant_2721`, 7,861 proteins. Columns: `Gene Symbol`, `Number of peptides`, per-channel `*_sn sum` (TMT S/N) and `*_sn scaled` (sum-to-100). Sample channels labeled BL / FL / GC across 2 plexes.

**Verified detection of the target machinery** (peptide counts plex1 / plex2):

- DCT/WNK/NCC chain: **Slc12a3 / NCC 34/36** (well quantified), Oxsr1 12/11, Wnk1 8/11, Calb1 39/56, Kcnj10, Pvalb — all present. Marginal: Wnk4 3/2, Stk39/SPAK 3/9, Klhl3 4/0.
- Matrix/ECM: Fn1 52/58, Col1a1 11/12, Fbn1, Mmp2, Dcn, Lum present; Col3a1 marginal (1/2).
- Broad transport controls: Slc12a1, Aqp2, Slc9a3, Atp1a1, Umod, Lrp2 — all present.
- **Clock proteins: only Arntl detected (1/4).** → the clock/circadian-DCT angle gets *no* protein support; it must stay RNA-only and out of the multi-omics claim.

**Phosphoproteomics (downloaded):** `GLDS-462_phosphproteomics_..._Pho_WorkUp_JM.xlsx`. The main sheets are `siteQuant_360` and `siteQuant_360_compositeSite`; Layer 2 keeps the hard checkpoint that abandons the activity claim if NCC and SPAK/OSR1 phosphosites are not quantified.

---

### 4. Pre-registered hypotheses and falsification rules

Registered **before** running, so a null result is interpretable rather than a failure.

**H1 — protein concordance (matrix).** The matrix/ECM gene set shows positive RNA↔protein flight-effect concordance in OSD-462.
*Predicted:* matrix proteins flight-up; concordance with RRRM-2 ISS-T RNA effect exceeds the random-gene-set null. *Falsified if:* matrix proteins show no directional flight effect or concordance is within the null band.

**H2 — protein concordance (DCT/transport).** DCT/WNK/NCC transport proteins shift in the *same direction* as the RNA signal (transcript-down → protein-down).
*Predicted:* Slc12a3/Calb1/Wnk1/Oxsr1 protein flight effect < 0; gene-set concordance exceeds null. *Falsified if:* DCT proteins flat or opposite, or concordance within null.

**H3 — phospho activity (conditional on the phospho file).** The WNK-SPAK/OSR1-NCC phospho-axis shows reduced phosphorylation in flight, consistent with reduced DCT transport *activity*.
*Predicted:* phospho-NCC (Slc12a3 Thr-cluster), phospho-SPAK/OSR1 sites down in flight. *Falsified if:* those phosphosites are quantified and show no decrease — **report this as a negative result; it would mean the RNA/protein abundance change does not extend to signaling activity.**

**H4 — network-candidate translation.** RRRM-2 LIONESS/node2vec top candidate genes are enriched for OSD-462 protein- or phospho-changing genes more than random genes.
*Predicted:* enrichment > null. *Falsified if:* not enriched — **report honestly: the network layer nominated transcripts without independent protein support.**

**Null-result policy:** every hypothesis above has an explicit "falsified if." A null on H3 or H4 is a publishable, informative outcome and will be reported, not buried.

---

### 5. Analysis layers

#### Layer 0 — Harmonization (`scripts/osd462/00_harmonize.py`)

- **ID bridge.** RNA (both cohorts) is ENSMUSG; proteomics is Gene Symbol. Use `data/processed/resources/id_map.tsv` for symbol↔ENSMUSG. Resolve many-to-one collisions explicitly; log unresolved targets.
- **Flight-effect definitions.** OSD-462 RNA flight effect = Space Flight − Ground Control (use the SF-v-GC contrast; keep BSL/VIV only for sensitivity). RRRM-2 reference = the existing ISS-T FLT−GC effect (gene level from `lar_reversal_gene_scatter.tsv`; pathway/mechanism level from the state/mechanism score tables).
- **Proteomics flight effect.** From `*_sn scaled` channels: log2-transform, compute FL−GC **within each plex**, then average the two plex estimates (or fit `protein ~ flight + plex`). Require ≥2 peptides; carry `Number of peptides` as a quality weight. Drop proteins quantified in only one plex from primary tests; keep them in a sensitivity table.
- Output: a tidy `osd462_flight_effects.tsv` with RNA-effect, protein-effect, peptide count, plex coverage per gene.

#### Layer 1 — Protein-level concordance (`scripts/osd462/01_protein_concordance.py`)

- **Targeted gene sets** (reuse the existing curated sets in `config/mechanism_gene_sets.yaml`): `dct_ncc_wnk`, `ecm_matrix`, `tlr4_innate`, `s1p`, plus `broad_transport` as a specificity control.
- For each set, compute (a) mean protein flight effect, (b) Spearman concordance between RRRM-2 ISS-T RNA effect and OSD-462 protein effect across set members, (c) sign-agreement rate.
- **Null model (the core statistic).** For each set of size *k*, draw 10,000 random size-*k* gene sets matched on protein abundance/peptide-count decile; recompute the concordance statistic; the empirical p is the fraction of random sets exceeding observed. This answers "do *these specific* pathways move concordantly more than arbitrary genes," which is the honest version of the test.
- Also report the genome-wide RNA↔protein flight-effect correlation as context — expect r ≈ 0.2–0.4; a modest targeted signal *above* that background is the realistic success criterion, not a high r.
- Figure: ISS-T RNA effect (x) vs OSD-462 protein effect (y) scatter, target sets highlighted, with the null band shaded.

#### Layer 2 — Phosphoprotein activity (`scripts/osd462/02_phospho_axis.py`) — conditional

- **Hard checkpoint first.** On loading the phospho workbook, grep the phosphosite table for Slc12a3, Wnk1, Wnk4, Stk39, Oxsr1, Klhl3. Print a coverage report. **If phospho-NCC and phospho-SPAK/OSR1 sites are absent, stop the activity claim** and report "phosphoproteomics did not quantify the relevant transporter phosphosites; the activity layer is not testable in OSD-462" — this is an acceptable, honest outcome.
- If present: compute FL−GC phospho effect per site (plex-corrected), focused on the WNK-SPAK/OSR1-NCC chain. Report site-level effects with CIs; do not aggregate away the individual sites (phospho-NCC Thr is the readout that matters).
- Cross-layer integration: state whether transcript-down + protein-down + phospho-down co-occur for the DCT axis. Only if all three align may the manuscript say "evidence for reduced NCC transport-pathway activity."

#### Layer 3 — Network-candidate translation check (`scripts/osd462/03_network_translation.py`)

- Take RRRM-2 LIONESS/node2vec top-composite candidates (`gene_axis_priority.tsv`).
- Map to OSD-462 proteins/phosphosites; test whether candidates are enriched among protein- or phospho-changing genes vs a matched random null (same null machinery as Layer 1).
- This is the *only* test that speaks to the network methods. Frame the outcome either way: enrichment = "network layer nominated genes with independent proteomic support"; no enrichment = "network layer did not translate to protein biology." Both are reported.

#### Layer 4 — Same-modality RNA sanity check (`scripts/osd462/04_rna_recurrence.py`)

- Before trusting cross-modality results, confirm OSD-462 **RNA** flight effect recurs the RRRM-2 ISS-T matrix-high/DCT-low direction (pathway-vector cosine + leave-one-pathway-out), exactly as done for OSD-513. If OSD-462 RNA does *not* recur the signal, a protein concordance result would be hard to interpret. This is a gate, run first.

---

### 6. Statistics, null models, multiple testing

- **Primary inference = the abundance-matched random-gene-set null** (Layer 1/3). It is robust to the generically weak RNA↔protein correlation and to gene-set size.
- **Plex** is a batch factor in every proteomics/phospho effect estimate; never pool raw channels across plexes without it.
- **Multiple testing:** BH within an explicitly named family — the 4 targeted gene sets in Layer 1 form one family; phosphosites in Layer 2 another. Do not BH across heterogeneous layers.
- **Peptide-count weighting / filtering:** ≥2 peptides for inclusion; report results with and without a stricter ≥4-peptide filter as sensitivity (Wnk4, Stk39, Klhl3, Col3a1 are marginal and will move under this filter).
- **Effect-size honesty:** report concordance as effect size + null band, not just p. A statistically-significant-but-tiny concordance is reported as such.

---

### 7. Decision table — what each outcome means

| Layer 1 (protein) | Layer 2 (phospho) | Interpretation / claim allowed |
|---|---|---|
| Matrix + DCT concordant | Phospho-axis down | Strongest: transcript+protein+signaling concordant transporter remodeling. |
| Matrix + DCT concordant | Phospho null / not quantified | "Protein-level concordant remodeling; activity not assessable" — still a real upgrade. |
| Matrix concordant, DCT not | — | Matrix story protein-anchored; DCT stays transcript-level — narrow the headline to matrix. |
| Neither concordant | — | Honest null: the RNA signal does not extend to protein; reconsider the whole claim. |

The plan commits to whichever row the data land on.

---

### 8. Claim ceiling — what this can and cannot establish

- **Can:** that the RNA remodeling direction has independent protein (and possibly phospho) support in a second flight cohort; that specific transporter machinery moves; that network-nominated genes do or do not translate.
- **Cannot:** physiology. No histology, no urine/serum electrolytes in scope. Even a perfect three-layer concordance yields a **molecular** claim ("evidence for transporter-pathway remodeling"), not a functional one ("kidney electrolyte handling changed"). Histology and urine/serum chemistry remain explicitly future work.
- **Does not rescue "network rewiring" as a method.** A positive result validates the *biology* (matrix↑/DCT↓); LIONESS/node2vec stay a candidate-prioritization layer (Layer 3 is their only test).

---

### 9. Deliverables

- Scripts: `scripts/osd462/00_harmonize.py` … `04_rna_recurrence.py`.
- Module: `src/multiomics/osd462_anchor.py` (effect estimation, plex correction, matched-null sampler) + `tests/test_osd462_anchor.py`.
- Outputs under `data/results/<run>/osd462_anchor/`: `osd462_flight_effects.tsv`, `protein_concordance_summary.tsv`, `phospho_axis_summary.tsv`, `network_translation.tsv`, `osd462_rna_recurrence.tsv`, `manifest.json` (input SHAs, as in the existing pipeline).
- One figure: a 4-panel multi-omics anchor dashboard (RNA-protein scatter; DCT-axis protein bars; phospho-axis sites; network-translation enrichment).
- A short Methods + Results subsection slotted into the manuscript after the mechanism-score section.

### 10. Risks and mitigations

| Risk | Mitigation |
|---|---|
| Phospho file lacks NCC/SPAK sites | Layer 2 checkpoint; fall back to protein-only, report honestly |
| RNA↔protein concordance weak (expected) | Matched-null test detects *relative* enrichment, not absolute r |
| TMT plex confound | Plex as batch factor everywhere |
| DCT dilution in bulk tissue | NCC well-quantified (34/36 pep); still report peptide-count sensitivity |
| Cross-strain divergence (B6129 vs B6N) | Framed as recurrence, not replication; Layer 4 RNA gate |
| Over-claiming physiology | §8 ceiling fixed in advance |

### 11. Work sequence

1. **Layer 0 + Layer 4** — harmonize, confirm OSD-462 RNA recurs the signal (gate).
2. **Layer 1** — protein concordance + matched null (runnable now with downloaded data).
3. **Layer 2** — phospho axis, once the user's download lands and the checkpoint passes.
4. **Layer 3** — network-candidate translation.
5. Figure + manuscript subsection; update claim hierarchy.

<a id="osd462-data-manifest"></a>

> **Source:** `docs/osd462_data_manifest.md` · **Status:** reference (OSD-462 local data)

## OSD-462 Local Data Manifest

Local data root: `data/external/osdr/OSD-462/`

OSD-462 is the RR-10 kidney multi-omic study that includes RNA-seq, proteomics, and phosphoproteomics assays. For this project, the useful first-pass files are the processed RNA-seq matrices/tables, the processed proteomics workbook, and the ISA metadata that maps samples and assays. Vendor raw mass-spectrometry archives are not required unless we decide to reprocess proteomics from raw `.raw` files.

### Downloaded And Loaded

| File or folder | Status | Use |
| --- | --- | --- |
| `OSD-462_metadata_OSD-462-ISA.zip` | Downloaded | Original ISA metadata bundle from OSDR. |
| `metadata/` | Extracted | Unpacked ISA investigation, study, RNA-seq, proteomics, and phosphoproteomics assay metadata. |
| `GLDS-462_rna_seq_SampleTable_UPX_GLbulkRNAseq.csv` | Downloaded | UPX RNA-seq sample-condition mapping. |
| `GLDS-462_rna_seq_SampleTable_mRNA_GLbulkRNAseq.csv` | Downloaded | mRNA RNA-seq sample-condition mapping. |
| `GLDS-462_rna_seq_SampleTable_totRNA_GLbulkRNAseq.csv` | Downloaded | total RNA-seq sample-condition mapping. |
| `GLDS-462_rna_seq_VST_Counts_UPX_GLbulkRNAseq.csv` | Downloaded | Variance-stabilized UPX expression matrix for PCA, correlation, enrichment scoring, and network-style analyses. |
| `GLDS-462_rna_seq_VST_Counts_mRNA_GLbulkRNAseq.csv` | Downloaded | Variance-stabilized mRNA expression matrix; likely the primary transcriptome table for comparison to proteomics. |
| `GLDS-462_rna_seq_VST_Counts_totRNA_GLbulkRNAseq.csv` | Downloaded | Variance-stabilized total RNA expression matrix. |
| `GLDS-462_rna_seq_RSEM_Unnormalized_Counts_UPX_GLbulkRNAseq.csv` | Downloaded | Raw-ish UPX gene count matrix for re-running differential expression if needed. |
| `GLDS-462_rna_seq_RSEM_Unnormalized_Counts_mRNA_GLbulkRNAseq.csv` | Downloaded | Raw-ish mRNA gene count matrix for re-running differential expression if needed. |
| `GLDS-462_rna_seq_RSEM_Unnormalized_Counts_totRNA_GLbulkRNAseq.csv` | Downloaded | Raw-ish total RNA gene count matrix for re-running differential expression if needed. |
| `GLDS-462_rna_seq_differential_expression_UPX_GLbulkRNAseq.csv` | Downloaded | OSDR-provided UPX differential-expression results. |
| `GLDS-462_rna_seq_differential_expression_mRNA_GLbulkRNAseq.csv` | Downloaded | OSDR-provided mRNA differential-expression results. |
| `GLDS-462_rna_seq_differential_expression_totRNA_GLbulkRNAseq.csv` | Downloaded | OSDR-provided total-RNA differential-expression results. |
| `GLDS-462_rna_seq_contrasts_UPX_GLbulkRNAseq.csv` | Downloaded | UPX contrast definitions. |
| `GLDS-462_rna_seq_contrasts_mRNA_GLbulkRNAseq.csv` | Downloaded | mRNA contrast definitions. |
| `GLDS-462_rna_seq_contrasts_totRNA_GLbulkRNAseq.csv` | Downloaded | total-RNA contrast definitions. |
| `GLDS-462_proteomics_2021-12-31_tc884-885_Protein_WorkUp.xlsx` | Downloaded | Processed TMT proteomics workbook. Main sheet `protein_quant_2721` has 7,862 protein rows and 66 columns; peptide-level sheets are also included. |
| `GLDS-462_phosphproteomics_2021-12-31_tc882-883_Pho_WorkUp_JM.xlsx` | Downloaded | Processed phosphoproteomics workbook. Main sheets include `siteQuant_360` with 17,251 phosphosite rows and `siteQuant_360_compositeSite` with 3,957 composite-site rows. |
| `GLDS-462_proteomics_proteomics-plex1.tar.gz` | Downloaded but not needed for first pass | Raw vendor mass-spec archive containing `.raw` files. Keep only if we plan to reprocess proteomics from raw files. |

### Still Pending

No additional processed table is currently required for the first-pass RNA/protein/phosphoprotein analysis.

The other missing proteomics/phosphoproteomics archives are large raw-data tarballs. They are not needed unless we deliberately choose to redo the mass-spec processing from vendor `.raw` files.

### First-Pass Analysis Intent

1. Use `GLDS-462_rna_seq_VST_Counts_mRNA_GLbulkRNAseq.csv` with `GLDS-462_rna_seq_SampleTable_mRNA_GLbulkRNAseq.csv` for expression-level signatures.
2. Use `GLDS-462_rna_seq_differential_expression_mRNA_GLbulkRNAseq.csv` for OSDR-provided flight, ground, basal, and vivarium contrasts.
3. Use `GLDS-462_proteomics_2021-12-31_tc884-885_Protein_WorkUp.xlsx`, especially `protein_quant_2721`, for protein-level validation of transcript-level signals.
4. Use `GLDS-462_phosphproteomics_2021-12-31_tc882-883_Pho_WorkUp_JM.xlsx`, especially `siteQuant_360` and `siteQuant_360_compositeSite`, to check whether candidate transporter/signaling changes are visible at the phosphorylation layer.
5. Treat raw mass-spec tarballs as optional archival inputs, not as required inputs for the first analysis pass.

### Sources

- OSDR study page: https://osdr.nasa.gov/bio/repo/data/studies/OSD-462
- OSDR download endpoint pattern: `https://osdr.nasa.gov/geode-py/ws/studies/OSD-462/download?source=datamanager&file=<filename>`

<a id="mechanism-experiment-design"></a>

> **Source:** `docs/mechanism_experiment_design.md` · **Status:** historical

## Resolving the upstream driver of spaceflight WNK–SPAK–NCC dephosphorylation

**Purpose.** A pre-registered, data-grounded experimental design to move from the v11 *constraint* result ("the transporter lesion sits at regulatory phosphorylation, but public data cannot identify the upstream cause") to a *mechanism*. Two experiments, sequenced cheapest-to-definitive. Intended as a grant-aim / protocol skeleton, not a claim of results.

---

### 1. The question, sharpened

Observed endpoint (OSD-462/RR-10, whole kidney): the NCC activating phosphocluster and SPAK's activation-loop site are suppressed in flight while protein abundance is flat. Two forks must be resolved, in order:

- **Fork A — regulation vs remodeling.** Is phosphorylation lower *per DCT cell* (active regulation), or does whole-kidney signal fall because DCT cells are lost/dedifferentiated (composition)? Whole-kidney data cannot separate these.
- **Fork B — which driver (if regulation).** (i) ionic/osmotic suppression of WNK kinase activity (WNKs are Cl⁻-inhibited); (ii) phosphatase activation (PP1/PP4 on NCC/SPAK); (iii) enhanced WNK turnover (KLHL3/CUL3); (iv) hormonal/volume signaling (aldosterone/SGK1).

### 2. What OSD-462 already fixes — and what it is blind to

This is the design's anchor. Direct readout of the cascade in the existing data:

| Cascade node | Site (OSD-462) | Flight effect (log₂) | q | Interpretation |
|---|---|---|---|---|
| NCC activating cluster | Slc12a3 pS65 | −0.79 | 8.8×10⁻⁵ | output suppressed |
| NCC activating cluster | Slc12a3 p65;68 | −1.56 | 4.7×10⁻⁵ | output suppressed |
| NCC activating cluster | Slc12a3 p89 | −0.93 | 8.5×10⁻⁴ | output suppressed |
| SPAK activation loop | Stk39 pS383 | −0.79 | 2.0×10⁻³ | mid-cascade input suppressed |
| SPAK S-motif | Stk39 pS366 | −0.52 | 3.0×10⁻⁴ | mid-cascade suppressed |

**The blind spots (these define the experiment's required new readouts):**

- **WNK1/WNK4 kinase-activation autophosphorylation** — the Cl⁻-sensor output that says whether WNK *activity* is actually down — is **not quantified** (the measured WNK1/WNK4 sites are C-terminal/regulatory, not the activation loop).
- **OSR1 activation loop** — 1 site, flat; effectively uncovered.
- **Phosphatases / turnover** — Ppp4c 0 sites, Klhl3 0 sites, Cul3 1 site; the phosphatase-activation and WNK-degradation hypotheses are untestable in this data.

**So the crux is precise:** the data shows the cascade is down at SPAK and NCC, but cannot say whether that is because **WNK activity fell** (ionic/turnover, *upstream*) or because **NCC/SPAK are being actively dephosphorylated** at normal WNK activity (phosphatase, *downstream*). Every experiment below is built to read exactly those missing nodes.

---

### 3. Experiment A — mpkDCT ionic-perturbation cascade readout (cell-intrinsic, cheap, first)

**Rationale.** Isolates Fork B(i) from remodeling entirely: a pure DCT-lineage cell line (mpkDCT; the same line behind PXD001729) lets you impose the candidate spaceflight cell state and read the whole cascade with no composition confound.

**Conditions (factorial):** (1) simulated microgravity / fluid-shift (clinostat or RWV bioreactor) vs static; crossed with (2) ionic perturbation along the Cl⁻/K⁺ axis (low-Cl⁻ → WNK-active control; high-Cl⁻/raised [K⁺] → predicted WNK-inhibiting); plus (3) a phosphatase-inhibitor arm (calyculin A / tautomycetin) to test whether dephosphorylation is phosphatase-driven.

**Readouts (targeted phospho-MS or phos-specific WB), in cascade order — including the OSD-462 blind spots:**
1. **WNK1/WNK4 activation-loop autophosphorylation** (the missing chloride-sensor readout) — *primary discriminator.*
2. **SPAK pS383 / OSR1 pS325** (T-loop) — activation of the middle.
3. **NCC pT53/pS65/pS68** — the endpoint; must recapitulate the flight pattern as the assay's positive anchor.
4. PP1/PP4 activity (phosphatase assay) in the inhibitor arm.

**Predicted patterns (the discriminating logic):**
- *Ionic/osmotic WNK suppression (hypothesis i):* high-Cl⁻/K⁺ → **WNK autophospho ↓ → SPAK pS383 ↓ → NCC ↓**, top-down. Phosphatase inhibitor does *not* rescue.
- *Phosphatase activation (hypothesis ii):* **WNK autophospho normal, SPAK/NCC ↓**, and phosphatase inhibitor **rescues** NCC/SPAK phosphorylation.
- *Neither reproduces flight in vitro:* points to a tissue-level/composition driver → go to Experiment B as primary.

**Controls/anchor:** dDAVP arm (ties to PXD001729); confirm the low-Cl⁻ condition gives the canonical WNK-active NCC pattern; require the flight-mimicking arm to reproduce the OSD-462 NCC pS65/p65;68 suppression before any mechanism is claimed.

---

### 4. Experiment B — per-cell localization (settles Fork A; needs tissue)

**Rationale.** Resolves regulation vs remodeling, which Experiment A cannot (cell line has no remodeling). Requires flight or hindlimb-unloaded analog kidney.

**Approach:** sorted/enriched DCT cells (e.g., NCC⁺ or parvalbumin-DCT) → targeted phospho-MS, **and/or** spatial phosphoproteomics / spatial transcriptomics + multiplex phospho-IF on sections, paired with snRNA-seq to quantify DCT fraction and state.

**Pivotal readout:** **NCC phospho *per DCT cell*.** If still ↓ after normalizing to DCT cell fraction → active regulation (proceed on Experiment A's mechanism). If whole-tissue ↓ but per-cell normal → composition/remodeling, and the "transporter suppression" reframes as cell loss. This is also the spatial prediction already stated in the v11 manuscript (DCT-adjacent vs DCT-marker-high spots).

---

### 5. Decision matrix

| Per-cell NCC phospho (Exp B) | WNK autophospho (Exp A) | Phosphatase-inhibitor rescue (Exp A) | Implicated driver |
|---|---|---|---|
| ↓ (regulation) | ↓ | no | **Ionic/osmotic WNK suppression** |
| ↓ (regulation) | normal | yes | **Phosphatase activation** |
| ↓ (regulation) | normal | no | Trafficking / WNK turnover → ubiquitinomics (TUBE) follow-up |
| normal per cell | — | — | **Remodeling / DCT cell loss**, not active suppression |

Add: matched plasma/urine electrolytes, [K⁺], aldosterone, and volume status in the Exp-B animals — the physiology the public data entirely lacks — to constrain ionic vs hormonal inputs.

---

### 6. Sequence & feasibility

1. **Exp A (mpkDCT)** — weeks–months, standard cell + phospho-MS budget; nominates the mechanism and is publishable on its own as the cell-intrinsic test.
2. **Hindlimb-unloading analog** — adds in-vivo regulation + rescue genetics/pharmacology at moderate cost without a flight slot.
3. **Exp B targeted add-on to the next rodent flight (RR-X)** — the definitive in-vivo confirmation; expensive, slot-limited, so it should ride an existing mission with the readout list above pre-specified.

**Bottom line:** Experiment A is the highest-value first move — it directly reads the one node (WNK activation-loop autophosphorylation) that the public data is blind to and that separates "WNK is off" from "something is dephosphorylating NCC." That single readout is the hinge of the whole mechanism question.

<a id="v11-execution-research-plan"></a>

> **Source:** `docs/v11_execution_research_plan.md` · **Status:** historical; hashed as a manifest input by the v11-core code

## V11 Execution Research Plan

Status: execution plan / pre-registration draft

Date: May 2026

Source: `/Users/ibrahimshahid/Downloads/spaceflight_kidney_v11_research_plan.pdf`

Working title: DCT1-anchored phospho-regulatory suppression in spaceflight kidney

Core framing: v11 should move the project from a cross-omic context map toward a
DCT1-anchored, phosphoproteome-informed, mediation-specified mechanistic
hypothesis. It must not claim causal proof, DCT-isolated spaceflight
phosphoproteomics, or new discovery of NCC dephosphorylation.

### 1. Purpose

v10 is a rigorous context-mapping study around an established phenotype. It shows
that a recurrent matrix-high / DCT-low RNA state surrounds the established
spaceflight NCC/SPAK phosphorylation lesion, that the RNA state does not carry
through as protein abundance, and that the transporter lesion resolves at the
phospho-activity layer.

The v11 goal is to answer the question v10 leaves open:

Can the established transporter lesion be refined into a DCT1/NCC-centered
phospho-regulatory phenotype, and can the relationship between the kidney-wide
remodeling state and NCC/SPAK phospho-suppression be formally specified?

Every v11 analysis must target one of two gaps:

1. Causal structure: is remodeling statistically upstream of, downstream of, or
   parallel to transporter deactivation?
2. Functional consequence / biological specificity: is the transporter lesion
   DCT1/NCC-centered rather than generic whole-kidney phospho noise?

### 2. Three-hypothesis architecture

#### H1: Spaceflight induces a recurrent kidney-wide remodeling state

Status: already established in v10. Preserve, do not inflate.

Existing evidence:

- RRRM-2 ISS-T, OSD-513, and OSD-462 RNA recur along a matrix-high / DCT-low
  direction.
- OSD-462 RNA vs RRRM-2 ISS-T pathway-vector cosine is 0.87 with 95% CI
  approximately 0.65 to 0.90.
- OSD-462 protein abundance does not match the RNA remodeling direction.
- The measurable transporter lesion appears at the NCC/SPAK/WNK
  phospho-activity layer.

V11 addition:

- Situate the endothelial/stromal component as a composition axis of the DCT-low
  signal.
- Optionally project the RNA remodeling state onto an external IRI spatial atlas,
  but only as a spatial reference, not as spaceflight spatial evidence.

Claim label:

- Supported / established / reproduced.
- Spatially referenced only if optional Step 7 is completed.

#### H2: The transporter lesion is DCT1/NCC-centered

Status: primary v11 upgrade.

Core logic:

1. GSE228367 provides a native DCT RNA reference with control DCT1 and DCT2
   nuclei.
2. PXD001729 provides a cultured DCT-lineage phosphoproteomic reference under
   dDAVP/vasopressin stimulation.
3. OSD-462 provides the actual whole-kidney spaceflight phosphoproteomic anchor.

Main test:

For each OSD-462 phosphosite, assign a DCT1 enrichment score from the GSE228367
DCT1 vs DCT2 reference. Test whether OSD-462 flight-suppressed phosphosites are
enriched in DCT1-high parent genes.

Important wording:

- Say "DCT1-prioritized", "DCT1-informed", or "DCT1-centered at the reference
  prior level".
- Do not say "DCT1-isolated" or "DCT1-proven".

Claim label if positive:

- DCT1-localized at RNA reference level.
- DCT-lineage plausible at phospho reference level.
- Spaceflight-suppressed at whole-kidney phospho level.
- DCT specificity is inferred, not directly measured.

Claim label if null:

- DCT1 specificity not supported.
- Report null honestly and do not tune thresholds to rescue H2.

#### H3: Remodeling state and transporter lesion are formally related

Status: hypothesis specification, not mechanistic proof.

Question:

Does the endothelial/stromal remodeling state statistically mediate the relation
between flight and NCC regulatory phosphorylation, or are remodeling and NCC
phospho-suppression better treated as parallel flight responses?

What the model can deliver:

- Posterior estimate of an indirect path through endothelial/stromal state.
- Wide credible intervals expected at n=20.
- Directional probability for the indirect path.
- Power / sample-size estimate for a future experiment.

What it cannot deliver:

- Causal proof.
- Time ordering.
- Separation of true biological mediation from bulk tissue composition dilution.
- DCT cell-autonomous phospho suppression.

Claim label:

- "Mediation-specified" or "causal structure bounded".
- Avoid "mediation-tested" in title or abstract unless wording clearly says the
  test is underpowered and observational.

### 3. Dataset inventory and local paths

#### Existing v10 datasets

| Dataset | Role | Local status |
| --- | --- | --- |
| OSD-771 / RRRM-2 | discovery and factorial bridge | existing pipeline outputs |
| OSD-513 | independent RNA recurrence cohort | existing local data |
| OSD-253 | strain / TLR4 context cohort | existing local data |
| OSD-462 / RR-10 | matched RNA, proteome, phosphoproteome anchor | existing local data |
| Tabula Muris Senis kidney | external aging reference | existing local data |

#### New v11 datasets

| Dataset | Role | Local path | Status |
| --- | --- | --- | --- |
| GSE228367 | DCT1/DCT2 RNA reference | `data/external/dct_reference/GSE228367/` | DCT1 and DCT2 control RDS files downloaded |
| PXD001729 | mpkDCT dDAVP phosphoproteomics reference | `data/external/phosphoproteomics/PXD001729/` | supplementary PDF and Tables S2-S6 downloaded |
| GSE269719 / GSE269622 | optional spatial IRI reference | `data/external/spatial_reference/GSE269719_GSE269622/` | placeholder only; raw archives not downloaded |

Critical framing rule:

GSE228367 and PXD001729 are reference scaffolds, not spaceflight evidence. Every
sentence using these datasets should say "in the DCT reference dataset" or "in
DCT-lineage cells" rather than implying direct spaceflight DCT measurement.

### 4. Pre-registration and run discipline

Before running new v11 analyses:

1. Treat this file as the pre-registration draft.
2. Freeze analysis definitions for H1, H2, and H3.
3. Compute and record a SHA-256 checksum of this plan in the first v11 run
   manifest.
4. Use one v11 run root:

   `data/results/run_YYYYMMDD_v11_dct1_phospho_mediation/`

5. Every output table must include a manifest with:

   - input file paths
   - input SHA-256 hashes where feasible
   - package versions
   - filtering thresholds
   - random seeds
   - analysis date

Do not inspect H2 results and then change thresholds. Threshold changes after
inspection must be labeled exploratory sensitivity analyses.

### 5. Step 0: baseline lock from v10

Purpose:

Fix the v10 quantities that v11 uses as inputs. Do not re-derive the v10
biological story while implementing H2/H3.

Inputs:

- OSD-462 phosphosite flight effects from the existing OSD-462 anchor run.
- OSD-462 protein effects from the existing OSD-462 anchor run.
- OSD-462 per-animal NCC regulatory phosphorylation score from phenotype anchor.
- OSD-462 per-animal compartment scores from cell-type marker panels.
- Existing RRRM-2 / OSD-513 / OSD-462 pathway-vector recurrence outputs.

Checks:

- OSD-462 RNA recurrence gate remains PASS.
- Protein concordance remains null for matrix and DCT gene sets.
- NCC regulatory phosphosites remain specifically suppressed while total NCC is
  flat.
- KSEA WNK and SPAK/OSR1 positive control remains inferred activity down.

Outputs:

- `v11_baseline_lock_summary.tsv`
- `v11_baseline_input_manifest.json`

### 6. Step 1: verify downloaded external datasets

#### Step 1a: GSE228367 verification

Local inputs:

- `data/external/dct_reference/GSE228367/GSE228367_CONTROL_DCT1.rds.gz`
- `data/external/dct_reference/GSE228367/GSE228367_CONTROL_DCT2.rds.gz`

Already completed:

- Downloaded DCT1 and DCT2 control RDS files.
- Verified gzip integrity.
- Recorded SHA-256 hashes in `SHA256SUMS`.

Required before analysis:

1. Load both objects in R.
2. Identify object class: Seurat, SingleCellExperiment, or another R object.
3. Extract expression matrix and metadata.
4. Confirm baseline/control condition is normal potassium or equivalent control.
5. Confirm DCT1 markers are high in DCT1 object:

   - Slc12a3
   - Pvalb
   - Trpm6
   - Klhl3

6. Confirm DCT2 / connecting-transition markers are relatively higher in DCT2
   where expected:

   - Scnn1a
   - Trpv5
   - Calb1, noting that Calb1 may be mixed and should not be forced.

7. Record the number of cells/nuclei, animals/replicates if available, and
   metadata fields.

Important statistical rule:

If biological replicate or animal IDs exist, DCT1 vs DCT2 differential analysis
should be pseudobulked by replicate. Do not treat 25,000 cells as 25,000
independent biological samples. If replicate metadata are missing or unusable,
cell-level marker analysis may be used only as a reference-prior construction
with an explicit pseudoreplication caveat.

Outputs:

- `gse228367_object_inventory.tsv`
- `gse228367_marker_qc.tsv`
- `gse228367_load_manifest.json`

#### Step 1b: PXD001729 verification

Local inputs:

- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM1_ESM.pdf`
- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM2_ESM.xls`
- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM3_ESM.xls`
- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM4_ESM.xls`
- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM5_ESM.xls`
- `data/external/phosphoproteomics/PXD001729/41598_2015_BFsrep12829_MOESM6_ESM.xls`

Required before analysis:

1. Identify which sheet/table contains quantified phosphosites and dDAVP effect
   sizes.
2. Extract:

   - gene symbol
   - phosphosite residue
   - phosphopeptide / localization information
   - dDAVP vs vehicle log2 fold change or equivalent effect
   - p value or significance label
   - site localization confidence where available

3. Confirm whether these target genes/sites appear:

   - Slc12a3 / NCC
   - Stk39 / SPAK
   - Oxsr1 / OSR1
   - Wnk1
   - Wnk4
   - Klhl3
   - Cul3
   - Nedd4l
   - Sgk1

4. Record the count of total phosphosites and the count of dDAVP-altered sites.

Outputs:

- `pxd001729_table_inventory.tsv`
- `pxd001729_phosphosite_effects.tsv`
- `pxd001729_target_site_coverage.tsv`
- `pxd001729_load_manifest.json`

### 7. Step 2: build DCT1/DCT2 reference prior from GSE228367

#### Step 2a: DCT1 vs DCT2 differential program

Inputs:

- Verified GSE228367 control DCT1 expression object.
- Verified GSE228367 control DCT2 expression object.

Preferred analysis:

1. Normalize expression consistently across DCT1 and DCT2 objects.
2. If replicate metadata exist, create pseudobulk profiles per replicate and
   subtype.
3. Fit DCT1 vs DCT2 differential expression.
4. Export continuous effect sizes and uncertainty:

   - log2 mean DCT1 / mean DCT2
   - standard error if model supports it
   - test statistic
   - p value
   - FDR
   - mean expression in DCT1
   - mean expression in DCT2
   - detection fraction in DCT1
   - detection fraction in DCT2

Fallback analysis:

If pseudobulk is impossible, compute a cell-level marker table and label it as a
reference-prior marker analysis rather than a biological replicate-level DE test.

Core gene-set definitions:

- DCT1 core: log2FC > 1, FDR < 0.05, detected in a meaningful fraction of DCT1
  nuclei.
- DCT2 core: log2FC < -1, FDR < 0.05, detected in a meaningful fraction of DCT2
  nuclei.
- DCT shared: expressed in both DCT1 and DCT2 without strong subtype bias.
- Unresolved: low expression, unmapped, or inconsistent.

Marker sanity checks:

- Slc12a3, Pvalb, Trpm6, and Klhl3 should be DCT1-high or at least compatible
  with DCT1 identity.
- Scnn1a and Trpv5 should lean DCT2/late-DCT where present.
- Calb1 should be treated empirically; do not force it into DCT1 or DCT2.

Outputs:

- `gse228367_dct1_vs_dct2_de.tsv`
- `gse228367_dct1_core_genes.tsv`
- `gse228367_dct2_core_genes.tsv`
- `gse228367_dct_shared_genes.tsv`
- `gse228367_dct_prior_summary.json`

#### Step 2b: build DCT1 enrichment prior for OSD-462 proteins and phosphosites

Inputs:

- `gse228367_dct1_vs_dct2_de.tsv`
- OSD-462 protein table from existing anchor run.
- OSD-462 phosphosite table from existing anchor run.
- Project gene symbol / Ensembl mapping resources.

For each OSD-462 protein, assign:

- DCT1 enrichment score
- DCT1 core membership
- DCT2 core membership
- DCT shared membership
- DCT unresolved / unmapped
- mean DCT expression where available
- mapping confidence

For each OSD-462 phosphosite, assign:

- parent gene
- phosphosite identifier
- DCT1 enrichment score of parent gene
- DCT1 / DCT2 / shared class
- OSD-462 flight effect
- OSD-462 p value and FDR
- site role where known: NCC regulatory, NCC non-regulatory, SPAK/WNK pathway,
  other

Coverage checks:

- Fraction of OSD-462 proteins with DCT prior annotation.
- Fraction of OSD-462 phosphosites with DCT prior annotation.
- Coverage of Slc12a3, Stk39, Oxsr1, Wnk1, Wnk4, Klhl3, Cul3, Nedd4l, and Sgk1.

Outputs:

- `osd462_protein_dct1_prior.tsv`
- `osd462_phosphosite_dct1_prior.tsv`
- `osd462_dct1_prior_coverage.tsv`
- `dct1_enrichment_prior_v1.tsv`

### 8. Step 3: H2 main DCT1 enrichment test

Question:

Are OSD-462 spaceflight-suppressed phosphosites enriched in DCT1-high parent
genes?

Primary definition:

- Suppressed phosphosite = OSD-462 flight effect < 0 and phosphosite p < 0.05.
- Background = all quantified OSD-462 phosphosites with mapped parent genes and
  available DCT1 prior.

Primary tests:

1. Fisher exact test:

   - rows: suppressed vs not suppressed
   - columns: DCT1 core vs not DCT1 core

2. Mann-Whitney test:

   - compare continuous DCT1 enrichment scores for suppressed vs not suppressed
     phosphosites.

3. Matched-null sensitivity:

   - random phosphosite sets matched on parent protein abundance, phosphosite
     quantification coverage, and parent-gene expression where possible.

Specificity controls:

1. Repeat for DCT2 core membership.
2. Repeat for DCT shared membership.
3. Repeat excluding anchor genes:

   - Slc12a3
   - Stk39
   - Oxsr1
   - Wnk1
   - Wnk4

4. Repeat excluding all NCC phosphosites.
5. Repeat with stricter suppressed definition:

   - flight effect < 0 and FDR < 0.1

Falsification rule:

If DCT1 enrichment of suppressed phosphosites is not above null at FDR <= 0.1,
the DCT1-specificity claim is not supported. Do not tune thresholds to force a
positive result.

Claim labels:

| Result | Label |
| --- | --- |
| DCT1 enriched, DCT2 not enriched, sensitivity survives anchor-gene exclusion | DCT1-prioritized phospho suppression supported |
| DCT1 enriched only before anchor-gene exclusion | DCT1-prioritized anchor genes, broader DCT1 enrichment not established |
| DCT1 and DCT2 both enriched | DCT/DCT-shared phospho suppression, not subtype-specific |
| No enrichment | DCT1 specificity not supported |

Outputs:

- `h2_dct1_phosphosite_enrichment_summary.tsv`
- `h2_dct1_phosphosite_enrichment_background.tsv`
- `h2_dct1_sensitivity_summary.tsv`
- `h2_dct1_enrichment_verdict.json`

### 9. Step 4: PXD001729 dDAVP anti-alignment test

Question:

Does the OSD-462 spaceflight phosphosite direction oppose a DCT-lineage
vasopressin/dDAVP activation direction?

#### Step 4a: build PXD001729 dDAVP direction vector

Inputs:

- `pxd001729_phosphosite_effects.tsv`

Procedure:

1. Standardize phosphosite identifiers to gene + residue.
2. Build dDAVP vs vehicle effect vector.
3. Flag dDAVP-altered sites where significance is available.
4. Restrict a targeted DCT transport/signaling subset:

   - Slc12a3
   - Stk39
   - Oxsr1
   - Wnk1
   - Wnk4
   - Klhl3
   - Cul3
   - Nedd4l
   - Sgk1
   - Kcnj10
   - Kcnj16
   - Trpm6
   - Pvalb
   - Calb1

Outputs:

- `pxd001729_ddavp_direction.tsv`
- `pxd001729_dct_target_direction.tsv`

#### Step 4b: map PXD001729 to OSD-462

Inputs:

- `pxd001729_ddavp_direction.tsv`
- OSD-462 phosphosite effects.

Procedure:

1. Map shared phosphosites by gene + residue.
2. Record all unmapped target sites.
3. Check whether NCC/SPAK/WNK sites are shared.
4. Do not force site matches across ambiguous isoforms without recording
   uncertainty.

Outputs:

- `pxd001729_osd462_shared_phosphosites.tsv`
- `pxd001729_osd462_mapping_failures.tsv`

#### Step 4c: anti-alignment statistic

Primary statistic:

- Cosine similarity between dDAVP effect vector and OSD-462 flight effect vector
  over shared phosphosites.

Uncertainty:

- Bootstrap shared phosphosites with replacement, 1000 or more draws.

Interpretation:

| Result | Label |
| --- | --- |
| cosine < 0, CI excludes 0 | anti-aligned with DCT activation direction |
| cosine < 0, CI crosses 0 | suggestive anti-alignment, underpowered |
| cosine approximately 0 | no directional relationship |
| cosine > 0 | not consistent with suppression of dDAVP activation direction |

Important caveat:

PXD001729 is an mpkDCT cell-line dDAVP stimulus. It is a biological plausibility
reference, not validation of spaceflight DCT behavior.

Outputs:

- `h2_pxd001729_ddavp_antialignment_summary.tsv`
- `h2_pxd001729_ddavp_antialignment_bootstrap.tsv`
- `h2_pxd001729_ddavp_antialignment_verdict.json`

### 10. Step 5: KLHL3 / CUL3 exploratory mechanism check

Question:

Can existing data distinguish KLHL3/CUL3-driven WNK turnover from ionic/osmotic
suppression of WNK activity?

Answer expected:

Probably not definitively. Public data lack ubiquitinomics. This is exploratory.

Checks:

1. In OSD-462, inspect:

   - Klhl3 RNA effect
   - Cul3 RNA effect
   - KLHL3 protein effect if quantified
   - CUL3 protein effect if quantified
   - KLHL3 phosphosites if quantified
   - WNK1 / WNK4 total protein effects

2. In PXD001729, inspect:

   - KLHL3 phosphosites
   - CUL3 phosphosites
   - WNK1 / WNK4 phosphosites

3. Specifically check whether KLHL3 Ser433 or any known WNK-regulatory KLHL3
   site is present.

Interpretation:

- If KLHL3 regulatory phosphorylation increases and WNK protein decreases, this
  is consistent with WNK turnover but not proof.
- If WNK protein is flat and WNK/SPAK/NCC phospho is down, ionic/osmotic or
  kinase-activity suppression remains plausible.
- If sites are absent, report not testable.

Outputs:

- `h2_klhl3_cul3_site_coverage.tsv`
- `h2_klhl3_cul3_effects.tsv`
- `h2_klhl3_cul3_interpretation.md`

Claim label:

- Exploratory candidate observation only.
- No mechanism claim without ubiquitinomics or perturbation.

### 11. Step 6: Bayesian mediation / causal-structure specification

Do not run this step until the H2 DCT1 prior is complete.

Question:

Are the OSD-462 data more consistent with partial mediation through an
endothelial/stromal remodeling state, or with parallel flight responses?

Data:

- n=20 matched OSD-462 flight and ground animals.
- X = flight status.
- Y = per-animal NCC regulatory phosphorylation activity score.
- Candidate mediator M = one per model.

Candidate mediators:

1. Endothelial compartment score.
2. Stromal/fibroblast compartment score.
3. DCT identity score as a composition-control mediator.
4. Matrix/endothelial composite score.
5. DCT1-prior-weighted remodeling score if Step 2 supports construction.

Model form:

Mediator model:

`M_i = alpha_m + a * X_i + error_m`

Outcome model:

`Y_i = alpha_y + c_prime * X_i + b * M_i + error_y`

Indirect effect:

`a * b`

Direct effect:

`c_prime`

Total effect:

`c_prime + a * b`

Implementation:

- Preferred: Bayesian SEM in `brms` or `blavaan`.
- Acceptable fallback: Bayesian linear models with posterior draws of a and b,
  then draw-wise multiplication for the indirect effect.
- Standardize X, M, and Y where appropriate so path coefficients are comparable.
- Priors:

  - Normal(0, 1) for standardized path coefficients.
  - Half-Normal(0, 0.5) for residual SDs.

- 4 chains.
- 4000 iterations.
- 2000 warmup.
- Rhat < 1.01.

Report:

- posterior median of a, b, c_prime, and a*b
- 95% credible interval
- P(indirect effect < 0) or the pre-registered directional probability
- posterior predictive checks
- sensitivity to mediator choice

Decision table:

| Posterior result | Label | Do not say |
| --- | --- | --- |
| indirect effect < 0 and CI excludes 0 | consistent with mediation | demonstrates mediation |
| indirect effect < 0 and CI includes 0 | suggestive of mediation, underpowered | supports mediation |
| indirect effect approximately 0 | parallel responses cannot be ruled out | mediation absent |
| indirect effect > 0 | inconsistent with mediation hypothesis | hide or soften |

Power / future-n deliverable:

Use posterior simulations to estimate the sample size required to detect the
observed indirect effect with 80% power under a future matched design.

Outputs:

- `h3_mediation_input_scores.tsv`
- `h3_mediation_model_summary.tsv`
- `h3_mediation_posterior_draws.tsv.gz`
- `h3_mediation_power_simulation.tsv`
- `h3_mediation_verdict.json`

### 12. Step 7: optional spatial reference projection

Do this only after H2 and H3 core analyses are complete.

Sources:

- GSE269719: Xenium mouse kidney IRI/repair spatial reference.
- GSE269622: Visium mouse kidney IRI/repair spatial reference.

Local status:

- Not downloaded in the core setup because raw archives are large and the
  analysis is optional.

Purpose:

Use an IRI spatial atlas as a reference to ask which injury/repair spatial niche
the spaceflight bulk RNA vector most resembles.

Procedure:

1. Download processed annotations only if available. Avoid raw FASTQ unless
   absolutely required.
2. Extract cell types / niches:

   - DCT
   - endothelial
   - fibroblast / stromal
   - macrophage / immune
   - injured tubular
   - peri-tubular interstitial

3. Compute pathway or gene-set signatures for the existing 11-pathway panel.
4. Compare RRRM-2 ISS-T and OSD-462 RNA flight vectors against spatial niche
   signatures by cosine similarity.
5. Identify best matching timepoint and niche.

Claim label:

- Spatial reference projection.
- Not spaceflight spatial transcriptomics.
- Not evidence that a spatial niche exists in RR-10 unless actual sections are
  profiled.

Outputs:

- `spatial_reference_dataset_inventory.tsv`
- `spatial_reference_pathway_signatures.tsv`
- `spatial_reference_projection_summary.tsv`
- `spatial_reference_projection_verdict.json`

### 13. Integrated v11 claim ladder

| Layer | Dataset | Claim | Confidence label |
| --- | --- | --- | --- |
| RNA context recurrence | RRRM-2, OSD-513, OSD-462 | matrix-high / DCT-low state recurs | established |
| Protein abundance | OSD-462 | matrix and DCT RNA signals do not propagate as protein abundance | established negative |
| Phospho-regulatory suppression | OSD-462 | NCC regulatory cluster and SPAK/WNK activity are down | established / reproduced from Siew et al. |
| DCT1 subtype prior | GSE228367 -> OSD-462 | suppressed phosphosites are DCT1-prioritized if H2 passes | new falsifiable reference-prior result |
| DCT phospho reference | PXD001729 -> OSD-462 | spaceflight direction anti-aligns with dDAVP activation if Step 4 passes | cell-line plausibility reference |
| Composition / compartment | marker panels + DCT1 prior | DCT-low includes interstitial expansion component | bounded claim |
| Mediation structure | OSD-462 matched n=20 | consistent with partial mediation or parallel responses, with wide CI | hypothesis specified |
| Spatial context | GSE269719/GSE269622 optional | resemblance to IRI spatial niche | optional reference only |
| Physiology | absent | animal-matched functional outcome not available | future work |

### 14. Manuscript restructure

#### Proposed three-hypothesis Results layout

1. H1: recurrent spaceflight kidney remodeling context.
2. H1 boundary: cross-omic decoupling and protein-abundance null.
3. H2: DCT1/DCT2 reference prior from GSE228367.
4. H2: DCT1 enrichment of OSD-462 flight-suppressed phosphosites.
5. H2: PXD001729 dDAVP anti-alignment as DCT-lineage phospho plausibility.
6. H2 boundary: DCT specificity inferred, not directly measured.
7. H3: matched OSD-462 mediation / parallel-response model.
8. H3 boundary: underpowered, cross-sectional, composition-confounded.
9. Integrated evidence ladder and named future experiments.

#### Title guidance

Better:

- Spaceflight kidney remodeling is DCT1-prioritized and cross-omically decoupled:
  a phosphoproteome-informed causal hypothesis

Safer:

- DCT1-anchored phospho-regulatory suppression in spaceflight kidney remodeling

Avoid:

- "Mediation-tested mechanism"
- "Causal mechanism"
- "DCT-specific spaceflight phosphoproteomics"

#### One-sentence contribution

Spaceflight kidney remodeling is not simply a bulk RNA injury signature: a
recurrent matrix/endothelial-high and DCT-low RNA context surrounds an
established NCC/SPAK phosphorylation lesion that does not propagate as protein
abundance, maps through external references to a DCT1/NCC-centered
phospho-regulatory hypothesis, and yields an explicit, underpowered mediation
model distinguishing remodeling-linked from parallel transporter deactivation.

### 15. Stop rules

Primary stop rule:

If H2 Step 3 fails to show DCT1 enrichment above null at FDR <= 0.1, do not
claim DCT1-prioritized phospho suppression. Report the null and either:

1. submit the paper as v10 plus a DCT-reference null result, or
2. keep H3 as future work rather than running a mediation model built on a failed
   DCT1 prior.

Secondary stop rules:

- If PXD001729 shares too few phosphosites with OSD-462 for a stable cosine,
  replace the anti-alignment claim with a target-site coverage table.
- If mediation credible intervals are wide, use "suggestive / underpowered" and
  lead with the power calculation.
- If optional spatial data require raw reprocessing beyond scope, skip spatial.
- Do not add new omics/network layers unless they directly address H2 or H3.

### 16. Future experiments to name explicitly

#### Priority 1: DCT-enriched spaceflight phosphoproteomics

Design:

- NCC-Cre-INTACT or equivalent DCT-enriched isolation from spaceflight or a
  carefully chosen analog.
- FANS-sort DCT nuclei/cells.
- Split material for snRNA-seq and phosphoproteomics where feasible.

Readout:

- DCT-specific phosphoproteomic map of flight vs ground.

Why it matters:

- Directly resolves whether NCC/SPAK phospho-suppression is DCT cell-autonomous
  or a whole-kidney bulk effect shaped by interstitial expansion.

#### Priority 2: WNK-SPAK-NCC functional perturbation / rescue

Design A:

- mpkDCT cells or kidney organoids under simulated microgravity.
- Ubiquitin remnant or K48 ubiquitin enrichment.
- Test whether WNK1/WNK4 ubiquitination increases.

Design B:

- Simulated microgravity with chloride or ionic-state clamping.
- Test whether NCC phosphorylation is rescued.

Why it matters:

- Distinguishes KLHL3/WNK turnover from ionic/osmotic kinase suppression.

#### Priority 3: spaceflight kidney spatial transcriptomics

Design:

- Visium or Xenium on RR-10 or equivalent flight kidney sections.
- Pair with pNCC/pSPAK immunofluorescence on adjacent sections.

Readout:

- Geographic relation between matrix/endothelial/stromal expansion and DCT/NCC
  segments.

Why it matters:

- Resolves DCT suppression vs segment loss vs interstitial dilution more directly
  than bulk RNA.

### 17. Proposed timeline

| Week | Step | Deliverable |
| --- | --- | --- |
| 1 | pre-registration and baseline lock | plan checksum, baseline manifest |
| 1-2 | load and verify GSE228367 | object inventory, marker QC |
| 1-2 | load and verify PXD001729 | phosphosite table inventory |
| 2-3 | DCT1 vs DCT2 reference prior | DCT1/DCT2 DE and core sets |
| 3-4 | map DCT prior to OSD-462 | protein/phosphosite prior tables |
| 4-5 | H2 enrichment tests | DCT1 enrichment verdict |
| 5-6 | PXD001729 anti-alignment | dDAVP anti-alignment verdict |
| 6 | KLHL3/CUL3 check | exploratory mechanism table |
| 7-8 | H3 mediation model | posterior summary and power estimate |
| 9 | apply claim labels | H2/H3 integrated verdict |
| 9-10 | optional spatial projection | spatial reference supplement if feasible |
| 10-14 | manuscript rewrite | v11 draft |

### 18. Final honesty envelope

This study cannot become a full mechanistic paper from public data alone.

It can become a sharper, more novel paper that:

- preserves the v10 cross-omic decoupling result,
- adds DCT1/DCT2 subtype specificity at reference-prior resolution,
- uses DCT-lineage phosphoproteomics to test biological plausibility,
- formally specifies mediation vs parallel-response structure,
- reports nulls and wide intervals openly,
- and names the exact experiment required for causal proof.

That is meaningfully more than v10 while staying inside the evidence envelope.

<a id="v11-execution-results"></a>

> **Source:** `docs/v11_execution_results.md` · **Status:** historical

## V11 Execution Results

Date: May 26, 2026

Run root: `data/results/run_20260526_v11_dct1_phospho_mediation/`

Plan executed from: `docs/v11_execution_research_plan.md`

Plan checksum recorded in run: `d8b7465e09257dd4444fc2abb969a02066f2d360e4fbc04056791a60c9755e3f`

### Executive Verdict

The v11 analysis makes the manuscript meaningfully more novel than v10, but it does not turn the paper into a causal mechanistic proof.

The strongest upgraded claim is:

> Spaceflight-suppressed OSD-462 phosphosites are enriched in a DCT1-high reference-prior subset, while the NCC/SPAK/WNK regulatory lesion remains a whole-kidney phosphoproteomic observation and the remodeling-to-transporter link is consistent with, not proof of, partial mediation.

After the composition-aware follow-up, this should be sharpened to:

> The DCT1-high top-decile phosphosite subset remains enriched for flight-suppressed sites after conservative parent-protein and bulk-composition adjustment, but the broader continuous DCT1-prior gradient and one-shot flight-by-DCT1 interaction are weak.

The safest manuscript frame is therefore:

> A DCT1-prioritized, phosphoproteome-informed, mediation-specified hypothesis of spaceflight kidney remodeling.

I would avoid "DCT1-anchored mechanism" unless the title or abstract immediately says the anchoring is reference-prior based.

### What Ran

Core scripts:

- `src/v11/build_gse228367_dct_prior.R`
- `src/v11/core_analysis.py`
- `src/v11/h2_composition_aware_phospho.py`
- `src/v11/spatial_reference_projection.py`
- `src/v11/publication_figures.py`

Pipeline entrypoint:

- `python -m src.run_all_phases --v11-only --run-id <run_id>`

Core outputs:

- `baseline/v11_baseline_lock_summary.tsv`
- `external_qc/gse228367_marker_qc.tsv`
- `external_qc/pxd001729_phosphosite_effects.tsv`
- `dct_prior/gse228367_dct1_vs_dct2_de.tsv`
- `dct_prior/osd462_phosphosite_dct1_prior.tsv`
- `h2_enrichment/h2_dct1_sensitivity_summary.tsv`
- `h2_pxd/h2_pxd001729_ddavp_antialignment_summary.tsv`
- `h2_klhl3/h2_klhl3_cul3_effects.tsv`
- `h2_composition_adjusted/h2_composition_adjusted_suppression_enrichment_single.tsv`
- `h2_composition_adjusted/h2_composition_effect_level_dct1_ladder_single.tsv`
- `h2_composition_adjusted/h2_composition_site_fixed_interaction_ladder_single.tsv`
- `h3_mediation/h3_mediation_model_summary.tsv`
- `h3_mediation/h3_mediation_power_simulation.tsv`
- `spatial_reference/spatial_reference_projection_verdict.json`
- `figures/v11/v11_h2_primary_dct1_enrichment.png`
- `figures/v11/v11_h2_composition_robustness.png`
- `figures/v11/v11_h3_mediation_forest.png`
- `figures/v11/v11_spatial_reference_projection.png`
- `figures/v11/v11_xenium_annotation_inventory.png`

### H1: Recurrent Remodeling State

H1 remains supported and should stay as the v10 backbone, not be inflated.

Key locked quantities:

| Component | Result | Interpretation |
| --- | ---: | --- |
| OSD-462 RNA recurrence | pathway cosine 0.869 | OSD-462 recurs the RRRM-2 matrix-high / DCT-low direction |
| OSD-462 protein abundance | null | RNA remodeling does not propagate cleanly as protein abundance |
| NCC regulatory phospho score | -0.832 | NCC regulatory phosphosites are suppressed while total NCC protein is flat |
| KSEA SPAK/OSR1 | -6.31 | inferred kinase-output down |
| KSEA WNK | -4.12 | inferred WNK-output down |
| Endothelial vs NCC phospho | rho = -0.762 | strongest compartment anti-correlation with NCC regulatory phosphorylation |

This is still an observational cross-omic decoupling result, but it is a strong one. It aligns with the Cosmic Kidney paper's report that spaceflight induces renal transporter dephosphorylation and nephron remodeling, but v11 adds a cleaner hypothesis structure around the bulk RNA context and phospho lesion.

### GSE228367 DCT Reference

The GSE228367 DCT reference loaded successfully.

Inventory:

- DCT1 object: 18,881 nuclei.
- DCT2 object: 6,274 nuclei.
- Replicates available: three normal-potassium controls per subtype.
- Analysis used replicate-level pseudobulk summaries where possible.

Marker sanity check:

| Gene | DCT1 mean | DCT2 mean | Read |
| --- | ---: | ---: | --- |
| Slc12a3 | 5.14 | 4.40 | present in both, higher in DCT1 |
| Pvalb | 0.279 | 0.024 | DCT1-high |
| Trpm6 | 2.40 | 1.90 | DCT1-high |
| Klhl3 | 2.84 | 2.65 | mild DCT1-high |
| Trpv5 | 0.006 | 0.711 | DCT2-high |
| Calb1 | 1.01 | 2.97 | DCT2-high |
| Stk39 | 1.98 | 1.54 | DCT1-leaning |
| Wnk4 | 1.72 | 1.40 | DCT1-leaning |

Important statistical boundary:

The strict FDR-defined DCT1 core is too sparse for binary gene-set testing: only 2 genes passed the strict rule, and 0 genes passed DCT2 core under the same rule. This is not a failure of the reference dataset; it is mostly an n=3 pseudobulk power issue plus the biological fact that DCT1 and DCT2 are related subsegments with gradients rather than cleanly separated compartments.

Manuscript consequence:

Use the continuous DCT1 enrichment score and DCT1-high percentile prior as the main reference-prior object. Do not claim that a large FDR-defined DCT1 marker set drives the result.

### H2: DCT1-Prioritized Phosphosite Suppression

Primary H2 result: partially positive.

The cleanest evidence is enrichment of suppressed phosphosites in DCT1-high percentile bins.

| Test | Suppressed set | Result | Read |
| --- | --- | ---: | --- |
| Matched-null mean DCT1 score | p < 0.05 suppressed sites | q = 0.083 | weak continuous support at FDR 0.10 |
| Fisher DCT1 top quartile | p < 0.05 suppressed sites | OR = 1.14, q = 0.016 | supported |
| Fisher DCT1 top decile | p < 0.05 suppressed sites | OR = 1.51, q = 1.13e-11 | supported |
| DCT1 top quartile, anchor genes excluded | p < 0.05 suppressed sites | OR = 1.13, q = 0.0196 | survives anchor-gene exclusion |
| DCT1 top decile, anchor genes excluded | p < 0.05 suppressed sites | OR = 1.49, q = 3.68e-11 | survives anchor-gene exclusion |
| DCT1 top quartile, NCC sites excluded | p < 0.05 suppressed sites | OR = 1.13, q = 0.0196 | survives NCC-site exclusion |
| Single-site-only DCT1 top decile | p < 0.05 suppressed sites | OR = 1.38, q = 2.84e-6 | survives, but top-quartile signal weakens |

What this supports:

Suppressed phosphosites in OSD-462 are not just the known NCC/SPAK/WNK anchor sites. They are enriched among parent genes that are DCT1-high in the external DCT reference.

What this does not support:

It does not prove the spaceflight phosphosites came from DCT1 cells. OSD-462 is whole-kidney phosphoproteomics. The result is a reference-prior enrichment, not DCT-isolated spaceflight phosphoproteomics.

Best claim label:

> DCT1-prioritized phospho suppression is supported at reference-prior resolution.

Avoid:

> DCT1-specific phosphoproteomic remodeling.

### H2 Composition-Aware Robustness

This follow-up asks the reviewer-obvious question: is the DCT1-prior phosphosite result just whole-kidney DCT dilution, parent-protein abundance, or endothelial/stromal expansion?

Short answer: no for the DCT1-high top-decile subset, but yes/unclear for a broad continuous DCT1-gradient claim.

Single-site phosphosite model ladder:

| Model | Adjustment | DCT1 top-decile suppression OR | q value | Read |
| --- | --- | ---: | ---: | --- |
| M0 | raw flight effect | 1.40 | 6.35e-7 | raw DCT1-high subset enrichment |
| M1 | parent protein abundance | 1.55 | 2.14e-10 | not explained by parent protein abundance |
| M2 | DCT score | 1.36 | 2.17e-5 | survives estimated DCT abundance adjustment |
| M3 | endothelial + stromal scores | 1.24 | 0.00545 | attenuated, still positive |
| M4 | parent protein + DCT + endothelial + stromal | 1.30 | 0.00158 | full conservative model passes |
| M5 | parent protein + composition PC1 | 1.38 | 6.53e-5 | PC-based composition adjustment passes |

The top-quartile result is less stable. In the full M4 model, DCT1 top quartile gives OR = 1.05, q = 0.282, while DCT1 top decile remains positive. This means the robust signal is concentrated in the most DCT1-prioritized parent-gene subset.

The more aggressive continuous models do not pass:

| Test | Key term | Coefficient | q value | Read |
| --- | --- | ---: | ---: | --- |
| Two-stage M0 DCT1-only | DCT1 prior | -0.00110 | 0.877 | weak negative, not significant |
| Two-stage M4 full | DCT1 prior | +0.00274 | 0.877 | no continuous suppression gradient |
| One-shot LM0 site-fixed | flight x DCT1 prior | -0.00145 | 0.665 | direction negative, weak |
| One-shot LM4 full site-fixed | flight x DCT1 prior | -0.00200 | 0.665 | direction negative, weak |

Best manuscript claim:

> The DCT1-high top-decile enrichment of flight-suppressed phosphosites persisted after conservative adjustment for parent protein abundance and estimated DCT/endothelial/stromal composition.

Avoid:

> We deconvolved DCT-specific phosphoproteomics from whole-kidney data.

Interpretation boundary:

The animal-level DCT, endothelial, and stromal scores are estimated from bulk RNA. They are useful sensitivity adjustments, but not true deconvolution of phosphoproteomic cell of origin. Also, composition adjustment may remove part of the biological pathway if endothelial/stromal expansion or DCT loss is itself on the causal path from flight to phosphosite suppression.

### PXD001729 DCT-Lineage Phosphoproteomics

PXD001729 loaded and mapped, but the anti-alignment hypothesis did not pass in a useful way.

Key result:

| Comparison | Shared sites | Shared genes | Cosine | 95% bootstrap CI | Read |
| --- | ---: | ---: | ---: | --- | --- |
| all shared single sites | 60 | 49 | -0.026 | -0.310 to 0.287 | essentially null / unstable |
| transport target shared sites | 0 | 0 | NA | NA | not testable |

Target coverage boundary:

- PXD001729 contains phosphosites for Wnk1, Wnk4, Stk39, Oxsr1, and Nedd4l.
- It does not provide shared changed target sites for the key NCC/SPAK/WNK transport subset used in OSD-462.
- Slc12a3/NCC did not map as a shared transport phosphosite for this anti-alignment test.

Manuscript consequence:

PXD001729 should be used as a DCT-lineage phosphoproteome plausibility reference, not as evidence that spaceflight opposes dDAVP/NCC activation. The anti-alignment claim should be removed or moved to a negative/coverage-boundary paragraph.

Best wording:

> The mpkDCT dDAVP reference confirms that DCT-lineage cells carry a rich phosphoproteomic signaling space, but public overlap with OSD-462 is insufficient to test a targeted vasopressin anti-alignment model for NCC/SPAK/WNK sites.

### KLHL3/CUL3 Mechanism Check

This remains not testable from the public data.

Key coverage:

| Gene | OSD-462 phosphosites | PXD phosphosites | Protein effect | Read |
| --- | ---: | ---: | ---: | --- |
| Klhl3 | 0 | 0 | +0.013 | no phosphosite evidence |
| Cul3 | 1 | 0 | -0.001 | no useful turnover signal |
| Wnk1 | 12 | 12 | -0.024 | WNK1 phospho observed, protein mostly flat |
| Wnk4 | 8 | 1 | +0.087 | WNK4 phospho observed, protein not depleted |
| Stk39/SPAK | 5 | 3 | +0.081 | phospho suppression despite protein not depleted |
| Slc12a3/NCC | 16 | 0 | +0.089 | phospho suppression with protein flat/up |

Interpretation:

The public data do not distinguish KLHL3/CUL3-mediated WNK degradation from ionic/osmotic WNK-SPAK suppression. The lack of KLHL3 phosphosite coverage and lack of ubiquitinomics are decisive limitations. If anything, flat WNK/SPAK/NCC protein abundance makes a pure turnover story less directly supported by these data.

Best manuscript use:

Name KLHL3/CUL3-WNK turnover as a candidate future mechanism, not as a result.

### H3: Mediation-Specified Causal Skeleton

The mediation model ran as an approximate Bayesian linear-model fallback, not a full `brms`/SEM fit. The result is useful as causal-structure specification, not causal proof.

Outcome: animal-level NCC regulatory phosphorylation score.

Predictor: flight status.

Candidate mediators: endothelial, stromal/fibroblast, DCT identity, and matrix/endothelial composite scores.

| Mediator | Indirect median | 95% interval | P(indirect < 0) | Read |
| --- | ---: | --- | ---: | --- |
| endothelial | -0.432 | -1.019 to -0.036 | 0.984 | consistent with negative indirect path |
| stromal/fibroblast | -0.295 | -0.843 to 0.025 | 0.964 | suggestive, interval crosses 0 |
| DCT identity | -0.187 | -0.658 to 0.075 | 0.922 | composition-linked, interval crosses 0 |
| matrix/endothelial composite | -0.408 | -0.990 to -0.033 | 0.985 | consistent with negative indirect path |

The direct flight effect remains negative after mediator adjustment in all models. That matters: the data look more like partial mediation or shared composition-linked remodeling than a simple "remodeling fully explains phospho suppression" model.

Future-n planning:

| Mediator | n for approx 80% interval-exclusion power |
| --- | ---: |
| endothelial | about 40 animals |
| matrix/endothelial composite | about 40 animals |
| stromal/fibroblast | about 60 animals |
| DCT identity | about 80 animals |

These are approximate Sobel-style simulations using the observed effect scale. They should be used for planning, not as formal design guarantees.

Best manuscript claim:

> Animal-matched RR-10 data are consistent with a negative indirect path through endothelial or matrix/endothelial remodeling, while the persistent direct flight effect and bulk-tissue composition confounding prevent causal interpretation.

Avoid:

> Endothelial remodeling mediates NCC dephosphorylation.

### External Spatial Reference Contextualization

This analysis is now implemented as an external kidney injury/repair spatial reference, not as spaceflight spatial validation.

Downloaded sources:

- GSE269622 Visium Space Ranger archives: sham, 4 h, 12 h, day 2, day 14, and week 6 mouse IRI kidneys.
- GSE269719 processed Xenium AnnData object: 1,374,915 cells, 299 genes, checksum verified against the figshare MD5.

Primary Visium result:

| IRI timepoint | OSD-462 pathway cosine vs sham | RRRM-2 pathway cosine vs sham | OSD-462 gene-level cosine vs sham | RRRM-2 gene-level cosine vs sham |
| --- | ---: | ---: | ---: | ---: |
| 4 h | 0.627 | 0.709 | 0.041 | 0.079 |
| 12 h | 0.780 | 0.699 | 0.063 | 0.054 |
| day 2 | 0.792 | 0.667 | 0.061 | 0.090 |
| day 14 | 0.797 | 0.720 | 0.083 | 0.070 |
| week 6 | 0.801 | 0.687 | 0.028 | 0.275 |

Read:

The spaceflight remodeling vector aligns strongly with IRI repair-stage pathway programs, especially day 14 to week 6, but genome-wide gene-vector cosines are much smaller. This supports a pathway-level injury/repair contextualization, not a claim that spaceflight kidney is globally transcriptionally identical to IRI.

Top OSD-462 spatial niche matches by pathway cosine:

| Timepoint | Niche | Cosine |
| --- | --- | ---: |
| day 14 | injured tubule-enriched spots | 0.827 |
| day 14 | DCT-adjacent spots | 0.825 |
| week 6 | DCT-adjacent spots | 0.814 |
| day 14 | fibro-inflammatory repair-enriched spots | 0.807 |
| week 6 | injured tubule-enriched spots | 0.802 |
| week 6 | endothelial-enriched spots | 0.802 |

Secondary Xenium inventory:

The Xenium object is appropriate for annotation/neighborhood context only because it is a 299-gene targeted panel, not a whole-transcriptome projection source. The object includes `celltype_plot`, `time`, and `CN` annotations. Relevant counts include DCT cells = 48,774, endothelial cells = 129,261, fibroblasts = 160,328, injured proximal tubule cells = 146,097, distal tubule niche cells = 77,103, and fibro-inflammatory niche cells = 105,536.

Best manuscript wording:

> Because no RR-10 spatial transcriptomic dataset is publicly available, we used GSE269622/GSE269719 only as an external kidney injury/repair spatial reference atlas. We projected the spaceflight bulk RNA remodeling vector onto Visium-derived spatial gene-expression programs and used Xenium annotations to contextualize whether aligned programs corresponded to tubule-injury, interstitial, endothelial, fibro-inflammatory, or DCT-adjacent neighborhoods. This analysis does not localize the spaceflight lesion directly; it asks which known kidney injury/repair spatial niches the bulk spaceflight remodeling state most resembles.

Avoid:

> Spatial validation of the spaceflight DCT lesion.

### Manuscript Action

The paper can now be reframed around three core hypotheses plus a spatial-reference supplement, with tighter claim labels:

1. H1: recurrent matrix/endothelial-high and DCT-low RNA remodeling state.
2. H2: DCT1-prioritized phosphosite suppression at reference-prior resolution, with top-decile enrichment surviving parent-protein and composition-aware sensitivity models.
3. H3: remodeling-linked versus parallel-response causal structure specified by animal-matched mediation models.
4. Supplement: external IRI spatial reference contextualization, explicitly not spaceflight spatial validation.

This is more novel than v10 because it adds a falsifiable DCT1 prior and an explicit causal skeleton. It is still not a true mechanism paper because the decisive experiments are absent: DCT-enriched spaceflight phosphoproteomics, ubiquitinomics, perturbation/rescue, and actual RR-10 spatial transcriptomics.

Recommended title:

> DCT1-prioritized phospho-regulatory suppression in spaceflight kidney remodeling

Recommended abstract sentence:

> By integrating a DCT-enriched snRNA-seq reference, a DCT-lineage phosphoproteomic reference, and animal-matched RR-10 multi-omics, we refine the established NCC/SPAK lesion as a DCT1-prioritized whole-kidney phosphoproteomic phenotype and test whether matrix/endothelial remodeling is statistically linked to, or parallel with, transporter deactivation.

### Evidence Ladder

| Layer | Dataset | Result | Claim strength |
| --- | --- | --- | --- |
| RNA remodeling | RRRM-2, OSD-513, OSD-462 | recurrent matrix/endothelial-high and DCT-low direction | strong |
| Protein abundance | OSD-462 | targeted protein concordance null | strong negative |
| Phospho lesion | OSD-462 | NCC/SPAK/WNK regulatory phospho down | strong, established anchor |
| DCT subtype prior | GSE228367 -> OSD-462 | suppressed phosphosites enriched in DCT1-high parent genes | new, reference-prior positive |
| Composition-aware H2 | OSD-462 matched animals + RNA compartment scores | DCT1 top-decile enrichment survives parent-protein and composition adjustment; continuous interaction does not pass | robust subset positive |
| DCT phospho reference | PXD001729 -> OSD-462 | anti-alignment not stable/testable | negative/coverage boundary |
| KLHL3/CUL3 | OSD-462 + PXD001729 | not distinguishable without ubiquitinomics | negative/coverage boundary |
| Mediation | OSD-462 matched animals | endothelial/composite indirect path consistent with negative mediation | suggestive, composition-confounded |
| Spatial | GSE269622/GSE269719 | pathway-level alignment to IRI repair-stage and DCT-adjacent/injured-tubule niches | contextual supplement, not validation |

### Sources Grounding The Interpretation

Local sources in `transcriptomic_texts/` used:

- `s41467-024-49212-1.pdf`: Cosmic Kidney disease paper.
- `s41526-025-00465-0 (3).pdf`: spaceflight strain-dependent kidney transcriptomics.
- `s41598-023-50195-0.pdf`: kidney fibrosis single-cell injury reference.

Online/source metadata checked:

- Cosmic Kidney disease, Nature Communications 2024: https://www.nature.com/articles/s41467-024-49212-1
- GSE228367 GEO record: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228367
- Su et al. DCT-enriched snRNA-seq, JASN 2024: https://pubmed.ncbi.nlm.nih.gov/38238903/
- Cheng et al. mpkDCT dDAVP phosphoproteomics, Scientific Reports 2015: https://www.nature.com/articles/srep12829
- WNK-SPAK-NCC and CUL3/KLHL3 review context: https://www.nature.com/articles/s41440-020-0437-x
- KSEA method reference: https://academic.oup.com/bioinformatics/article/33/21/3489/3892392
- GSE269622 GEO record: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269622
- GSE269719 GEO record: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269719
- IRI Xenium/Visium spatial reference, Nature Communications 2025: https://www.nature.com/articles/s41467-025-62599-9
- IRI spatial analysis code: https://github.com/TheHumphreysLab/IRI_Xenium_Visium

<a id="v11-novelty-extensions-implementation-plan-2026-06-06"></a>

> **Source:** `docs/v11_novelty_extensions_implementation_plan_2026-06-06.md` · **Status:** historical

## v11 Novelty-Extension Implementation Plan

**Date:** 2026-06-06
**Author context:** companion to `manuscript_v11.tex`, `v11_novel_directions_2026_05_29.tex`, and `docs/v11_reaudit_2026-06-03.md`
**Status:** design only — no computation run yet

---

### 0. Guiding principle

The reaudit established the binding constraint: the phospho anchor re-analyzes the same OSD-462/RR-10 data Siew 2024 already published, so the only genuinely **Siew-independent** contribution v11 owns is the **cross-layer RNA→protein discordance and its composition interpretation**. Every module below is chosen to *harden, quantify, or generalize that one claim* rather than to chase a bigger result the data do not contain.

The four builds, in priority order:

1. **Formal cell-type deconvolution** — converts the central "tissue-context / composition" claim from marker-panel proxies to quantitative cell fractions (tests composition vs. intrinsic regulation directly).
2. **RNA→protein propagation score** — turns the descriptive cross-layer direction matrix into a calibrated per-pathway statistic with a null.
3. **Proteome observability-bias audit** — pre-empts the first reviewer objection ("the mismatch is just proteome detectability").
4. **Negative-control tissue specificity** — *data-gated*; if matched non-kidney multi-omic spaceflight data exist, shows the discordance is kidney/distal-nephron–specific rather than a generic spaceflight-omics artifact. Biggest novelty jump, lowest feasibility certainty.

Plus an assessment of the **DCT regulatory-network reconstruction (#10)** the user asked about (§6).

Each module is specified with a **pre-registered null interpretation** so a negative outcome is as reportable as a positive one — consistent with the project's reviewer-2 posture.

---

### 1. Shared infrastructure & conventions

- **New run directory:** `data/results/run_20260606_v11_layer_specificity/` with one subfolder per module: `deconvolution/`, `propagation/`, `observability/`, `negative_control_tissue/`, plus `figures/`, `logs/`, `manifests/`.
- **New code location:** `src/v11/` (extend the existing module set) + thin runner scripts in `scripts/v11/`.
- **Reuse, don't reinvent:** these modules already exist and should be imported, not duplicated —
  - `src/multiomics/osd462_anchor.py` — OSD-462 RNA/protein/phospho flight-effect harmonization (Layer 0–4).
  - `src/multiomics/celltype_panels.py` — `KIDNEY_PANELS`, `per_sample_panel_scores`, `panel_flight_effect`.
  - `scripts/celltype/run_celltype_decomposition.py` — marker-panel decomposition scaffold (the abandoned MuSiC attempt lives here).
  - `scripts/osd462/01_protein_concordance.py` — the abundance- & peptide-count-matched random-gene-set null machinery (10,000 draws). **This is the null engine reused by modules 2 and 3.**
  - `src/common.py` (`id_map_lookup`) — Ensembl/symbol identifier bridging.
- **Identifier discipline:** RNA = ENSMUSG; protein/phospho = gene symbol bridged through the project ID map. All cross-layer joins go through `id_map_lookup`.
- **Testing:** each module ships a `tests/test_v11_<module>.py` with at least (a) a fixture-locked headline number and (b) a null-control assertion (e.g. permuted labels return non-significant). Follows the pattern of `tests/test_v11_h2_enrichment.py` / `tests/fixtures/v11_headline_numbers.tsv`.
- **Run manifest:** every module writes input file SHA + row counts to `manifests/` (pattern of `v11_baseline_input_manifest.json`).

---

### 2. Module 1 — Formal cell-type deconvolution

#### 2.1 Estimand / question
Is the recurrent matrix-high / DCT-low **bulk RNA** signature explained by **shifts in cell-type composition** (interstitial/endothelial expansion diluting DCT signal) versus **within-cell-state transcriptional regulation**? The manuscript currently asserts the composition reading from marker-panel z-scores and an endothelial↔NCC-phospho correlation; this replaces the proxy with estimated cell fractions and a composition-residualized re-test.

#### 2.2 Inputs (all on disk)
- **Bulk targets:** OSD-771 (RRRM-2), OSD-513, OSD-253, OSD-462 VST/count matrices under `data/external/osdr/OSD-*/`.
- **Single-cell/-nucleus references:**
  - `data/external/single_cell_atlases/tms_kidney_female_ALLDATASETS_counts_innerGenes.h5ad` (Tabula Muris Senis kidney).
  - `data/external/single_cell_atlases/chen_atlas/GSE150338_Seurat_IntegrateData.RData` (broad kidney atlas).
  - `data/external/dct_reference/GSE228367` (DCT1/DCT2 resolution — already the manuscript's DCT prior).

#### 2.3 Method
1. **Build reference signature matrices** at two resolutions: (a) coarse nephron compartments (PT, TAL, DCT, CNT/CD, endothelial, stromal/fibroblast, immune); (b) DCT-subtype-aware (DCT1, DCT2/CNT) by grafting GSE228367 onto the coarse atlas. Emit cell-type marker/signature matrices with detection-aware gene filtering.
2. **Run ≥2 deconvolution methods for robustness** (do not rely on one):
   - **MuSiC** (R; reuses the empty `deconv_music_out/` target and `install_r_packages.R`) — tree-guided, handles cross-subject variance.
   - **BisqueRNA** or **CIBERSORTx-style NNLS** as an orthogonal estimator.
   - Report fractions only where the two methods agree in direction; treat disagreement as an uncertainty flag.
3. **Composition flight effect:** per cohort, test flight-vs-control change in each estimated fraction (the quantitative version of "endothelial/stromal up, DCT down").
4. **Residualized pathway effects (the key panel):** regress each curated pathway score on estimated cell fractions; recompute the flight effect on residuals. The decisive comparison is pathway flight effect **before vs after** composition adjustment, per cohort.
5. **Anchor cross-check:** in OSD-462, relate estimated DCT/endothelial fractions to the measured NCC regulatory phospho score (does the bulk endothelial↔phospho correlation survive when endothelial is an estimated *fraction* rather than a marker z-score?).

#### 2.4 Deliverable
- **Figure:** multi-cohort panel — estimated fractions by flight (left); pathway flight effect before/after composition adjustment (right).
- **Table:** per-cohort fraction shifts + residualized pathway effects with CIs.
- **Manuscript slot:** upgrades §"The bulk DCT-low signal partly reflects compartment remodeling" from proxy argument to quantitative result.

#### 2.5 Risks / pre-registered null
- Deconvolution uncertainty is large in injured/remodeled tissue; references are female/aging-biased (TMS) and strain-mismatched. **Mitigation:** two-method agreement gate; report confidence bands, not point fractions.
- **Null interpretation:** if DCT pathway suppression *persists* after composition adjustment, that argues for an **intrinsic** transcriptional component (strengthens a DCT-cell-autonomous reading) — reportable and interesting. If it *collapses*, that quantitatively confirms the composition/dilution claim. Either way the manuscript's hedge becomes a number.

#### 2.6 Effort: **Medium-High** (R+Python, reference construction is the bulk of the work; scaffold already exists).

---

### 3. Module 2 — RNA→protein propagation score

#### 3.1 Estimand / question
For each pathway/gene family, **how much of the RNA flight effect propagates to protein abundance**, calibrated against a null? Replaces the descriptive `v11_cross_layer_heatmap` direction calls (↑/↓/≈) with a continuous, testable propagation statistic.

#### 3.2 Inputs (on disk)
- OSD-462 matched RNA flight effects, gene-level protein flight effects, parent-gene phospho effects — all already produced by `src/multiomics/osd462_anchor.py` and emitted to the v11 run's `cross_layer/`.
- The 11 curated pathway panels (frozen member lists in the v11 run artifacts).

#### 3.3 Method
1. **Define a per-gene propagation coefficient:** for genes with both RNA and protein effects, propagation = signed agreement scaled by magnitude (e.g. protein effect regressed on RNA effect within pathway; slope β is the propagation rate). Classify each gene into RNA-only, RNA→protein (concordant), or RNA→phospho (carried at phospho not abundance) — the ternary/Sankey structure from the table.
2. **Replication calibration (the "null model"):** the slope/agreement is meaningless without a baseline because genome-wide RNA–protein correlation is generically weak (your Spearman −0.034). Calibrate each pathway's propagation against the **abundance- and peptide-count-matched random-gene-set null** already implemented in `scripts/osd462/01_protein_concordance.py` (10,000 draws). A pathway "propagates" only if its propagation score exceeds the matched-null distribution.
3. **Layer assignment per pathway:** emit, for each of the 11 panels, the fraction of member genes in each propagation class with bootstrap CIs, oriented so the matrix/ECM inversion and the DCT→phospho carry are visible.

#### 3.4 Deliverable
- **Figure:** ternary or Sankey of RNA-only / RNA→protein / RNA→phospho classes across pathways (directly the figure proposed in the table).
- **Table:** per-pathway propagation score vs matched-null p, with the matrix/ECM inversion and DCT/NCC-WNK→phospho rows as the anchors.
- **Manuscript slot:** replaces/augments the descriptive cross-layer matrix in §"OSD-462 shows RNA-protein mismatch"; makes the headline a calibrated quantity.

#### 3.5 Risks / pre-registered null
- Proteome coverage is incomplete and dynamic range differs by layer → propagation undefined for unobserved genes. **Mitigation:** restrict to co-observed genes and report coverage per pathway (this also feeds Module 3).
- Phospho layer collapses to parent-gene mean, so RNA→phospho is parent-gene resolution, not site resolution — state explicitly.
- **Null interpretation:** the *expected* result is near-zero propagation for most pathways (that's the point). The reportable structure is *which* pathways deviate: matrix/ECM (inverted) and DCT/NCC-WNK (carried at phospho). If some pathway unexpectedly *does* propagate cleanly RNA→protein, that's a genuine new finding.

#### 3.6 Effort: **Low-Medium** (mostly reuse of existing anchor + null engine; the new work is the scoring function and figure).

---

### 4. Module 3 — Proteome observability-bias audit

#### 4.1 Estimand / question
Could the RNA→protein non-propagation be an artifact of **proteome detectability** — peptide coverage, missingness, abundance-dependent quantifiability — rather than real biological decoupling? This reviewer-proofs the central claim.

#### 4.2 Inputs (on disk)
- OSD-462 proteomics/phospho **raw workbooks** with peptide counts and per-channel missingness (`GLDS-462_proteomics...WorkUp...xlsx`, `GLDS-462_phosphoproteomics...Pho_WorkUp_JM.xlsx`) under `data/external/osdr/OSD-462/` and `data/external/phosphoproteomics/`.
- The QC missingness summaries already emitted by the v11 baseline (`external_qc/`, TMT channel-centering QC).

#### 4.3 Method
1. **Characterize observability:** for every RNA-detected gene, record whether it is protein-quantified, peptide count, mean intensity, and per-channel missing fraction. Quantify the detectability gradient (which transcripts never reach the proteome and why).
2. **Observability-matched null benchmark (core):** the observed RNA–protein mismatch statistic (e.g. the genome-wide Spearman and the per-pathway concordance) is recomputed on **observability-matched resamples** — draw control gene sets matched on peptide count + abundance + missingness, and ask whether the *matched* null already produces a mismatch as large as observed. If observed ≈ matched-null, the mismatch is partly detectability-driven; if observed exceeds it, the decoupling is real beyond observability.
3. **Sensitivity:** restrict the cross-layer and propagation analyses (Module 2) to high-coverage, low-missingness genes and confirm the mismatch persists. Re-test the matrix/ECM inversion specifically in the high-confidence subset.
4. **Phospho parallel:** confirm the suppressed NCC/SPAK sites are not in low-observability tails (they aren't — they're high-intensity quantified sites — but show it).

#### 4.4 Deliverable
- **Figure:** QC panel — detectability gradient + observed mismatch vs observability-matched null distribution.
- **Table:** mismatch statistics in full vs high-confidence subsets; matched-null comparison.
- **Manuscript slot:** a Supplementary subsection + one sentence in Results closing the detectability objection; cite from the main mismatch paragraph.

#### 4.5 Risks / pre-registered null
- Matching on observed covariates can't rule out unobserved detectability confounds — state as a bound, not proof.
- **Null interpretation:** if the matched null reproduces much of the mismatch, the central claim must be **softened** to "decoupling beyond what detectability explains is modest" — this is the honest, important outcome and exactly what the audit posture demands. If observed clearly exceeds the matched null, the claim is materially strengthened.

#### 4.6 Effort: **Low-Medium** (reuses the matched-null engine; new work is the observability feature table).

---

### 5. Module 4 — Negative-control tissue specificity (DATA-GATED)

#### 5.1 Estimand / question
Is RNA→protein non-propagation **specific to the kidney distal nephron**, or a **generic property of spaceflight multi-omics**? If specific, the discordance becomes a kidney biology finding rather than a methods artifact — the single largest novelty jump available.

#### 5.2 Gate 0 — data availability (DO THIS FIRST; blocks the rest)
There is **no non-kidney matched multi-omic spaceflight data on disk** (the download script only covers kidney OSDR cohorts + OSD-656 urine). Before any analysis:
1. Search NASA OSDR / GeneLab for datasets with **matched RNA-seq + TMT proteomics (ideally + phospho)** from the **same animals** in a **non-kidney** tissue. Leading candidates:
   - **Other RR-10 / OSD-462 tissues** (RR-10 profiled multiple organs — if other tissues have matched RNA+protein, this is the cleanest same-mission control).
   - Other GeneLab multi-omic missions (e.g. liver, muscle, heart) with paired transcriptome+proteome.
2. Verify per candidate: same-animal matching, TMT proteomics present, Ensembl/symbol ID compatibility, flight-vs-control design. Tabulate verdicts (pattern of the `v11_novel_directions` Appendix A compatibility matrix).
3. **If ≥1 compatible non-kidney matched cohort exists → proceed.** If none → **stop and document the negative**: "matched non-kidney spaceflight multi-omics do not currently exist publicly," which itself is a reportable limitation and a wet-lab/data-generation recommendation. Do not force an underpowered or mismatched comparison.

#### 5.3 Method (conditional on Gate 0 passing)
1. Run the **identical** propagation + observability pipeline (Modules 2–3) on each non-kidney matched cohort — same code, same nulls.
2. **Specificity contrast:** compare propagation scores and the mismatch magnitude kidney vs non-kidney. The claim is supported if the kidney distal-transport / matrix pathways show *stronger* RNA-protein decoupling (or the specific matrix/ECM inversion) than the non-kidney tissue baseline.
3. Frame strictly as **tissue/pathway specificity of the decoupling**, controlling for the generic weak RNA-protein correlation that exists everywhere.

#### 5.4 Deliverable
- **Figure/Table:** comparative propagation/mismatch statistics across tissues; specificity contrast.
- **Manuscript slot:** new Discussion paragraph elevating the discordance from "kidney shows X" to "X is kidney-distal-nephron specific."

#### 5.5 Risks / pre-registered null
- Tissue confounding (different proteome depth, different missions) likely; platform/depth differences can masquerade as specificity — **the observability audit (Module 3) must be run per tissue** to separate true specificity from coverage differences.
- **Null interpretation:** if non-kidney tissues show the *same* RNA-protein decoupling, the phenomenon is **generic** and the kidney framing weakens — important to know and report. If kidney is distinctively decoupled, large novelty gain.

#### 5.6 Effort: **Medium** if data exists (pipeline is reused); the gate is the real cost.

---

### 6. On the DCT regulatory-network reconstruction (#10)

**Recommendation: do not build as a novelty module; optionally produce as a single summary figure.**

Rationale, grounded in the repo:
- The project already invested heavily in **data-driven network inference** — `src/networks/` (LIONESS, node2vec, WGCNA, edge-regression, Procrustes, contrast vectors, silent-shifter scoring) and the v2–v9 "network era" framing. The data falsified it twice: RRRM-2 aging vectors were bootstrap-unstable (3/4 arm settings), and network-prioritized genes did **not** enrich among OSD-462 protein/phospho-changing genes (pre-registered **H4 null**). v11 keeps it only as a *negative control* ("the method didn't manufacture the result").
- The #10 proposal is a *different object* — a **curated** mechanistic regulatory network (WNK-SPAK/NCC, KLHL3/CUL3, ion-transport, aldosterone nodes) with edges colored by RNA/protein/phospho evidence, built on OmniPath/kinase-substrate priors. That specific artifact was **not** built.
- **But** it would largely re-package evidence already in the paper: the WNK-SPAK-NCC axis is Fig 1 (TikZ), the per-layer evidence is the cross-layer heatmap, and KLHL3/CUL3 coverage is already inventoried (and found empty: Klhl3 = 0 phosphosites, Cul3 = 1). Your own audit warns such a network "may look too schematic unless quantitatively scored." It adds presentation, not inference, and risks reviving the framing the data already rejected.
- **If wanted at all:** scope it as one curated figure that overlays the existing OSD-462 layer effects onto a literature WNK-SPAK-NCC-KLHL3/CUL3 diagram (edges = measured RNA/protein/phospho direction), explicitly labeled as a summary schematic, not new analysis. Low effort, low risk, low novelty — a Discussion aid at most.

---

### 7. Sequencing, dependencies, deliverables

| Order | Module | Depends on | New code | Effort | Novelty ROI |
|-------|--------|-----------|----------|--------|-------------|
| 1 | RNA→protein propagation score | osd462_anchor, matched-null engine | `src/v11/rna_protein_propagation.py` | Low-Med | High |
| 2 | Observability-bias audit | raw peptide tables, matched-null engine | `src/v11/observability_audit.py` | Low-Med | High (defensive) |
| 3 | Formal deconvolution | sc references, celltype_panels | `src/v11/deconvolution.py` + R | Med-High | High |
| 4 | Negative-control tissue (Gate 0 first) | Modules 1–3 pipeline; external data | `src/v11/negative_control_tissue.py` | Med (if data) | Highest if feasible |
| opt | DCT network figure | existing cross-layer outputs | figure script only | Low | Low |

**Recommended execution order rationale:** Modules 1 and 2 are the cheapest (pure reuse of the anchor + null engine), directly harden the central claim, and produce the figures the propagation argument needs — do them first. Module 3 (deconvolution) is the highest-value single addition but the most build-heavy; do it next. Module 4's gate runs in parallel from the start (it's just a data search) but the analysis waits on the Modules 2–3 pipeline being stable, since it reruns the same code per tissue.

**Cross-module reuse:** the abundance/peptide/missingness **matched-null engine** (`scripts/osd462/01_protein_concordance.py`) is the shared dependency of Modules 2, 3-anchor-check, and 4 — refactor it once into `src/v11/matched_null.py` before starting so all three call the same tested implementation.

---

### 8. Per-module test & verification plan

For each module:
1. **Fixture lock:** headline numbers written to `tests/fixtures/v11_layer_specificity_numbers.tsv`; test asserts reproduction.
2. **Null control:** permuted flight labels must return non-significant (guards against pipeline-manufactured signal — the same discipline that caught the network framing).
3. **Coverage report:** every cross-layer join logs n genes in / n co-observed / n dropped, so attrition is auditable.
4. **Figure-vs-text check:** each emitted figure caption's numbers are pulled from the same TSV the test locks (no hand-typed values).
5. **Independent re-read:** after the run, a fresh audit pass (the project's recurring practice) confirms no figure over-claims relative to its table.

---

### 9. What this does and does not buy

**Does:** makes the cross-layer discordance — the one thing not owned by Siew — quantitative (propagation score), reviewer-proof (observability audit), mechanistically interpretable (deconvolution: composition vs intrinsic), and potentially *kidney-specific* (negative-control tissue). These convert the paper's soft spots into pre-registered tests whose null outcomes are reportable.

**Does not:** produce a result larger than what the data contain. Per the reaudit, a categorically bigger claim needs DCT-enriched / spatial / inflight phosphoproteomics or matched physiology — wet-lab, not public-data computation. These modules maximize the defensible novelty available *in silico*; they do not substitute for that experiment.

<a id="v11-layer-specificity-execution-summary-2026-06-07"></a>

> **Source:** `docs/v11_layer_specificity_execution_summary_2026-06-07.md` · **Status:** historical

## v11 Layer-Specificity Execution Summary

Date: 2026-06-07
Author context: companion to `docs/v11_novelty_extensions_implementation_plan_2026-06-06.md`
Scope: results of executing Modules 2 and 3 of the layer-specificity plan, the Gate 0 search for Module 4, and the deferred-work plan for Modules 1 and 4.

### TL;DR

- **Module 2 (RNA→protein propagation score) — SHIPPED.** Calibrates the descriptive cross-layer pathway matrix (7 discordant / 3 protein-flat / 1 concordant) to a continuous matched-null per-pathway statistic. Two pathways come out as **calibrated protein inversion** (`ecm_organization`, `tlr4_innate`), three as **RNA→phospho carry candidates** (`dct_ncc_wnk_transport`, `tubular_transport_broad`, `s1p_s1pr3`), six as **RNA-not-propagated**.
- **Module 3 (proteome observability-bias audit) — SHIPPED.** Adding per-channel missingness as a third stratum dimension does NOT materially shift the per-pathway q-values (ECM slope q: 0.889→0.870; DCT slope q: 0.910→0.870). The five pre-specified NCC/SPAK regulatory phosphosites all sit at **abs_effect_percentile ≥ 99.1** (top 0.9% of phosphoproteome effect magnitude); the four non-regulatory NCC control sites sit at 14–28%. The central cross-layer discordance is **not** explained by detectability bias.
- **Gate 0 for Module 4 — CONDITIONAL PASS.** OSD-105 (RR-1 tibialis anterior muscle, 6 flight + 6 ground, RNA-seq + mass-spec proteomics) is the primary candidate; compatibility checks (TMT vs LFQ, phospho presence, same-animal matching) need workbook-level verification before commit.
- **Modules 1 and 4 — DEFERRED**, with concrete next steps documented below.

All headline numbers are locked in `tests/fixtures/v11_layer_specificity_numbers.tsv` and asserted by the existing fixture-based test in `tests/test_v11_rna_protein_propagation.py`.

### Module 2: RNA→protein propagation score (calibrated)

**Inputs:**
- `data/results/run_20260522_osd462_anchor/osd462_anchor/osd462_flight_effects.tsv` (per-gene RNA + protein effects with pre-assigned abundance × peptide strata)
- `data/results/run_20260522_osd462_anchor/osd462_anchor/phospho_all_sites.tsv` (per-site phospho effects)
- `config/mechanism_gene_sets.yaml` (11 curated v11 pathways)

**Code:**
- `src/v11/rna_protein_propagation.py` — `PropagationConfig`, `classify_gene`, `pathway_gene_table`, `summarize_pathways`, `plot_propagation`, `run_propagation`
- `scripts/v11/05_rna_protein_propagation.py` — runner

**Outputs (`data/results/run_20260606_v11_layer_specificity/propagation/`):**
- `rna_protein_propagation_summary.tsv` — per-pathway matched-null calibrated statistics + layer assignment
- `rna_protein_propagation_gene_classes.tsv` — per-gene ternary class (RNA-only / RNA→protein / RNA→phospho)
- `rna_protein_propagation_coverage.tsv` — per-pathway gene-set coverage summary
- `figures/v11_rna_protein_propagation.{pdf,png}` — signed-mean panel + per-gene class stack

**Calibrated layer assignments (11 pathways):**

| Layer assignment | Pathways |
|---|---|
| `protein_inverted_calibrated` | `ecm_organization`, `tlr4_innate` |
| `RNA_to_phospho_candidate` | `dct_ncc_wnk_transport`, `tubular_transport_broad`, `s1p_s1pr3` |
| `RNA_not_propagated` | `mmp_adam_proteolysis`, `fibrosis_tgfb_emt`, `integrin_cell_adhesion`, `preservation_stress_response`, `oxidative_stress_nrf2`, `macrophage_inflammation` |

**Fixture-locked headlines (`tests/fixtures/v11_layer_specificity_numbers.tsv`):**
- ECM signed mean protein effect (signed by RNA direction): **−0.107** — matrix proteins go DOWN while their RNA goes UP.
- ECM inverse signed-mean q: **0.091** — calibrated against the matched null, the inversion is right at the 0.10 FDR threshold within the 11-pathway family.
- DCT fraction of RNA-directional members carried at phospho: **0.308** (n_rna_phospho = 13) — 31% of dct_ncc_wnk_transport genes whose RNA moves are also carried at phospho.
- TLR4 inverse slope q: **0.078** — TLR4 shows calibrated protein inversion.

**Tests:** 6/6 pass in `tests/test_v11_rna_protein_propagation.py`, including:
- Permuted-flight-label control returns non-significant matched-null result (no manufactured signal).
- `ecm_organization` is assigned `protein_inverted_calibrated`.
- `dct_ncc_wnk_transport` is assigned `RNA_to_phospho_candidate`.

### Module 3: Proteome observability-bias audit

**Inputs:** same anchor dir + `protein_effects_by_row.tsv` for per-protein `n_channels_used`.

**Code:**
- `src/v11/observability_audit.py` — `collapse_observability_to_gene`, `merge_observability_into_pool`, `assign_observability_strata` (extends Module 2's 5×4 strata with a 3-bin missing-fraction dimension), `detectability_gradient`, `high_coverage_subset`, `propagation_with_strata`, `ncc_site_observability`
- `scripts/v11/06_observability_audit.py` — runner

**Outputs (`data/results/run_20260606_v11_layer_specificity/observability/`):**
- `v11_observability_per_gene.tsv` — per-gene observability features
- `v11_observability_detectability_gradient.tsv` — RNA |effect| decile → fraction protein-quantified
- `v11_observability_matched_propagation.tsv` — per-pathway propagation under standard vs observability-extended strata
- `v11_observability_q_delta.tsv` — pathway-level delta of q-values between the two stratifications
- `v11_observability_high_coverage_propagation.tsv` — re-test on `n_peptides ≥ 3 & missing_fraction ≤ 0.2` subset
- `v11_observability_ncc_site_audit.tsv` — NCC/SPAK site coverage + intensity percentiles

**Detectability gradient (RNA |effect| decile → fraction protein-quantified):**

| Decile | RNA |effect| range | Fraction protein-quantified |
|---|---|---|
| 0 | < 0.027 | 0.468 |
| 1 | 0.027 – 0.058 | 0.489 |
| 2 | 0.058 – 0.094 | 0.478 |
| 3 | 0.094 – 0.157 | 0.445 |
| 4 | > 0.157 | **0.387** |

Modest dip (≈10 pp) in the top decile. Reportable as: "fraction protein-quantified is roughly flat across RNA-effect magnitude bins, with a modest dip in the top decile — large-RNA-effect genes are slightly under-quantified at the protein level, but the gradient is not steep enough to fully explain the cross-layer mismatch." A bigger dip would have argued the discordance is a quantification artifact; this dip is small.

**q-value delta (standard 5×4 strata vs observability-extended 5×4×3 strata):**

| Pathway | slope q (standard) | slope q (observability) | signed-mean q (standard) | signed-mean q (observability) |
|---|---|---|---|---|
| `ecm_organization` | 0.889 | 0.870 | 0.993 | 0.975 |
| `dct_ncc_wnk_transport` | 0.910 | 0.870 | 0.993 | 0.975 |
| `tlr4_innate` | 0.208 | 0.205 | 0.993 | 0.975 |

All deltas |Δq| ≤ 0.04. **The propagation pattern is not explained by detectability** — adding missingness to the null distribution does not shift any per-pathway q-value enough to change a layer assignment. (Caveat: the slope-based test is mostly underpowered at FDR 10% in both stratifications, so the conclusion is "no detectability-driven softening of significance" rather than "calibrated significance gain.")

**NCC/SPAK phosphosite observability:**

| Gene | Site | Role | n_fl + n_gc | Coverage percentile | abs_effect_percentile |
|---|---|---|---|---|---|
| Slc12a3 | S53 | regulatory | 20 | 67 | **99.4** |
| Slc12a3 | S65 | regulatory | 20 | 67 | 99.1 |
| Slc12a3 | S68 | regulatory | 20 | 67 | 99.2 |
| Stk39  | S382 | regulatory | 10 | 17 | 99.3 |
| Stk39  | S383 | regulatory | 20 | 67 | 99.2 |
| Slc12a3 | S96 | control | 20 | 67 | 26.1 |
| Slc12a3 | S120 | control | 20 | 67 | **14.7** |
| Slc12a3 | S122 | control | 20 | 67 | 24.2 |
| Slc12a3 | S124 | control | 20 | 67 | 27.6 |

**Headline:** the five pre-specified regulatory phosphosites all sit in the **top 0.9%** of phosphoproteome effect magnitude; the four non-regulatory NCC control sites sit at the 14–28th percentile. The suppression is real and large in objectively the most-confidently-measured part of the phosphoproteome. Detectability-tail explanations are ruled out.

**Tests:** 7/7 pass in `tests/test_v11_observability_audit.py`, plus the 5 new observability rows in `tests/fixtures/v11_layer_specificity_numbers.tsv` all reproduce.

### Gate 0 for Module 4 — verdict

See `docs/v11_gate0_negative_control_search_2026-06-07.md` for the full memo.

**Primary candidate: OSD-105 (RR-1 tibialis anterior muscle).** Bulk RNA-seq + mass-spec proteomics from 6 spaceflight + 6 ground control mice, RR-1 mission (37-day flight, female C57BL/6J, 16 weeks).

**Open compatibility questions** that must be answered before Module 4 is built (require workbook download / OSDR API):
1. Is the proteomics TMT-based or label-free? (OSD-462 = TMT 2-plex; existing `parse_tmt_sheet` parser would need adaption or replacement.)
2. Is there phosphoproteomics? (Likely no, based on RR-1 publication coverage.)
3. Is proteomics matched to RNA-seq at the per-animal level? (Verify sample-ID cross-references.)
4. Strain/age/mission-duration comparability to OSD-462. (RR-1 is 37 days, female C57BL/6J, 16 wk; OSD-462 is RR-10 — these likely differ.)

**Conditional plan:** if Q1 returns TMT, re-use the OSD-462 pipeline directly. If Q1 returns label-free, add a thin LFQ flight-effect estimator before re-running Modules 2+3.

### Modules 1 and 4 — deferred work plan

Both modules are real but lower marginal ROI than the two we shipped — and each has open dependencies that block clean execution today.

#### Module 1 — Formal cell-type deconvolution

**Why deferred (not abandoned):**
- The marker-panel decomposition (`src/multiomics/celltype_panels.py`, output in `data/results/run_20260522_celltype_decomposition/`) already established the scenario verdict: **"segment_loss_or_composition_shift"** — both `dct_transport` (−0.16) AND `dct_identity` (−0.37) fall, which means even the marker proxy cannot cleanly separate program-suppression from composition-shift.
- The composition-aware phospho analysis (`src/v11/h2_composition_aware_phospho.py`) already locks `composition_m4_fixed_fraction = 0.993` — 99.3% of M0-suppressed phosphosites stay negative after the M4 ladder. The **phospho-layer composition story is already closed**.
- The genuine remaining gap is RNA-layer pathway-effect residualization on **estimated cell fractions** (vs marker-panel z-scores) across cohorts. That requires MuSiC/Bisque infrastructure, reference signature matrices from TMS + Chen + GSE228367, and per-cohort bulk deconvolution.

**Concrete next steps if/when picked up:**
1. Build a coarse-resolution reference signature matrix (PT, TAL, DCT, CNT/CD, endothelial, stromal, immune) from TMS + Chen and a DCT-subtype-aware version by grafting GSE228367.
2. Run MuSiC + Bisque on the 4 OSDR cohorts (OSD-771, OSD-513, OSD-253, OSD-462).
3. Two-method agreement gate: report fractions only where MuSiC and Bisque agree in direction.
4. Test flight-vs-control change in each estimated fraction per cohort.
5. **Decisive panel:** per-cohort pathway flight-effect before vs after composition adjustment.
6. Anchor: relate estimated DCT/endothelial fractions in OSD-462 to the measured NCC regulatory phospho score.

Pre-registered null: if DCT pathway suppression persists after composition adjustment, the intrinsic-transcriptional reading strengthens; if it collapses, the composition/dilution claim becomes quantitative. Either way the manuscript hedge becomes a number.

#### Module 4 — Negative-control tissue specificity

**Why deferred:** Gate 0 conditional pass identifies OSD-105 as a candidate, but the platform compatibility (Q1 above) needs to be resolved before any pipeline runs.

**Concrete next steps if/when picked up:**
1. Verify OSD-105 proteomics platform (TMT vs LFQ) via the OSDR study manifest.
2. If TMT: re-use the OSD-462 pipeline directly with header overrides.
3. If LFQ: add `src/multiomics/lfq_flight_effect.py` (a thin label-free analog of `compute_flight_effect`).
4. Run Modules 2 + 3 pipeline on OSD-105 → muscle propagation scores.
5. Specificity contrast: kidney vs muscle propagation slope and observability-matched q-values per pathway.

Pre-registered null: if muscle shows the same RNA→protein decoupling as kidney, the phenomenon is generic and the kidney framing weakens. If kidney is distinctively decoupled, the discordance can be elevated from "kidney shows X" to "X is kidney-distal-nephron specific" — the single largest novelty jump available.

### Manuscript integration

Where the new results plug in (relative to `docs/v11_execution_research_plan.md` / `manuscript_v11.tex`):

- The descriptive cross-layer matrix paragraph ("OSD-462 shows RNA-protein mismatch") gains a calibrated propagation panel: 7 of 11 pathways with a matched-null per-pathway statistic, 2 with calibrated protein inversion (FDR ≈ 10%), 3 candidates for RNA→phospho carry.
- The composition / tissue-context paragraph ("the bulk DCT-low signal partly reflects compartment remodeling") is unchanged on the phospho side (already locked at 99.3% via h2_composition_aware_phospho) but adds Module 3's NCC site observability finding as a new sentence: "the suppressed NCC/SPAK regulatory phosphosites sit at abs_effect_percentile ≥ 99.1 of the phosphoproteome — the discordance lives in the most-confidently-measured sites, not in the low-coverage tail."
- The Results closing paragraph gets a new sentence: "adding per-channel missingness as a third stratum dimension to the matched-null engine does not shift any per-pathway q-value enough to change a layer assignment; the RNA→protein discordance is not explained by detectability bias."
- Discussion gets a brief deferred-work paragraph naming Modules 1 and 4 as the largest remaining novelty gains (formal deconvolution; non-kidney specificity).

### Tests & reproducibility

- All tests pass: `pytest tests/test_v11_rna_protein_propagation.py tests/test_v11_observability_audit.py -v` → 13 passed.
- All 11 fixture-locked headline numbers in `tests/fixtures/v11_layer_specificity_numbers.tsv` reproduce exactly from the on-disk outputs.
- Run manifests (`data/results/run_20260606_v11_layer_specificity/manifests/*.json`) carry input file SHA256s and parameters for both modules.
- Modules 2 + 3 are deterministic given the locked seed (20260606 / 20260607).

<a id="v11-gate0-negative-control-search-2026-06-07"></a>

> **Source:** `docs/v11_gate0_negative_control_search_2026-06-07.md` · **Status:** historical

## v11 Module 4 — Gate 0 verdict: non-kidney matched multi-omic spaceflight data

Date: 2026-06-07
Author context: companion to docs/v11_novelty_extensions_implementation_plan_2026-06-06.md §5

### Question
Does NASA OSDR / GeneLab host a publicly-available dataset with matched RNA-seq + proteomics (ideally + phosphoproteomics) from the **same mouse animals** in a **non-kidney tissue**, suitable as a negative-control tissue contrast against OSD-462?

### Verdict
**CONDITIONAL PASS — one strong candidate (OSD-105) and one secondary (OSD-173) exist; viability depends on platform compatibility checks that require downloading the workbooks.**

### Candidate matrix

| OSD ID | Tissue | Mission | RNA-seq | Proteomics | Phospho | Same-animal match | n (FLT/GC) | Verdict |
|---|---|---|---|---|---|---|---|---|
| **OSD-105** | TA muscle | RR-1 (37d, female C57BL/6J, 16wk) | yes | yes (mass-spec; platform unconfirmed) | unconfirmed | yes (12 mice total) | 6 / 6 | **Primary candidate** |
| OSD-104 | SOL muscle | RR-1 | yes | NO | NO | — | 6 / 6 | Rejected (no protein layer) |
| OSD-99 | Multiple RR-1 tissues | RR-1 | viability check | viability check | viability check | — | — | Supporting only (not a primary dataset) |
| OSD-173 | Liver? | TBD | TBD | TBD | TBD | TBD | TBD | Secondary — needs verification |
| OSD-488 | Female SOL | RR-1 | Ca²⁺ reuptake data only | — | — | — | 4 / 4 | Not relevant |

### Confirmed properties of OSD-105 (from search hits)
- RR-1 NASA Validation Flight, female C57BL/6J mice flown 37 days
- Bulk RNA-seq present
- Mass-spectrometry-based proteomics present
- Bisulfite-seq methylation present (not used here)
- 6 spaceflight + 6 ground control animals (matched at the same-animal level across modalities)
- Documented as part of the RR-1 multi-omics bio-banked tissue program

### Open compatibility questions (must check by downloading the workbook before running Module 4)
1. **Is the proteomics TMT-based or label-free?** OSD-462 is TMT 2-plex with scaled S/N intensities. If OSD-105 is label-free (LFQ), the matching logic in `src/multiomics/osd462_anchor.py` (per-plex within-plex differencing, per-channel median centering) does not directly transfer. A LFQ pipeline would need a separate flight-effect estimator; the matched-null engine is platform-agnostic so the per-pathway statistic stays comparable.
2. **Is there phosphoproteomics?** Most likely NO (RR-1 publications focus on proteomics + methylation). If absent, Module 4 reduces to RNA→protein propagation only — no phospho carry can be tested.
3. **Is the proteomics matched to the RNA-seq at the per-animal level?** Need to confirm sample IDs cross-reference.
4. **Strain & age comparability vs OSD-462.** OSD-462 = RR-10 (need to confirm strain/age). RR-1 = C57BL/6J × 16wk × 37d flight. Mission differences are real and limit interpretation; Module 4 is framed as "is the kidney decoupling generic to mouse spaceflight multi-omics?" not "RR-10 vs RR-10," so different missions are acceptable but must be flagged.

### Recommendation
- **Proceed with Module 4 conditionally**, scoped narrowly to OSD-105 vs OSD-462 RNA→protein propagation (Module 2 statistic). Phospho specificity is out of scope unless OSD-105 phospho is confirmed.
- **Do this verification step before downloading**: query the OSDR study page for the assay/file manifest. If the protein workbook header mentions "TMT" or "iTRAQ" the existing TMT parser may be reusable with header overrides; if it says "LFQ" / "intensity" / "iBAQ," a thin LFQ flight-effect estimator must be added before the Module 2 pipeline can run on it.
- **If TMT and same-animal matching both confirmed**, this is a genuine specificity contrast and the manuscript can elevate the discordance from "kidney shows X" to "X is kidney-specific (vs muscle)."
- **If LFQ but otherwise compatible**, run the contrast but document the platform-difference limitation explicitly; cross-platform specificity is still informative ("kidney protein discordance is larger than muscle protein discordance under each platform's matched null").
- **If neither compatibility check passes**, document the limitation per the plan and stop. The negative finding (matched non-kidney TMT spaceflight multi-omics is rare to nonexistent) is itself reportable.

### Sources
- Multiple confirming references to RR-1 quadriceps/gastrocnemius/TA matched RNA+protein+epigenomic data across catalog.data.gov listings.
- npj Microgravity 2023 "Explainable machine learning identifies multi-omics signatures of muscle response to spaceflight in mice" — integrates these datasets and is the closest published analog to our v11 propagation framing.
- NASA OSDR (https://osdr.nasa.gov) — direct study page renders client-side and is not WebFetch-accessible; manual or API-based verification is required to lock the compatibility matrix above.

<a id="v11-perturbation-triangulation-analysis"></a>

> **Source:** `docs/v11_perturbation_triangulation_analysis.md` · **Status:** historical

## V11 Perturbation Triangulation Analysis

### Purpose

This analysis was added to ask whether public perturbation datasets can move the
manuscript closer to the unresolved mechanistic question:

> Why is WNK-SPAK-NCC regulatory phosphorylation suppressed in mouse spaceflight kidney?

The existing v11 manuscript already showed that flight-suppressed OSD-462
whole-kidney phosphosites are enriched among parent genes that are DCT1-high in
a native DCT reference. That result refines the lesion toward DCT1-prioritized
parent genes, but it does not identify the upstream signal that suppresses the
WNK-SPAK-NCC pathway.

The perturbation-triangulation pass therefore asked whether the spaceflight
signature resembles any public mechanistic reference:

- potassium/chloride-WNK regulation
- vasopressin/cAMP signaling
- injury-repair remodeling
- KLHL3/CUL3-mediated WNK turnover

The goal was not to prove mechanism. The goal was to decide whether any public
perturbation gives a strong enough match to become a main mechanistic result, or
whether the manuscript should report the public-data ceiling clearly and use the
results to motivate additional experimental data.

### Decision Rule

The highest-priority test was GSE228367 low-potassium DCT anti-alignment.

Low potassium normally activates the DCT/NCC-WNK adaptive program. Spaceflight
shows suppression of NCC/SPAK/WNK regulatory phosphorylation. Therefore, a strong
negative alignment between the low-K DCT response and the spaceflight DCT
transport signature would support a potassium/chloride-like DCT deactivation or
failed low-K adaptation hypothesis.

The planned decision rule was:

| Low-K result | Action |
| --- | --- |
| Strong anti-alignment, cosine less than -0.3, CI excluding zero, and target genes moving oppositely | Promote low-K anti-alignment to a primary mechanistic result alongside DCT1 enrichment. |
| Weak, unstable, or null anti-alignment | Treat low-K as mechanism-triage evidence, not a primary result. Move emphasis to parent-protein-normalized phosphosite enrichment and spatial prediction. |

### Analysis Stack

| Priority | Analysis | Main question | Output role |
| --- | --- | --- | --- |
| 1 | GSE228367 low-K DCT anti-alignment | Does spaceflight oppose the native DCT low-potassium adaptive program? | Mechanism triage; possible primary result if strong. |
| 2 | OSD-462 occupancy-normalized phosphosite effects | Does DCT1-high parent-gene enrichment survive parent-protein normalization? | Main robustness upgrade to H2. |
| 3 | GSE269622 IRI DCT transport spatial check | Does injury-repair remodeling co-occur with DCT transport suppression in DCT-adjacent spatial niches? | Spatial prediction/context. |
| 4 | PXD001729 dDAVP/mpkDCT phosphoproteomics | Does the flight phosphosite lesion resemble vasopressin/cAMP remodeling? | Secondary reference; expected to be weak. |
| 5 | KLHL3/CUL3/WNK turnover check | Is there public evidence for KLHL3/CUL3-mediated WNK turnover? | Future-data rationale. |

### Branch 1: GSE228367 Low-K DCT Anti-Alignment

#### Why this was done

GSE228367 is the most relevant public transcriptomic perturbation for the
upstream WNK-SPAK-NCC question because it profiles native DCT-enriched nuclei
under normal potassium and potassium-restricted conditions. If spaceflight
suppression of NCC/SPAK/WNK reflects altered potassium/chloride sensing, then
the spaceflight DCT transport program might oppose the canonical low-K DCT
activation response.

#### Inputs

- `data/external/dct_reference/GSE228367/GSE228367_RAW.tar`
  - GEO raw archive containing filtered 10x matrices:
    - `NK1`, `NK2`, `NK3`
    - `KD1`, `KD2`, `KD3`
- `data/results/run_20260526_v11_dct1_phospho_mediation/dct_prior/gse228367_dct1_vs_dct2_de.tsv`
  - Native DCT1/DCT2 prior used to define DCT1-prior and DCT2-prior gene subsets.
- `data/results/run_20260522_osd462_anchor/osd462_anchor/osd462_flight_effects.tsv`
  - OSD-462 RNA flight effect vector.
- `data/results/run_20260519_000547_2500g/contrast_vectors/mechanism_axis/tubulointerstitial_state/lar_reversal/lar_reversal_gene_scatter.tsv`
  - RRRM-2 ISS-T RNA flight effect vector.
- `data/results/run_20260522_regulator_activity/rna_effects/OSD513_gene_stat.tsv`
  - OSD-513 RNA flight statistic vector.

#### How it was done

The six GSE228367 filtered 10x matrices were loaded, library-size normalized,
log-transformed, and summarized as sample-level pseudobulk mean expression.

For each gene:

```text
lowK_effect_g = mean(log-normalized expression in KD1-KD3)
              - mean(log-normalized expression in NK1-NK3)
```

The low-K vector was compared with each spaceflight RNA vector using:

- cosine similarity
- Spearman correlation
- bootstrap confidence intervals by resampling genes

The comparisons were run across:

- all genes overlapping the DCT prior
- DCT1-prior top-decile genes
- DCT2-prior top-decile genes
- DCT1-prior top-quartile genes
- DCT2-prior top-quartile genes
- focused DCT/WNK transport target genes

The focused transport target set was:

```text
Slc12a3, Stk39, Oxsr1, Wnk1, Wnk4, Kcnj10, Kcnj16,
Clcnkb, Bsnd, Klhl3, Cul3, Ppp1ca, Ppp1r1a, Calb1
```

#### Main results

The strongest biologically relevant signal was in the 14 transport target genes,
but it did not meet the pre-specified primary-result threshold.

| Spaceflight vector | Gene subset | Cosine | 95% CI | Spearman rho | q | Interpretation |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| OSD-462 RNA | transport targets, n=14 | -0.286 | -0.752 to 0.458 | -0.420 | 0.218 | Directional anti-alignment, not decisive |
| RRRM-2 ISS-T RNA | transport targets, n=14 | -0.311 | -0.780 to 0.325 | -0.341 | 0.306 | Directional anti-alignment, not decisive |
| OSD-513 RNA | transport targets, n=14 | -0.146 | -0.768 to 0.506 | -0.169 | 0.695 | Weak |

For OSD-462 RNA, 10 of the 14 focused DCT/WNK genes moved opposite the low-K
response, including `Slc12a3`, `Wnk1`, `Klhl3`, and `Cul3`. However, the small
target-gene set had wide bootstrap intervals, and most individual low-K effects
were not FDR-significant in the three-versus-three pseudobulk design.

#### Interpretation

The low-K comparison gives partial directional support at the DCT/WNK target
gene level, but it should not be promoted to a primary mechanism claim. The
clean manuscript wording is:

> A native DCT low-potassium reference showed directional anti-alignment with
> the spaceflight DCT/WNK target-gene signature, but the effect was not stable
> enough to identify potassium/chloride-WNK regulation as the upstream mechanism.

#### Output files

- `data/results/run_20260526_v11_dct1_phospho_mediation/perturbation/lowk_dct_pseudobulk_effects.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/perturbation/lowk_dct_alignment_summary.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/perturbation/lowk_target_gene_table.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/perturbation/lowk_dct1_dct2_specificity.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/perturbation/lowk_alignment_verdict.json`

### Branch 2: OSD-462 Parent-Protein-Normalized Phosphosite Effects

#### Why this was done

The main v11 H2 claim is that flight-suppressed whole-kidney phosphosites are
enriched among DCT1-high parent genes, especially in the DCT1 top decile.

A reviewer could ask whether this is just parent protein abundance. To address
that directly, each phosphosite flight effect was normalized against the flight
effect of its parent protein.

#### Inputs

- `data/results/run_20260526_v11_dct1_phospho_mediation/dct_prior/osd462_phosphosite_dct1_prior.tsv`
  - OSD-462 phosphosite effects with DCT1/DCT2 parent-gene priors and parent
    protein flight effects.

#### How it was done

For each phosphosite:

```text
occupancy_effect_s = phosphosite_flight_effect_s
                   - parent_protein_flight_effect_g
```

This is a parent-protein-normalized robustness metric. It is not a direct
biochemical phosphorylation stoichiometry measurement, because it uses
whole-kidney TMT protein and phosphosite effect estimates rather than direct
site occupancy.

DCT1 enrichment was then retested for:

- DCT1 top-decile parent genes
- DCT1 top-quartile parent genes
- nominal p < 0.05 suppressed sites
- strict q < 0.10 suppressed sites
- anchor-gene-excluded sensitivity
- NCC-site-excluded sensitivity
- single-site-per-gene sensitivity

#### Main results

This was the strongest new result from the triangulation pass.

| Analysis | DCT1 subset | OR | 95% CI | q |
| --- | --- | ---: | ---: | ---: |
| occupancy p < 0.05 | top decile | 1.52 | 1.36 to 1.70 | 3.73e-12 |
| occupancy p < 0.05 | top quartile | 1.17 | 1.06 to 1.28 | 0.00113 |
| strict q < 0.10 | top decile | 1.61 | 1.42 to 1.82 | 3.73e-12 |
| strict q < 0.10 | top quartile | 1.21 | 1.08 to 1.34 | 0.000683 |
| exclude anchor genes | top decile | 1.51 | 1.34 to 1.69 | 9.75e-12 |
| exclude NCC sites | top decile | 1.51 | 1.35 to 1.69 | 9.75e-12 |
| single-site per gene | top decile | 1.50 | 1.19 to 1.90 | 8.42e-4 |

Target-site examples:

| Site | Raw phosphosite effect | Parent protein effect | Occupancy-normalized effect |
| --- | ---: | ---: | ---: |
| `Slc12a3/NCC Thr53` | -0.851 | +0.089 | -0.940 |
| `Slc12a3/NCC Thr65` | -0.790 | +0.089 | -0.879 |
| `Slc12a3/NCC Thr68` | -0.794 | +0.089 | -0.883 |
| `Slc12a3/NCC Thr89` | -0.930 | +0.089 | -1.019 |
| `Stk39/SPAK Ser366` | -0.520 | +0.081 | -0.601 |
| `Stk39/SPAK Ser383` | -0.793 | +0.081 | -0.874 |

#### Interpretation

This supports the statement:

> The DCT1 top-decile enrichment of flight-suppressed whole-kidney phosphosites
> persists after parent-protein normalization.

This is stronger than the original enrichment result because it directly
addresses the possibility that the DCT1 signal is trivially explained by parent
protein abundance.

The wording should still avoid saying "DCT1 phosphoproteomics" or "cell of
origin." The result is still parent-gene-prioritized whole-kidney
phosphoproteomics.

#### Output files

- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_occupancy/h2_occupancy_site_effects.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_occupancy/h2_occupancy_dct1_enrichment.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_occupancy/h2_occupancy_target_sites.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_occupancy/h2_occupancy_verdict.json`

### Branch 3: GSE269622 IRI Spatial DCT Transport Check

#### Why this was done

The existing v11 spatial-reference analysis showed that the spaceflight bulk RNA
state resembles late injury/repair spatial programs in an external IRI Visium
atlas. That helped with context, but it did not ask whether DCT transport
suppression occurs in those spatial neighborhoods.

This branch asked whether external IRI repair niches show DCT transport
suppression in DCT-adjacent regions.

#### Inputs

- `data/external/spatial_reference/GSE269622_Visium/`
  - Visium Space Ranger archives for:
    - sham
    - 4 h IRI
    - 12 h IRI
    - day 2 IRI
    - day 14 IRI
    - week 6 IRI
- Existing marker definitions in `src/v11/spatial_reference_projection.py`

#### How it was done

For each Visium spot, a DCT transport score was computed as the mean standardized
expression of:

```text
Slc12a3, Stk39, Wnk1, Wnk4, Oxsr1,
Kcnj10, Kcnj16, Clcnkb, Bsnd, Calb1
```

Spots were grouped into:

- all spots
- DCT-marker-high spots
- DCT-adjacent spots
- non-DCT-adjacent spots
- marker-enriched injured tubule, fibroblast/interstitial, endothelial, immune,
  and fibro-inflammatory repair niches

DCT-adjacent spots were defined as spots located near DCT-marker-high spots, but
not themselves in the DCT-marker-high top quartile.

#### Main results

Late IRI showed lower DCT transport score in DCT-adjacent spots compared with
sham DCT-adjacent spots:

| Spatial group | Timepoint | Difference versus sham | p | Spots |
| --- | --- | ---: | ---: | ---: |
| DCT-adjacent spots | day 14 | -0.0436 | 0.0050 | 932 vs 1134 |
| DCT-adjacent spots | week 6 | -0.0344 | 0.0182 | 1574 vs 1134 |

In contrast, DCT-marker-high spots showed higher DCT transport score at day 14
and week 6:

| Spatial group | Timepoint | Difference versus sham | p |
| --- | --- | ---: | ---: |
| DCT-marker-high spots | day 14 | +0.199 | 2.25e-15 |
| DCT-marker-high spots | week 6 | +0.132 | 2.70e-9 |

#### Interpretation

The spatial-reference result should be framed carefully:

> In an external IRI Visium atlas, late repair-stage DCT-adjacent neighborhoods
> showed lower DCT transport score, while DCT-marker-high spots retained or
> increased DCT transport score. This suggests a testable spatial prediction:
> future spaceflight kidney sections should determine whether DCT/NCC-WNK loss
> is intrinsic to DCT cells, concentrated in DCT-adjacent repair neighborhoods,
> or both.

This is not spaceflight spatial validation. It is a spatial reference that makes
the future experiment more concrete.

#### Output files

- `data/results/run_20260526_v11_dct1_phospho_mediation/spatial_reference/visium_dct_transport_by_niche.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/spatial_reference/visium_dct_transport_timepoint_summary.tsv`
- `data/results/run_20260526_v11_dct1_phospho_mediation/spatial_reference/visium_dct_transport_spot_scores.tsv.gz`
- `data/results/run_20260526_v11_dct1_phospho_mediation/spatial_reference/visium_dct_transport_verdict.json`

### Branch 4: PXD001729 dDAVP/mpkDCT Phosphoproteomics

#### Why this was included

PXD001729 is a cultured DCT-lineage phosphoproteomic dataset after acute dDAVP
stimulation. It is relevant because vasopressin/cAMP can regulate distal nephron
transport signaling, but it is not native kidney tissue and not spaceflight.

#### Result

The shared phosphosite map was too limited to support a strong vasopressin/cAMP
mechanism:

- shared single phosphosites: 60
- shared transport-target phosphosites: 0
- missing transport targets included:
  - `Slc12a3`
  - `Stk39`
  - `Oxsr1`
  - `Wnk1`
  - `Wnk4`
  - `Klhl3`
  - `Cul3`

#### Interpretation

The dDAVP/mpkDCT reference does not currently explain the OSD-462 spaceflight
transporter phosphosite lesion.

#### Output files

- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_pxd/h2_pxd001729_ddavp_antialignment_verdict.json`
- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_pxd/pxd001729_osd462_shared_phosphosites.tsv`

### Branch 5: KLHL3/CUL3/WNK Turnover

#### Why this was included

WNK kinases can be regulated by KLHL3/CUL3-mediated degradation. If public
OSD-462 data contained useful KLHL3/CUL3/WNK abundance, phosphorylation, or
ubiquitin-remnant evidence, it might distinguish WNK turnover from ionic/osmotic
suppression.

#### Result

- KLHL3 Ser433 was not detected in the OSD-462 targeted phosphosite table.
- Public OSD-462 does not include ubiquitinomics.
- Current public data cannot distinguish KLHL3/CUL3-mediated WNK turnover from
  ionic/osmotic WNK-SPAK suppression.

#### Interpretation

This remains a future-data question. A real test would need DCT-enriched protein
or phosphoprotein data, WNK protein turnover readouts, ubiquitin-remnant data, or
targeted perturbation.

#### Output files

- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_klhl3/h2_klhl3_cul3_interpretation.md`
- `data/results/run_20260526_v11_dct1_phospho_mediation/h2_klhl3/h2_klhl3_cul3_effects.tsv`

### Figure Output

A compact perturbation-triangulation figure was generated:

- `data/results/run_20260526_v11_dct1_phospho_mediation/figures/v11/v11_perturbation_triangulation.png`
- `data/results/run_20260526_v11_dct1_phospho_mediation/figures/v11/v11_perturbation_triangulation.pdf`

Panels:

| Panel | Content |
| --- | --- |
| A | Low-K DCT response versus OSD-462, OSD-513, and RRRM-2 RNA vectors. |
| B | Focused DCT/WNK target-gene direction heatmap. |
| C | Parent-protein-normalized DCT1 enrichment odds ratios. |
| D | IRI Visium DCT transport score by timepoint and spatial context. |

### Runner Integration

The following modules were added to the v11 phase in `src/run_all_phases.py`:

```text
src.v11.perturbation_gse228367_lowk
src.v11.h2_occupancy_normalized_phospho
src.v11.spatial_dct_transport_check
src.v11.perturbation_triage_summary
```

The full v11 dry-run command successfully lists these steps:

```bash
./venv/bin/python -m src.run_all_phases \
  --v11-only \
  --skip-r \
  --dry-run \
  --run-id run_20260526_v11_dct1_phospho_mediation
```

### Final Interpretation

The latest triangulation pass changes the manuscript in three ways.

First, it prevents overclaiming. The obvious potassium/chloride-WNK public
reference does not cleanly explain the spaceflight phenotype. Low-K DCT
anti-alignment is directional for transport targets but not stable enough to
serve as a primary mechanistic result.

Second, it strengthens H2. Parent-protein-normalized phosphosite effects remain
enriched among DCT1 top-decile parent genes. This directly addresses the concern
that DCT1 enrichment is merely a parent protein abundance artifact.

Third, it sharpens the spatial prediction. External IRI Visium data suggest that
late repair-stage DCT-adjacent neighborhoods can show lower DCT transport score.
That makes the future spaceflight spatial experiment clearer: test whether
DCT/NCC-WNK suppression is DCT-intrinsic, DCT-adjacent remodeling-associated, or
both.

The manuscript should therefore emphasize:

> Spaceflight-associated whole-kidney phosphosite suppression remains enriched
> among DCT1-high parent genes after parent-protein normalization. Public
> perturbation references do not identify a single upstream WNK-suppressing
> mechanism, but low-K DCT and IRI spatial references generate testable
> mechanistic and spatial predictions for future animal-matched spaceflight
> kidney experiments.

<a id="v11-reviewer-ready-revision-packet"></a>

> **Source:** `docs/v11_reviewer_ready_revision_packet.md` · **Status:** historical

## V11 Reviewer-Ready Revision Packet

### A. Title Options And Chosen Title

Title options considered:

1. Cross-omic decoupling and DCT1-high parent-gene phosphosite enrichment in mouse spaceflight kidney
2. Recurrent RNA remodeling and DCT1-high phosphosite subset enrichment in mouse spaceflight kidney
3. DCT1-high phosphosite subset enrichment within recurrent mouse spaceflight kidney remodeling
4. RNA remodeling and regulatory phosphosite suppression in mouse spaceflight kidney

Chosen title:

**Cross-omic decoupling and DCT1-high parent-gene phosphosite enrichment in mouse spaceflight kidney**

Rationale: this states the two central results and makes clear that the DCT1 result is parent-gene enrichment in whole-kidney phosphoproteomics.

### B. Revised Abstract

The revised abstract is now structured in four moves:

1. Prior work established NCC/SPAK/WNK dephosphorylation; this study asks what public cross-cohort and multi-omic data add around that phenotype.
2. Cross-cohort RNA recurrence and matched OSD-462 protein-abundance decoupling.
3. OSD-462 phosphoproteomic anchor plus DCT1 top-decile parent-gene enrichment, including parent-protein and compartment-score adjustment.
4. Exploratory mediation and spatial-reference analyses are hypothesis-generating, not causal or localizing.

Key numbers preserved:

- OSD-462/RRRM-2 RNA pathway-vector cosine 0.87, 95% CI 0.65-0.90.
- KSEA SPAK/OSR1 z = -6.31 and WNK z = -4.12.
- DCT1 top-decile enrichment OR 1.51, q = 1.13e-11.
- Full parent-protein and compartment-score model top-decile enrichment OR 1.30, q = 0.00158.

### C. Revised Main-Text Outline

1. Introduction
2. Methods
   - Datasets and study roles
   - RNA preprocessing and gene-set scoring
   - Cross-cohort recurrence analysis
   - Matched OSD-462 multi-omic analysis
   - DCT1/DCT2 reference prior and phosphosite enrichment
   - Parent-protein and composition-aware sensitivity models
   - Kinase activity and regulator analyses
   - Exploratory mediation and spatial-reference analyses
   - Statistics, multiple testing, and reproducibility
3. Results
   - A recurrent matrix/endothelial-high and DCT-low RNA response appears across mouse kidney spaceflight cohorts
   - OSD-462 shows RNA-protein decoupling
   - DCT identity and compartment scores suggest that the bulk DCT-low signal partly reflects remodeling context
   - Flight-suppressed phosphosites are enriched among DCT1-high parent genes
   - DCT1 top-decile enrichment persists after adjustment
   - Exploratory mediation links remodeling scores to NCC regulatory phosphorylation but cannot prove causality
   - Spatial, network, live-return, TLR4, and aging analyses provide context and boundaries
4. Discussion
   - Main finding
   - Relationship to prior work
   - Meaning of the DCT1-high parent-gene result
   - Remodeling versus transporter suppression
   - Context and boundary analyses
   - Limitations
   - Future experiments
5. Conclusion

### D-G. Section Revisions

Introduction:

- Removed internal v10/v11 framing.
- Removed framework-heavy prose.
- Established the problem in normal scientific terms: prior phenotype, open context question, bulk RNA ambiguity, matched multi-omic testing, and DCT1-high parent-gene enrichment.

Methods:

- Consolidated into nine conventional subsections.
- Removed state-space equations and de-branded ECM/DCT visualization as ordinary gene-set scoring.
- Replaced “pre-registered” with “specified before computing the protein and phosphoprotein flight effects.”
- Described KSEA as a pathway-level coherence check, not an independent discovery.

Results:

- Reordered around the main biological spine.
- Moved network/LAR/TLR4/aging/spatial inventories into compressed boundary/context language.
- Preserved all key negative results.

Discussion and Limitations:

- Rewritten around reviewer concerns: prior work, DCT1 reference-prior meaning, composition caveats, mediation limits, spatial-reference limits, and future experiments.

### H. Renamed And De-Branded Terms

| Previous wording | Revised wording |
|---|---|
| Tubulointerstitial state-space analysis | ECM and DCT transport score visualization |
| State score Ri | ECM-minus-DCT score or remodeling score |
| Recurrent remodeling-axis construction | Cross-cohort recurrent RNA score |
| Mechanism scoring | Curated gene-set scoring |
| Evidence ladder | Claim hierarchy or evidence hierarchy |
| Phenotype anchoring | Comparison to measured NCC regulatory phosphorylation |
| Causal-skeleton framework language | Exploratory mediation analysis |
| Live-return attenuation/divergence analysis | ISS-terminal versus live-return contrast |
| Gate PASS | Met the recurrence criterion, or report the cosine/CI directly |
| Tier-1 phenotype | Measured phosphoproteomic endpoint |
| DCT1-anchored mechanism | DCT1-high parent-gene subset enrichment |

### I. Claims Audit

| Claim | Evidence | Allowed wording | Forbidden wording | Placement |
|---|---|---|---|---|
| Recurrent RNA remodeling | RRRM-2, OSD-513, OSD-462 RNA; OSD-462/RRRM-2 cosine 0.87 | Recurrent matrix/endothelial-high and DCT-low RNA response | Universal spaceflight kidney signature | Main |
| RNA-protein decoupling | OSD-462 matched RNA/protein; protein concordance null | RNA context does not translate cleanly to protein abundance | RNA proves matrix protein deposition or transporter loss | Main |
| NCC/SPAK/WNK phospho suppression | OSD-462 phosphosites; total NCC flat; KSEA negative | Transporter lesion resolves at regulatory-phosphorylation layer | Newly discovered NCC dephosphorylation | Main |
| DCT1 enrichment | GSE228367 prior mapped to OSD-462 whole-kidney phosphosite parent genes | DCT1-high parent-gene subset enrichment | DCT1-specific phosphoproteomics; DCT1 cell of origin | Main |
| Composition-aware robustness | Full model OR 1.30, q=0.00158 | Persists after parent-protein and bulk-compartment adjustment | Deconfounded; independent of composition; deconvolved | Main |
| Continuous DCT1 model | Continuous/interaction models weak | No broad continuous DCT1-gradient support | Smooth DCT1-reference suppression gradient | Main |
| Mediation | Exploratory matched OSD-462 paths | Consistent with remodeling-linked hypothesis | Endothelial remodeling mediates or drives NCC dephosphorylation | Main short; details supplement |
| Spatial reference | GSE269622/GSE269719 IRI atlas | External spatial contextualization | Spatial validation/localization of spaceflight lesion | Main short; details supplement |
| Network candidates | No OSD-462 protein/phosphoprotein enrichment | Exploratory and negative boundary | Network-derived mechanism | Supplement |
| LAR/TLR4/aging | Secondary analyses | Context and boundaries | Core mechanism | Supplement or brief main |
| PXD001729 | DCT-lineage phosphoproteome; anti-alignment null | Plausibility and coverage boundary | Vasopressin anti-alignment mechanism | Supplement or brief main |
| KLHL3/CUL3 | No ubiquitinomics/coverage | Future mechanism not resolved here | KLHL3/CUL3 turnover shown | Discussion/future |

### J. Analyses/Figures Moved Or Demoted To Supplement

Detailed or secondary material now belongs in the companion results compendium/supplement:

- Full WGCNA module tables and LIONESS/node2vec candidate lists.
- Detailed LAR vector geometry and age-stratified reversal diagnostics.
- OSD-253 TLR4/control-scenario tables.
- External aging-axis projection details.
- Full spatial Visium timepoint/niche tables and Xenium annotation inventory.
- PXD001729 shared-site tables and anti-alignment diagnostics.
- KLHL3/CUL3 coverage boundary checks.
- Artifact/run manifest tables.

### K. Final Checklist

- No causal overclaim: confirmed.
- No DCT1-specific overclaim: confirmed.
- No spatial validation overclaim: confirmed.
- No deconvolution overclaim: confirmed.
- No unnecessary framework language: greatly reduced.
- Key numbers preserved: confirmed.
- Negative results preserved: confirmed.
- Manuscript compiles: confirmed after LaTeX build.

<a id="v11-dct2-score-hardening-2026-07-10"></a>

> **Source:** `docs/v11_dct2_score_hardening_2026-07-10.md` · **Status:** historical

## DCT2-leaning enrichment — score-robustness hardening pass (2026-07-10)

> **Reconciliation note (added same day):** the specificity matched-permutation p reported below (0.016) came from a quick sandbox harness with collapsed strata and is **over-optimistic**. The committed purpose-built run `run_20260709_v11_dct2_specificity_enrichment` is authoritative and gives **log2_ratio matched-perm p = 0.062 (borderline)**, mean_difference 0.010, detection_aware 0.003, rank_average 0.61, plus an abundance-adjusted parent-gene logistic that is **non-significant under every score** (p 0.05–0.27). Net reconciled reading: the DCT2 effect size is modest and stable across scores (Fisher OR 1.3–1.85), but it does **not** cleanly survive a pure-specificity permutation. `manuscript_v12.tex` uses the committed conservative numbers, not the 0.016 below.

### Question
The load-bearing DCT2/CNT-leaning result (matched-permutation survival, manuscript OR 1.70,
p=0.017) is built on `dct1_enrichment_score = mean_expr_dct1 - mean_expr_dct2` — a raw
mean-expression **difference**, i.e. abundance-scaled, not specificity. Broadly expressed
Slc8a1 (~2.8-fold DCT2) anchors the bin at -3.74 while the canonical 46-fold DCT2 marker
Trpv5 scores only -0.71. The alternative subtype scores (`log2_ratio`, `detection_aware`,
`rank_average`) exist in `dct_prior/gse228367_dct_prior_score_sensitivity.tsv` but the
enrichment/permutation were only ever run on `mean_difference`. This pass re-runs them.

### Method (reproduce-then-swap)
Rebuilt the parent-gene matched permutation from committed artifacts
(`h2_dct1_parent_gene_background.tsv`, phosphosite prior, sensitivity scores): 3,773 matched
parent genes, DCT1-top / DCT2-bottom deciles, observability strata from 3 quantile bins ×
4 covariates (site count, peptide count, parent abundance, missingness), 5,000 permutations,
seed 20260526. **Validation:** observed ORs reproduce the committed values to 3 sig figs
(DCT2 1.709 vs 1.705; DCT1 1.457 vs 1.513), confirming the harness before swapping the score.
Caveat: quantile binning collapsed to 36 non-empty strata vs the pipeline's 81, and the
reproduction runs slightly anti-conservative on the validation (DCT2 p=0.009 vs committed
0.017), so treat the alt-score p-values as approximate (~1.5–2× higher under the exact
81-strata module).

### Result

| Subtype score | DCT1-top OR | DCT1 perm p | DCT2-bottom OR | DCT2 perm p |
|---|---|---|---|---|
| mean_difference (abundance; current headline) | 1.46 | 0.088 | 1.71 | 0.009 |
| log2_ratio (pure specificity) | 1.07 | 0.341 | 1.34 | 0.016 |
| detection_aware | 1.35 | 0.182 | 1.69 | 0.014 |
| rank_average | 0.97 | 0.558 | 0.97 | 0.642 |

Row-level and parent-gene Fisher agree: under log2_ratio, DCT2 row OR 1.17 (p=7e-3),
parent-gene OR 1.30 (p=5e-3); DCT1 parent-gene OR 1.06 (p=0.29, null).

### Interpretation
1. **The DCT2 enrichment is not a pure abundance artifact.** It survives the observability-
   matched permutation under the abundance score (p=0.009), the pure-specificity log2-ratio
   score (p=0.016), and the detection-aware score (p=0.014) — 3 of 4 definitions, including the
   one that directly addresses the confound. Under log2_ratio the bin also contains the
   biologically correct markers (Trpv5, Calb1, Scnn1g/b, Nedd4l, Sgk1) rather than being
   anchored by Slc8a1.
2. **The abundance score inflates the effect size.** OR drops from 1.71 (abundance) to 1.34
   (pure specificity). The headline "OR 1.70" is abundance-inflated; the honest, specificity-
   based effect is ~1.3.
3. **DCT1 never survives** the matched permutation under any score (p=0.088–0.56) — consistent
   with the manuscript's "DCT1 attenuates" framing.
4. **Not bulletproof:** the effect is modest (OR ~1.3), the p-values are nominal single tests,
   and it collapses under `rank_average` (OR 0.97, p=0.64). The suppressed-site leading edge is
   unchanged (cytoskeletal/scaffold — Limch1, Lmo7, Phactr1, Epb41l1; 5/186 canonical ASDN).

### Recommended manuscript changes
- Report the DCT2 enrichment as **robust across subtype-scoring definitions** (mean-difference,
  log2-ratio, detection-aware), with the honest effect size (~OR 1.3 specificity to 1.7
  abundance), and disclose that `rank_average` does not support it.
- Correct the abstract / Fig 1 / Table `tab:dct2compare` "OR 1.70, p=0.017": present the
  specificity value (OR ~1.34) as primary or give the across-score range; the current single
  number is the most abundance-inflated one.
- For the exact permutation p, re-run inside the project's own module with the subtype score set
  to `log2_ratio`/`detection_aware` (swap in `build_gse228367_dct_prior.R` /
  `h2_*` enrichment) under the native 81-strata design.
- Keep the cytoskeletal leading-edge disclosure.

### Bottom line
The DCT2/CNT-leaning claim's **footing now roughly matches its (High) novelty**: a modest
(OR ~1.3) but permutation-robust, specificity-confirmed enrichment — no longer defensible only
on an abundance-scaled bin. It can be promoted responsibly if the effect size is reported
honestly and the rank-average failure is disclosed.

<a id="manuscript-v11-prose-audit"></a>

> **Source:** `docs/manuscript_v11_prose_audit.md` · **Status:** historical

## Prose & Tone Audit — `manuscript_v11.tex`

**Manuscript:** `latex_paper/manuscript_v11.tex` (833 lines; newest, Jun 18 2026)
**Benchmark corpus:** `transcriptomic_texts/` — space-biology, renal-physiology, and RNA-seq/methods literature
**Date:** 2026-06-19
**Scope:** Where the manuscript's *way of presenting findings and methods* departs from the register of the surrounding literature — editorializing, authorial affect, promotional method language, rhetorical/colloquial constructions. Numbers, citations, and scientific content were **not** changed.

---

### 1. Bottom line

The manuscript is, overall, written at or above field standard: dense, careful, heavily hedged, and methodologically explicit. The tone problems are **localized and few** — they cluster almost entirely in the Results/Discussion sentences that frame the surprising DCT2 result, exactly where you flagged them. There is no systemic register problem; there is a recurring **habit of telling the reader how to feel about a result** ("unexpectedly," "provocative," "the informative part," "deliberately strong") rather than stating the result and letting the statistics carry it.

Twenty-one passages are flagged below. Six are **High** severity (clear departures from field register), nine **Medium**, six **Low**. All have been corrected in the manuscript; see §6 for the applied edits.

---

### 2. The field-norm benchmark (why these are flagged)

I characterized the register of the surrounding literature directly from the reference PDFs, with emphasis on **how authors mark a surprising or counterintuitive result**. Word-frequency across three representative papers (the central citation plus two space-biology/biology papers):

| Marker | Siew 2024 *Nat Commun* (16,145 w) | npj Microgravity review (8,780 w) | BMC Biol 2025 (5,388 w) |
|---|---|---|---|
| unexpectedly | 0 | 0 | 0 |
| surprisingly | 0 | 0 | 0 |
| strikingly | 0 | 0 | 0 |
| provocative | 0 | 0 | 0 |
| notably | 1 | 1 | 3 |
| interestingly | 1 | 3 | 0 |

**Reading of the norm.** Published work in this subfield essentially *never* editorializes surprise with "unexpectedly/surprisingly/strikingly/provocative." When a result is flagged at all, it is with a sparing, low-key marker ("notably," "interestingly") — on the order of one per several thousand words — and findings are otherwise presented with neutral observational verbs: *"we observed incidences of thrombotic microangiopathy…,"* *"…again consistent with remodelling"* (Siew 2024). The convention is to report the effect and its statistic and let the reader judge salience.

Against that baseline, the manuscript's two uses of **"unexpectedly,"** its **"the more provocative half,"** and its **"deliberately strong negative"** are genuine outliers — not because the words are wrong in English, but because they import an authorial-affect register the target journals don't use. This is the concrete basis for your instinct that the flagged sentences read as "unprofessional."

---

### 3. High-severity flags (clear departures; fix strongly advised)

#### A1 — line 415, Results §"Flight-suppressed phosphosites…" (lead sentence) — *your example*
> "…they concentrate in the parent genes that define distal-nephron identity, and—**unexpectedly**—the signal that holds under the most stringent observability-matched permutation is the DCT2-leaning extreme, **not** the canonical DCT1 anchors."

**Issue.** Two problems stacked: (i) "unexpectedly" editorializes the author's surprise into a results statement; (ii) the em-dash–bracketed single adverb ("—unexpectedly—") is a dramatization device that the field register avoids in Results. The contrast "X, not Y" also reads as rhetorical emphasis.
**Field norm.** State the contrast neutrally; surprise, if relevant, belongs in the Discussion as a measured observation, not mid-Results.
**Rewrite (applied).** "…and the signal that holds under the most stringent observability-matched permutation is the DCT2-leaning extreme **rather than** the canonical DCT1 anchors."

#### A2 — line 606, Conclusion (final sentence) — *your example*
> "…and would clarify the DCT2-leaning signal that, **unexpectedly**, is the most permutation-robust part of the enrichment."

**Issue.** Same editorializing adverb, now closing the paper — the most register-sensitive sentence in the manuscript.
**Rewrite (applied).** "…and would clarify the DCT2-leaning signal, **which** is the most permutation-robust part of the enrichment."

#### A3 — line 555, Discussion §"The distal-nephron subtype-prior signal…"
> "The DCT2-leaning result is **the more provocative half**: the canonical NCC/SPAK/WNK anchors are DCT1-leaning, yet the DCT2-leaning bin is the one that survives observability-matched permutation."

**Issue.** "the more provocative half" is the strongest affect marker in the paper and has zero analogue in the benchmark corpus. It characterizes the result for the reader instead of stating it.
**Rewrite (applied).** "**Although** the canonical NCC/SPAK/WNK anchors are DCT1-leaning, it is the DCT2-leaning bin that survives observability-matched permutation."

#### A4 — line 500, Results §"Network, cross-species…"
> "This is a **deliberately strong negative**—it shows that the phosphoproteomic signal is not merely recovering network-hub genes, and that the network method did not **manufacture the result** by routing through highly connected nodes."

**Issue.** Two markers: "deliberately strong negative" is self-praise of one's own design; "manufacture the result" is loaded, faintly defensive, and informal. Reviewers read self-congratulatory method language as a yellow flag.
**Rewrite (applied).** "This **negative control indicates** that the phosphoproteomic signal is not merely recovering network-hub genes, and that the network method did not **produce** the result by routing through highly connected nodes."

#### A5 — line 318, Results §"OSD-462 shows RNA-protein mismatch"
> "**The consequence is concrete: a reader with only the RNA data would infer** that matrix-remodeling proteins accumulate in the spaceflight kidney, which the protein layer does not show."

**Issue.** Addressing a hypothetical "reader" is an essayistic/rhetorical move, not a Results register; "The consequence is concrete" is informal emphasis.
**Rewrite (applied).** "**The practical consequence is specific: RNA data alone would suggest** that matrix-remodeling proteins accumulate in the spaceflight kidney, which the protein layer does not show."

#### A6 — line 557, Discussion
> "The calcium machinery is **the weakest link**: \gene{Trpv5} and \gene{Calb1} sit in the bin by expression but contribute no suppressed phosphosites…"

**Issue.** "the weakest link" is an idiom/colloquialism out of register for a Discussion of evidence strength.
**Rewrite (applied).** "The calcium machinery is **the least-supported component**: …"

---

### 4. Medium-severity flags (register slips; fix recommended)

#### B1 — line 423, Results
> "…at parent-gene level (OR 1.82, q=…), and—**notably**—under the same matched parent-gene permutation that DCT1 fails…"

**Issue.** "notably" is itself within field frequency, but the em-dash dramatization "—notably—" over-emphasizes. The OR and *p* already mark salience.
**Rewrite (applied).** Remove the em-dash insertion: "…at parent-gene level (OR 1.82, q=…), and under the same matched parent-gene permutation that DCT1 fails…"

#### B2 — line 576, Discussion §"Remodeling versus transporter suppression"
> "…formalize an observation that is **biologically interesting on its own**: animals with higher endothelial/remodeling scores tended to have lower NCC regulatory phosphorylation."

**Issue.** "interesting on its own" tells the reader the observation is interesting.
**Rewrite (applied).** "…formalize **a consistent observation**: animals with higher endothelial/remodeling scores tended to have lower NCC regulatory phosphorylation."

#### B3 — line 529, Discussion §"Main interpretation"
> "**The divergence is the informative part**—the RNA and protein layers systematically diverge while phosphorylation aligns…"

**Issue.** Part of a repeated "informative" framing device (see B4–B5). Labeling your own finding "the informative part" is editorial.
**Rewrite (applied).** "**This divergence is itself the central finding:** the RNA and protein layers systematically diverge while phosphorylation aligns…"

#### B4 — line 318, Results
> "Against that baseline **the informative result is pathway-specific**…"

**Issue.** "informative" used as an editorial signpost (one of four occurrences across the paper).
**Rewrite (applied).** "Against that baseline **the substantive result is pathway-specific**…"

#### B5 — line 487, Results §"Public perturbation references…"
> "Two references that might have named an upstream mechanism were coverage-limited, **but informatively so**. … **The informative result is the negative one**…"

**Issue.** Two more "informative" signposts in two sentences.
**Rewrite (applied).** "…were coverage-limited, **but the gap is itself informative**. … **The salient result is the negative one**…" (varies the wording and breaks the repetition).

#### B6 — line 500, Results
> "Three further comparisons were **factual checks**: live-return vectors attenuated…"

**Issue.** "factual checks" is vague/idiosyncratic (all analyses are presumably factual). The sentence's own closing clause calls them "boundary conditions."
**Rewrite (applied).** "Three further comparisons served as **boundary-condition checks**: …"

#### B7 — line 340, Results
> "An orthogonal method sharing no inputs with the targeted analysis thus reaches the same WNK axis, **extending the result rather than restating it**."

**Issue.** "extending … rather than restating it" editorializes the contribution.
**Rewrite (applied).** "…thus reaches the same WNK axis, **providing independent support**."

#### B8 — line 423, Results
> "…which is what lets a whole-kidney phosphoproteome **speak to** a specific nephron segment."

**Issue.** "speak to" is colloquial; given the whole-kidney caveat, a precise verb is also safer.
**Rewrite (applied).** "…which is what allows a whole-kidney phosphoproteome to **implicate** a specific nephron segment." (matches the title verb, "implicate").

#### B9 — line 606, Conclusion (opening sentence)
> "This analysis **changes how a bulk RNA spaceflight kidney signal should be read**."

**Issue.** Grand opening claim; field register prefers a measured statement of what the results indicate.
**Rewrite (applied).** "These results **refine how a bulk RNA spaceflight kidney signal should be interpreted**."

---

### 5. Low-severity flags (optional polish; applied where unobtrusive)

| # | Line | Text | Issue | Action |
|---|---|---|---|---|
| C1 | 423 | "The DCT2-leaning bin **is the one that** strengthens where DCT1 attenuates." | "is the one that" is conversational | → "The DCT2-leaning bin **strengthens** where DCT1 attenuates." (applied) |
| C2 | 555 | "…the DCT2-leaning bin **is the one that survives**…" | same construction | folded into A3 rewrite (applied) |
| C3 | 559 | "A candidate upstream signal is now testable **rather than simply open**." | mild editorial flourish | left as-is (borderline; acceptable) — *no change* |
| C4 | 529 | "…the present analysis **adds what that endpoint alone could not show**." | faintly promotional | left as-is (defensible contribution statement) — *no change* |
| C5 | 296 | "This whole-panel agreement **is driven primarily by** the remodeling pathways." | fine; flagged only for completeness | *no change* |
| C6 | 340 | "**The strongest independent corroboration came from** the unbiased kinome-wide screen." | mild superlative; acceptable as it is quantified immediately after | *no change* |

---

### 6. Edits applied to `manuscript_v11.tex`

All rewrites in §3–§5 (those marked "applied") were made directly in `latex_paper/manuscript_v11.tex`. Each edit:

- changes only the editorializing/colloquial wording;
- preserves every number, *p*/*q* value, odds ratio, `\citep{}`, `\gene{}` macro, math, and em-dash markup elsewhere in the sentence;
- preserves sentence meaning and the scientific claim.

Net effect on the paper: "unexpectedly" → 0 occurrences (was 2); "provocative," "deliberately strong," "manufacture," "weakest link," "factual checks" → removed; the "informative" signpost reduced from 4 to 1; two em-dash adverb dramatizations removed; one reader-addressing construction neutralized. The 14 affected sentences keep their meaning and citations.

A self-documenting list of the exact before/after strings is in §3–§4 above.

---

### 7. Patterns worth keeping in mind (for future drafts)

1. **Let the statistic mark salience.** When an OR and a permutation *p* are already in the sentence, "unexpectedly/notably/provocative" is redundant and shifts register. The reference corpus does this consistently.
2. **Surprise belongs in the Discussion, stated plainly.** "Counterintuitively, the bin that survives permutation is the DCT2-leaning one" is acceptable *once* in Discussion; the same word twice (Results lead + Conclusion close) reads as a tic.
3. **Avoid characterizing your own design** ("deliberately strong," "the informative part," "manufacture the result"). State what the control shows; reviewers supply the adjectives.
4. **Don't address the reader.** "A reader with only the RNA data would infer…" → "RNA data alone would suggest…".
5. **Em-dash single-adverb insertions** ("—unexpectedly—", "—notably—") are an emphasis device; the field uses them rarely and not in Results.

None of this touches the science, the hedging discipline (which is excellent), or the methods register (which is strong throughout).

<a id="manuscript-v12-prose-audit"></a>

> **Source:** `docs/manuscript_v12_prose_audit.md` · **Status:** historical

## Final-draft prose audit — `manuscript_v12` (version / pipeline "artifact" language)

**Manuscript:** `latex_paper/manuscript_v12.tex` (875 lines; = the Google Doc `manuscript_v12`, verified verbatim on the flagged passages, and = `manuscript_v12.docx`).
**Date:** 2026-07-23
**Scope:** A *different* axis from the June 2026 audit (`manuscript_v11_prose_audit.md`), which removed editorializing/affect ("unexpectedly," "provocative") — all of those fixes carried into v12 cleanly. This pass targets the register problem you flagged now: places where the paper **refers to itself as a software version/draft** or **describes its own outputs as engineering artifacts** ("emitted with the v11 run artifacts," "v11 baseline artifacts," "the project pipeline," "sheets," "Draft v12"), and a few **clumsy, notes-like sentences** (the RRRM-2 "design is the richest" example). These read like an internal build log, not a final manuscript. **No numbers, statistics, citations, or scientific claims are changed** in any rewrite below.

The guiding principle, same as before: a published paper describes *what was done and where the data live*, never *which internal run produced the file*. The reference for "how to write this" is the paper's own strong Methods register (e.g. §2.5, §2.6) and the Siew 2024 / npj Microgravity house style — neither ever names a run folder or a `.py` module inside a sentence.

---

### 1. Bottom line

The science and hedging are unchanged and strong. The problem is a thin but pervasive layer of **provenance/tooling vocabulary** that leaked from the repo into the prose. It clusters in three predictable places — the title page, the Methods reproducibility sentences, and the two supplementary-pointer sentences you quoted — plus one genuinely clumsy cohort-description sentence.

**26 items** are flagged, grouped by type. The single highest-impact fix is the smallest: the **title page literally says "Draft v12"** (§3.1). After that, the recurring tells are the word **"emitted"** (3×), the token **"v11"** in visible prose (5 sentences + 1 table caption), two leaked **`run_20260709`** IDs, inline **`src/v11/*.py`** paths mid-sentence, and the **"the project pipeline / repository preprocessing pipeline / run artifacts"** family. Fixing the ~15 High/Medium items removes essentially all of the "prototype" feel.

A ready-to-run find/replace table is in §7, and a note on the Google-Doc-vs-source workflow is in §8.

---

### 2. Severity key

- **High** — visibly marks the paper as a draft/build artifact to any reader (title page, "emitted," "v11 analysis," leaked run IDs). Fix strongly advised.
- **Medium** — tooling register a reviewer will notice as informal; not a draft-marker per se. Fix recommended.
- **Low** — consistency/polish; optional.

---

### 3. HIGH — self-references to a draft version or internal run

#### 3.1 — line 56, title page — *the most visible one*
> `\date{Draft v12, July 2026}`

**Issue.** The title page announces the document as a numbered internal draft. This is the first thing a reader (or reviewer, or the Google-Doc viewer) sees, and it undercuts "final."
**Rewrite.** `\date{July 2026}` — or, if you want to signal preprint status, `\date{Preprint, July 2026}`.

#### 3.2 — line 672, Table S1 caption
> "Multiple-testing families used in the **main v11 analysis**."

**Issue.** "v11 analysis" names an internal manuscript version as if it were the study.
**Rewrite.** "Multiple-testing families used in the **main analysis**."

#### 3.3 — line 198, Methods §2.3 — *your example*
> "…the frozen member lists, pathway-family labels, leave-one-family recurrence check, and paired pathway bootstrap **are emitted with the v11 run artifacts**."

**Issue.** Triple tell: "emitted" (a program writes files), "v11 run artifacts" (internal version + build vocabulary), and "frozen member lists" (engineering jargon for a pinned list).
**Rewrite.** "…the member lists, pathway-family labels, leave-one-family recurrence check, and paired pathway bootstrap **are provided in the companion results compendium and project repository**."
*(Point it at whatever actually holds them — Supplementary Information if you add a table, otherwise the compendium/repo. "frozen" → dropped; "emitted" → "provided.")*

#### 3.4 — line 240, Methods §2.4 — *your example*
> "**Raw-workbook** TMT QC summaries of channel medians and missingness **are emitted** for protein, single-position phosphosite, and composite phosphosite **sheets with the v11 baseline artifacts**."

**Issue.** "Raw-workbook," "emitted," "sheets," and "v11 baseline artifacts" together read as a spreadsheet-export note.
**Rewrite.** "**TMT quality-control summaries of channel medians and missingness for the protein, single-position phosphosite, and composite phosphosite tables are reported in the Supplementary Information.**"

#### 3.5 — line 234, Methods §2.4
> "(median and maximum per-channel missing fraction 0.0 across plexes and conditions **in the emitted QC summary**)"

**Issue.** "emitted QC summary."
**Rewrite.** "(median and maximum per-channel missing fraction 0.0 across plexes and conditions; **Supplementary Information**)".

#### 3.6 — line 474, Results §"…subtype-prior extremes" — leaked run ID + code variable
> "Because **`dct1_enrichment_score`** is a raw mean-expression difference… we re-derived the DCT2-leaning bin under three alternative subtype scores and re-ran the parent-gene enrichment and matched permutation **(run_20260709; Table 6, lower block)**."

**Issue.** A monospace code variable name (`dct1_enrichment_score`) and a raw internal run ID (`run_20260709`) inside a Results sentence.
**Rewrite.** "Because **the DCT1 enrichment score** is a raw mean-expression difference… we re-derived the DCT2-leaning bin under three alternative subtype scores and re-ran the parent-gene enrichment and matched permutation **(Table 6, lower block)**."

#### 3.7 — line 492, Table 6 sub-caption — leaked run ID
> "*DCT2-leaning bin re-scored under alternative subtype scores **(run_20260709)**; DCT2 OR is Fisher…*"

**Issue.** Same `run_20260709` in a table caption.
**Rewrite.** Delete "(run_20260709)": "*DCT2-leaning bin re-scored under alternative subtype scores; DCT2 OR is Fisher…*"

#### 3.8 — line 244, Methods §2.4 — inline module paths mid-sentence
> "Detectability robustness was assessed by extending the matched stratum with a per-gene missing-fraction bin and rerunning the same tests **(`src/v11/rna_protein_propagation.py`, `src/v11/observability_audit.py`)**."

**Issue.** Two source-file paths embedded in a Methods sentence. Method belongs in prose; file paths belong in Data & Code Availability (where they are already listed).
**Rewrite.** End the sentence at "…rerunning the same tests." (Optionally "…rerunning the same tests (Data and Code Availability).")

#### 3.9 — line 638, Discussion §"Open novelty extensions" — inline repo doc path
> "Both, with their pre-registered nulls, are documented in **`docs/v11_layer_specificity_execution_summary_2026-06-07.md`**."

**Issue.** A repo markdown path (with an internal date-stamped filename) dropped into Discussion prose.
**Rewrite.** "Both, with their pre-registered nulls, are **specified in the project repository (Data and Code Availability)**."

#### 3.10 — line 651, Author Contributions
> "…maintained the source code **and run artifacts**."

**Issue.** "run artifacts."
**Rewrite.** "…maintained the **analysis code and computational pipeline**." (or simply "…maintained the source code.")

---

### 4. MEDIUM — software/pipeline register in Methods

#### 4.1 — line 336, Methods §2.10 (reproducibility sentence)
> "Analyses were implemented in **the project Python/R pipeline** with versioned configuration files, **run manifests**, tests, and scripted figure generation. Detailed **run identifiers** and secondary outputs are **archived in the repository** and companion results compendium."

**Issue.** Reads like a repo README: "the project pipeline," "run manifests," "run identifiers," "archived in the repository." The reproducibility content is worth keeping; the devops vocabulary is not.
**Rewrite.** "Analyses were implemented in **Python and R** with versioned configuration files and scripted figure generation, under automated tests. **Run identifiers and secondary outputs are available in the project repository and the companion results compendium (Data and Code Availability).**"

#### 4.2 — line 196, Methods §2.3
> "Primary RRRM-2 analyses used **the project residualized expression matrix** and matched metadata **generated by the repository preprocessing pipeline**."

**Issue.** "the project … matrix," "the repository preprocessing pipeline."
**Rewrite.** "Primary RRRM-2 analyses used **a residualized expression matrix** and matched metadata **produced by a standardized preprocessing workflow** (Data and Code Availability)."

#### 4.3 — line 300, Methods §2.7
> "KSEA was implemented **in the project pipeline** against the atlas rather than via a packaged tool."

**Issue.** "in the project pipeline" adds nothing and lowers register.
**Rewrite.** "KSEA was implemented **directly against the atlas** rather than via a packaged tool."

#### 4.4 — "emitted" residual sweep
"emitted" appears 3× (lines 198, 234, 240 — all handled in §3.3–3.5). After those edits, confirm zero remaining: the word should not appear in the final manuscript. It is the single most reliable "software wrote this" tell.

---

### 5. MEDIUM/LOW — clumsy or notes-like phrasing

#### 5.1 — line 168, Methods §2.1 — *your example (the RRRM-2 sentence)*
> "RRRM-2/OSD-771 served as the primary RNA-seq cohort **because its design is the richest**: it spans young and old female C57BL/6NTac mice **across ISS terminal dissection, live animal return, flight, habitat ground control, vivarium, and basal contexts**, supporting within-mission flight-versus-habitat-control contrasts and age stratification **that the other cohorts do not**."

**Issue.** "its design is the richest" is a colloquial value-judgment; the middle is an ungoverned pile-up of six comma-separated contexts that reads like a data-dictionary dump; "that the other cohorts do not" is clipped.
**Rewrite (journal register, facts unchanged).** "RRRM-2/OSD-771 served as the primary RNA-seq cohort because it has **the most comprehensive design**: it profiles young and old female C57BL/6NTac mice across **multiple mission contexts — ISS terminal dissection, live-animal return, flight, habitat ground control, vivarium, and basal —** and so **uniquely supports** within-mission flight-versus-habitat-control contrasts together with **age stratification not available in the other cohorts**."

#### 5.2 — line 55, title page — affiliation
> `\affil{Independent research manuscript}`

**Issue.** "Independent research manuscript" is not an affiliation; it describes the document, not the author.
**Rewrite.** `\affil{Independent researcher}` (or your actual affiliation / city).

#### 5.3 — lines 336, 343, 442, 512, 541, 545, 558, 657, 755 — "compendium" naming is inconsistent
Nine references to the supplementary document, in three different forms: **"companion results compendium"** (5×), **"companion compendium"** (3×), **"the compendium"** (1×).

**Issue.** A final paper names its supplement once and consistently. Three spellings read as unfinished.
**Rewrite.** Pick one label and use it everywhere. Recommended: **"the companion results compendium"** on first mention, **"the compendium"** thereafter — or, if it is really your supplement, standardize to **"Supplementary Information / Supplementary Data."**

#### 5.4 — lines 328, 558, 683 — `\code{sig_info}` in prose; line 529 — `\code{brms}`
Monospace code identifiers (`sig_info`, a CMap metadata field; `brms`, an R package) set inside sentences.

**Issue.** Minor register slip; monospace tokens read as code, not method.
**Rewrite.** `sig_info` → "the CMap signature metadata" (keep the term once in parentheses if needed). `brms` → "a full Bayesian multilevel model" (drop the package name, or keep it in parentheses: "…rather than a full structural equation or Bayesian multilevel (brms) model").

#### 5.5 — lines 306, 529 — "SEM" unexpanded
"SEM" is used at line 306 and 529 without expansion.
**Rewrite.** First use (line 306): "…rather than a full **structural equation model (SEM)**." Then "SEM" is fine.

---

### 6. Source-only housekeeping (invisible in the Google Doc, but marks the draft)

These do **not** appear in the rendered PDF/Doc, so they are not why the paper *reads* unfinished — but they are draft-markers in the source worth clearing before you call v12 final.

- **line 168** — trailing LaTeX comment: `% CONFIRM OSD-102/OSD-163 accessions, strains, and that both are kidney RNA-seq before finalizing.` This is an open TODO against a factual claim in Table 1 (OSD-102 = F/C57BL/6J; OSD-163 = BALB/c). Resolve the fact, then delete the comment.
- **Figure filenames** — many figures are `v11_*.pdf` (e.g. `v11_cross_layer_heatmap.pdf`, `v11_dct1_vs_dct2_evidence_ladder.pdf`) and `\graphicspath` points at `run_20260526_v11_dct1_phospho_mediation/…`. Invisible to readers, but if you ever share the source or a figure bundle, the "v11/run_2026…" names reappear. Optional: rename on final.
- **`src/v11/` code paths in Data & Code Availability (line 657)** — these are *real* file locations, so listing them there is legitimate (unlike the inline uses in §3.8–3.9). The only oddity is the "v11" directory name in a v12 paper. This is a repo-rename decision, not a prose fix — leave as-is unless you want to rename the directory and update the paths.

---

### 7. Find / replace quick table (visible-prose items)

| # | Sev | Find (current) | Replace (suggested) | Line |
|---|-----|----------------|---------------------|------|
| 1 | High | `Draft v12, July 2026` | `July 2026` | 56 |
| 2 | High | `the main v11 analysis` | `the main analysis` | 672 |
| 3 | High | `are emitted with the v11 run artifacts` | `are provided in the companion results compendium and project repository` | 198 |
| 4 | High | `frozen member lists` | `member lists` | 198 |
| 5 | High | `Raw-workbook TMT QC summaries … sheets with the v11 baseline artifacts` | `TMT quality-control summaries … tables are reported in the Supplementary Information` | 240 |
| 6 | High | `in the emitted QC summary` | `; Supplementary Information` | 234 |
| 7 | High | `` `dct1_enrichment_score` `` | `the DCT1 enrichment score` | 474 |
| 8 | High | `(run_20260709; Table…` | `(Table…` | 474 |
| 9 | High | `(run_20260709)` | *(delete)* | 492 |
| 10 | High | inline `src/v11/…py, …py` in §2.4 | *(delete; already in Data & Code Availability)* | 244 |
| 11 | High | `documented in docs/v11_layer_specificity_execution_summary_2026-06-07.md` | `specified in the project repository (Data and Code Availability)` | 638 |
| 12 | High | `and run artifacts` (Author Contributions) | `and computational pipeline` | 651 |
| 13 | Med | `the project Python/R pipeline … run manifests … archived in the repository` | `Python and R … under automated tests … available in the project repository` | 336 |
| 14 | Med | `the project residualized expression matrix … the repository preprocessing pipeline` | `a residualized expression matrix … a standardized preprocessing workflow` | 196 |
| 15 | Med | `implemented in the project pipeline against the atlas` | `implemented directly against the atlas` | 300 |
| 16 | Med | `because its design is the richest: … contexts, … that the other cohorts do not` | see §5.1 rewrite | 168 |
| 17 | Low | `Independent research manuscript` | `Independent researcher` | 55 |
| 18 | Low | `companion compendium` / `the compendium` (mixed) | standardize to one label | 343,545,558,755,541 |
| 19 | Low | `\code{sig_info}` / `\code{brms}` | de-monospace / expand | 328,529,558,683 |
| 20 | Low | `SEM` (first use) | `structural equation model (SEM)` | 306 |

---

### 8. Workflow note (important)

The Google Doc `manuscript_v12` is an **uploaded copy** of the `.docx`, which was built from `manuscript_v12.tex`. Editing the Doc in Drive and editing the source are two different things:

- **To fix the paper for real,** edit `latex_paper/manuscript_v12.tex`, rebuild the PDF/`.docx`, and re-upload — the Google Doc will **not** update on its own.
- Editing the Doc text directly in Drive would fix only that copy and would drift from the source.

I can apply every §3–§5 rewrite directly to `manuscript_v12.tex` (preserving all numbers, `\citep{}`, `\gene{}`, and math, exactly as the June audit did) on your go-ahead. The only judgment call is where the three "provided in…" pointers (§3.3, §3.4, §3.5) should aim — Supplementary Information vs. the companion compendium vs. the repository — since that depends on which of those you're treating as the paper's formal supplement.

---

# Part: LayerScore and methods-paper planning (retired)

<a id="layerscore-literature-review-2026-07-19"></a>

> **Source:** `docs/layerscore_literature_review_2026-07-19.md` · **Status:** historical

## LayerScore and spaceflight-kidney literature review

**Date:** 2026-07-19  
**Scope:** repository-wide review of the v12 biology manuscript, LayerScore preregistration, source/configuration files, tests, and `data/results/` outputs  
**Catalog size:** 111 distinct, DOI-bearing papers: 37 biology, 40 statistics/methodology, and 34 future-direction papers  
**DOI policy:** every DOI below was checked against Crossref metadata; ambiguous records were separately checked against the publisher or PubMed/PMC. Dataset DOIs, preprints, corrections, books, and papers without a DOI were not counted.

### Executive synthesis

The repository now contains two related but scientifically distinct projects.

1. **The v12 biology paper** argues that the reproducible bulk-RNA response to mouse kidney spaceflight is matrix/endothelial-high and DCT/NCC-WNK-low, while matched OSD-462 RNA and protein effects are weakly coupled and the most interpretable distal-nephron signal resolves at regulatory phosphorylation. The DCT2/CNT-leaning extension is a modest parent-gene prioritization from whole-kidney phosphoproteomics, not cell-resolved localization.
2. **LayerScore** is a proposed pathway-level decision procedure for locating a response across RNA, protein, and phosphoprotein layers. Its methodological identity is the distinction between a supported absence of protein carriage and insufficient evidence, implemented through observability-matched nulls, equivalence testing, and explicit abstention.

The literature therefore has to do four jobs simultaneously: establish spaceflight renal physiology; explain mouse distal-nephron, WNK-SPAK/OSR1-NCC, cell-composition, and injury/repair biology; justify every inferential component already used or planned; and identify validation systems that can turn LayerScore from a kidney-specific scoring workflow into a general method.

#### Important citation corrections found during this review

- The v12 bibliography assigns da Silveira et al. the DOI `10.1016/j.cell.2020.10.005`. That DOI resolves to an unrelated SARS-CoV-2 rhesus-macaque paper. The correct DOI for *Comprehensive Multi-omics Analysis Reveals Mitochondrial Stress as a Central Biological Hub for Spaceflight Impact* is [10.1016/j.cell.2020.11.002](https://doi.org/10.1016/j.cell.2020.11.002).
- The two entries currently marked “confirm pages/doi” can be completed: Christensen et al., *Renal and sympathoadrenal responses in space*, [10.1053/ajkd.2001.27758](https://doi.org/10.1053/ajkd.2001.27758); Drummer et al., *Water and sodium balance in space*, [10.1053/ajkd.2001.27765](https://doi.org/10.1053/ajkd.2001.27765).
- Pietrzyk et al., *Renal stone formation among astronauts* (2007), and Cockett et al., *Astronautical urolithiasis* (1962), appear not to have registered article DOIs. They remain historically useful but are outside this DOI-only catalog.

### What the repository and results require the literature to cover

| Repository object or result | What the literature must support | Principal catalog blocks |
|---|---|---|
| OSD-771, OSD-513, OSD-253, OSD-102, OSD-163 RNA recurrence | Mission, strain, sex, arm, control-scenario, and tissue-state heterogeneity; contrast-level rather than raw-expression pooling | B01-B13, B30-B33, M31-M33, F05, F33 |
| Five-cohort matrix/ECM recurrence; weak transport recurrence | Fibrosis/remodeling, endothelial/stromal expansion, bulk-composition dilution, and heterogeneity-aware meta-analysis | B02, B05, B33, M18-M20, M31-M33 |
| OSD-462 RNA-protein mismatch | Baseline mRNA-protein coupling limits, assay observability, missingness, matched nulls, and direction-aware pathway effects | M34-M40, F15, F28-F29 |
| NCC/SPAK/WNK regulatory-site suppression with flat parent protein | DCT physiology, WNK-SPAK/OSR1-NCC regulation, potassium/chloride sensing, parent-adjusted phosphoregulation, and functional-site annotation | B14-B29, M28-M30, F16-F20 |
| DCT1/DCT2 and DCT2/CNT prior enrichment | Native subtype atlases, gradient rather than hard-marker biology, parent-gene dependence, abundance/detection effects, and whole-kidney localization limits | B14, B29-B33, F05, F34 |
| Composition-aware and parent-normalized sensitivities | Deconvolution, surrogate/batch effects, paired models, clustered dependence, and missing-data mechanisms | M15-M20, M39-M40 |
| Cross-OSDR contrast-vector framework | Stability gating, shrinkage covariance, bootstrap/permutation uncertainty, cosine/projection geometry, and meta-analysis | M04-M10, M14, M21-M25, M31-M33 |
| LayerScore `rna_only_supported` versus `indeterminate` | TOST equivalence, smallest effect size of interest, regression dilution/errors-in-variables, observability, and abstention | M11-M13, M37-M40 |
| LayerScore simulation and real-data validation | Known-truth simulation, large matched multi-omics benchmarks, positive-control perturbations, tissue specificity, and causal follow-up | F01-F34 |

### Statistical structure observed in the repository

This map is descriptive of the implemented and preregistered analysis, not a claim that every branch has passed its gate.

| Analysis layer | Implemented or planned procedure | Literature anchors |
|---|---|---|
| RNA preprocessing | DESeq2/VST, limma/edgeR resources, within-study standardization, SVA and technical-covariate residualization | M01-M03, M15-M17 |
| Composition | MuSiC plus orthogonal deconvolution/NNLS; agreement gating; residualized pathway effects | M18-M20 |
| Network construction | Ledoit-Wolf shrinkage, frozen top-k backbone, LIONESS sample-specific edges, WGCNA modules | M14, M21-M22 |
| Exploratory geometry | node2vec/PecanPy embeddings, multi-seed stability, generalized Procrustes alignment | M23-M25 |
| Contrast geometry | Aging and flight vectors; weighted/unweighted projection slope, cosine, residual fraction, and resolution hierarchy | M09-M10, M13-M14, M39 |
| Uncertainty | Stratified full-pipeline bootstrap (`B=2000`), stratified permutation (`K=5000`), plus-one empirical p-values, stability gates | M08-M10 |
| Multiplicity | BH/BY FDR; selective-family Benjamini-Bogomolov logic for predeclared families | M04-M07 |
| Gene sets/regulators | Standardized-mean panels, GSEA/camera context, Fisher/logistic enrichment, KSEA, decoupleR/PROGENy | M26-M30 |
| Cross-cohort synthesis | Within-study effects, DerSimonian-Laird random effects, I-squared, signed Stouffer, leave-one-out checks | M31-M33 |
| LayerScore RNA-protein estimands | Sign-oriented carriage and through-origin slope, matched on abundance, peptide count, missingness, and RNA-effect precision | M34-M40 |
| Supported absence | TOST equivalence inside a preregistered assay-scale margin; no “non-significant = absent” shortcut | M11-M12 |
| Phosphoregulation | Paired phosphosite-minus-parent-protein modeling; parent-observable scope; functional-site annotation | M28-M30, F16-F20 |

### Results-folder audit and claim boundaries

The audit covered 4,481 nonempty result files, including 2,155 TSV tables, 1,431 NumPy arrays, 407 PNG figures, 191 JSON records, and 69 PDFs. The following outputs most directly determine the literature priorities and the permissible claim language.

| Result branch | Result observed | Consequence for interpretation and literature |
|---|---|---|
| Cross-OSDR recurrence | Across five cohorts, the 17-gene matrix/ECM set has signed Stouffer p = 0.000703 and median I-squared = 63.8%; the 15-gene DCT/NCC/WNK set has p = 0.187, median I-squared = 73.3%, and unstable leave-one-out sign. | The matrix program is the stronger recurrent RNA result. The transport result is mechanistically important in OSD-462 but should not be described as a uniform pan-mission RNA signature. See `cross_osdr_recurrence/recurrence_meta_verdict.json`; M31-M33. |
| Cross-layer propagation | Among 11 predeclared pathways with 10,000 matched null draws, no pathway receives a calibrated forward RNA-to-protein label. TLR4/innate and ECM are labeled `protein_inverted_calibrated`; DCT/NCC/WNK, broad tubular transport, and S1P are RNA-to-phospho candidates. | This is evidence for layer specificity, not a general claim that flight RNA never propagates to protein. Observability, small pathway counts, and protein missingness are central. See `run_20260606_v11_layer_specificity/propagation/rna_protein_propagation_summary.tsv`; M34-M40. |
| NCC regulatory phosphosites | Several Slc12a3 sites are strongly suppressed (site effects approximately -0.79 to -0.93) while the mapped parent-protein effect is +0.089. | The clearest distal-nephron evidence is regulatory phosphorylation rather than total NCC abundance. Parent subtraction strengthens the contrast but does not estimate occupancy. See `h2_occupancy/h2_occupancy_site_effects.tsv`; B18-B24 and F16-F19. |
| Parent-normalized subtype-prior enrichment | DCT1 top-decile enrichment: OR = 1.522, q = 1.04e-11. DCT2-bottom comparator: OR = 1.324, q = 4.27e-6. | The result supports a distal-nephron prior but not DCT1 exclusivity. Both comparator directions must remain visible. See `h2_occupancy/h2_occupancy_verdict.json`; B14 and B29-B33. |
| Composition-aware sensitivity | Adjusted top-decile enrichment passes, while the full continuous and site-fixed interaction tests fail at FDR 0.10. | Claim a robust enriched subset, not a broad continuous DCT1 gradient. Animal-level bulk composition scores may also lie on the causal path. See `h2_composition_adjusted/h2_composition_aware_verdict_single.json`; M18-M20 and F30-F31. |
| DCT2/CNT-leaning score definitions | Mean-difference OR = 1.769, permutation p = 0.0102; detection-aware OR = 1.847, p = 0.0030; log2-ratio OR = 1.328, p = 0.0624; rank-average OR = 1.000, p = 0.606. | Enrichment is modest and score-definition-sensitive. It is a parent-gene prioritization result, not cell-resolved localization. See `run_20260709_v11_dct2_specificity_enrichment/dct2_score_definition_enrichment.json`; B14, B29-B33, F06-F14. |
| External spatial reference | The best Visium timepoint match is week 6 IRI, cosine = 0.801 across 11 pathways. Xenium supplies 1,374,915 cells but only a 299-gene targeted panel. | This is injury/repair contextualization, not spatial validation of a spaceflight lesion. See `spatial_reference/spatial_reference_projection_verdict.json`; B33 and F06-F12. |

### Category 1 — Biology (37 papers)

#### A. Direct spaceflight-kidney, astronaut physiology, and system-wide spaceflight biology

**B01. Siew et al., *Cosmic kidney disease: an integrated pan-omic, physiological and morphological study into spaceflight-induced renal dysfunction*.** The indispensable comparator and external anchor for OSD-462 transporter dephosphorylation, nephron remodeling, stone risk, and radiation injury. [DOI](https://doi.org/10.1038/s41467-024-49212-1)

**B02. Finch et al., *Spaceflight causes strain-dependent gene expression changes in the kidneys of mice*.** Directly supports strain-dependent lipid, ECM, and TGF-beta responses and the need to treat OSD-102/OSD-163-style cohorts as heterogeneous replications. [DOI](https://doi.org/10.1038/s41526-025-00465-0)

**B03. Chouker et al., *Impact of spaceflight on endocrine, metabolic and kidney function: current evidence, open issues, and potential countermeasures*.** Current integrative review for RAAS, metabolism, kidney physiology, countermeasures, and knowledge gaps. [DOI](https://doi.org/10.1186/s12915-025-02471-w)

**B04. Olde Engberink et al., *The kidney, volume homeostasis and osmoregulation in space: current perspective and knowledge gaps*.** Best broad physiological source for fluid redistribution, sodium/water handling, osmoregulation, and renal evidence boundaries. [DOI](https://doi.org/10.1038/s41526-023-00268-1)

**B05. Hammond et al., *Effects of Space Flight on Mouse Liver versus Kidney: Gene Pathway Analyses*.** Early direct mouse-kidney transcriptome study and a useful same-animal tissue-comparison precedent for LayerScore H2. [DOI](https://doi.org/10.3390/ijms19124106)

**B06. Hayashi et al., *Bone mineral loss damages renal tubules in mice*.** Links actual microgravity, bone resorption, FGF23/phosphaturia, and tubular injury, adding a bone-kidney mechanism complementary to the primary renal-transport interpretation. [DOI](https://doi.org/10.1038/s42003-026-09603-0)

**B07. Liakopoulos et al., *The kidney in space*.** Foundational review of renal structural and functional effects of weightlessness; useful for historical framing but should be paired with newer data. [DOI](https://doi.org/10.1007/s11255-012-0289-7)

**B08. Drummer et al., *Water and sodium balance in space*.** Primary source for diminished intake/output and altered sodium-water balance during flight. [DOI](https://doi.org/10.1053/ajkd.2001.27765)

**B09. Grigoriev et al., *Water and electrolyte studies during long-term missions onboard the space stations SALYUT and MIR*.** Long-duration cosmonaut evidence for endocrine, electrolyte, and renal adaptation and postflight readaptation. [DOI](https://doi.org/10.1007/BF00189308)

**B10. Smith et al., *Men and Women in Space: Bone Loss and Kidney Stone Risk After Long-Duration Spaceflight*.** Sex-aware human evidence connecting skeletal demineralization with urinary stone risk. [DOI](https://doi.org/10.1002/jbmr.2185)

**B11. Garrett-Bakelman et al., *The NASA Twins Study*.** Human multi-omic and urinary/physiological context for the repository’s exploratory human-concordance work; n-of-one limitations must remain explicit. [DOI](https://doi.org/10.1126/science.aau8650)

**B12. Afshinnekoo et al., *Fundamental Biological Features of Spaceflight*.** Cross-system synthesis establishing shared stress, immune, mitochondrial, and molecular features of spaceflight. [DOI](https://doi.org/10.1016/j.cell.2020.10.050)

**B13. da Silveira et al., *Comprehensive Multi-omics Analysis Reveals Mitochondrial Stress as a Central Biological Hub for Spaceflight Impact*.** Supports the oxidative-stress/mitochondrial context and demonstrates cross-tissue, cross-species multi-omic integration. [DOI](https://doi.org/10.1016/j.cell.2020.11.002)

**B34. Christensen et al., *Renal and sympathoadrenal responses in space*.** Primary evidence for altered natriuretic responses, renin, sympathetic activity, and renal fluid handling in flight. [DOI](https://doi.org/10.1053/ajkd.2001.27758)

**B35. Drummer et al., *Vasopressin, Hypercalciuria and Aquaporin - The Key Elements for Impaired Renal Water Handling in Astronauts?*.** Mechanistic bridge between water handling, AQP2, vasopressin, and hypercalciuria. [DOI](https://doi.org/10.1159/000064111)

**B36. Pastushkova et al., *Detection of Renal Tissue and Urinary Tract Proteins in the Human Urine after Space Flight*.** Direct human urinary-proteome evidence relevant to translational biomarkers and the v12 urine-concordance discussion. [DOI](https://doi.org/10.1371/journal.pone.0071652)

**B37. Whitson et al., *Effect of Potassium Citrate Therapy on the Risk of Renal Stone Formation During Spaceflight*.** Countermeasure evidence and a reminder that biomolecular mechanisms should be related to operationally testable renal-risk endpoints. [DOI](https://doi.org/10.1016/j.juro.2009.07.010)

#### B. Distal-nephron, DCT/CNT, WNK-SPAK/OSR1-NCC, aldosterone, and vasopressin biology

**B14. Su et al., *Enriched Single-Nucleus RNA-Sequencing Reveals Unique Attributes of Distal Convoluted Tubule Cells*.** The direct source for the native DCT1/DCT2 reference prior used in v12; crucial for interpreting subtype gradients and marker limitations. [DOI](https://doi.org/10.1681/ASN.0000000000000297)

**B15. Subramanya and Ellison, *Distal Convoluted Tubule*.** Compact authoritative review of DCT transport, regulation, and disease; a central v12 background citation. [DOI](https://doi.org/10.2215/CJN.05920613)

**B16. McCormick and Ellison, *Distal Convoluted Tubule*.** Deeper physiology review covering DCT segmentation, electrolyte control, and WNK-NCC regulation. [DOI](https://doi.org/10.1002/cphy.c140002)

**B17. Gamba, *Molecular Physiology and Pathophysiology of Electroneutral Cation-Chloride Cotransporters*.** Foundational transporter biology for NCC/NKCC/KCC structure, function, and pathophysiology. [DOI](https://doi.org/10.1152/physrev.00011.2004)

**B18. Moriguchi et al., *WNK1 Regulates Phosphorylation of Cation-Chloride-Coupled Cotransporters via SPAK and OSR1*.** Establishes the core WNK-SPAK/OSR1-to-cotransporter phosphorylation cascade. [DOI](https://doi.org/10.1074/jbc.M510042200)

**B19. Vitari et al., *The WNK1 and WNK4 Protein Kinases ... Phosphorylate and Activate SPAK and OSR1*.** Independent mechanistic definition of the same kinase cascade and Gordon-syndrome context. [DOI](https://doi.org/10.1042/BJ20051180)

**B20. Richardson and Alessi, *The Regulation of Salt Transport and Blood Pressure by the WNK-SPAK/OSR1 Signalling Pathway*.** Integrates the kinase cascade with blood-pressure and salt-transport physiology. [DOI](https://doi.org/10.1242/jcs.029223)

**B21. Pacheco-Alvarez et al., *The Na+:Cl- Cotransporter Is Activated and Phosphorylated ... upon Intracellular Chloride Depletion*.** Direct basis for chloride-sensitive NCC activation and site-level phosphorylation interpretation. [DOI](https://doi.org/10.1074/jbc.M603773200)

**B22. Terker et al., *Potassium Modulates Electrolyte Balance and Blood Pressure through Effects on Distal Cell Voltage and Chloride*.** Key mechanistic source for the potassium-voltage-chloride-WNK-NCC switch used in the proposed upstream model. [DOI](https://doi.org/10.1016/j.cmet.2014.12.006)

**B23. Mukherjee et al., *Roles of WNK4 and SPAK in K+-Mediated Dephosphorylation of the NaCl Cotransporter*.** Especially relevant to v12 because it focuses on rapid NCC/SPAK dephosphorylation and DCT1-specific responses. [DOI](https://doi.org/10.1152/ajprenal.00459.2020)

**B24. Thomson et al., *WNK Bodies Cluster WNK4 and SPAK/OSR1 to Promote NCC Activation in Hypokalemia*.** Provides a subcellular mechanism and a concrete imaging endpoint for future validation. [DOI](https://doi.org/10.1152/ajprenal.00232.2019)

**B25. Boyden et al., *Mutations in Kelch-Like 3 and Cullin 3 Cause Hypertension and Electrolyte Abnormalities*.** Establishes KLHL3/CUL3 as the WNK degradation machinery; supports treating the repository’s current lack of ubiquitin/coverage evidence as a genuine gap. [DOI](https://doi.org/10.1038/nature10814)

**B26. Wilson et al., *Human Hypertension Caused by Mutations in WNK Kinases*.** Foundational genetic evidence tying WNK dysregulation to salt handling and blood pressure. [DOI](https://doi.org/10.1126/science.1062844)

**B27. Arroyo et al., *Aldosterone Paradox: Differential Regulation of Ion Transport in Distal Nephron*.** Necessary for interpreting mineralocorticoid/RAAS directionality without collapsing context-dependent potassium and volume responses. [DOI](https://doi.org/10.1152/physiol.00049.2010)

**B28. Cheng et al., *A Systems Level Analysis of Vasopressin-Mediated Signaling Networks in Kidney Distal Convoluted Tubule Cells*.** Source for PXD001729/mpkDCT phosphoproteomic context and an important warning about incomplete shared-site coverage. [DOI](https://doi.org/10.1038/srep12829)

**B29. Loffing et al., *Distribution of Transcellular Calcium and Sodium Transport Pathways along Mouse Distal Nephron*.** Anatomical basis for DCT1-to-DCT2/CNT transitions and mixed transporter programs. [DOI](https://doi.org/10.1152/ajprenal.0085.2001)

#### C. Mouse-kidney cell atlases, aging, and injury/repair context

**B30. Park et al., *Single-Cell Transcriptomics of the Mouse Kidney Reveals Potential Cellular Targets of Kidney Disease*.** Broad mouse-kidney cell reference for deconvolution, marker validation, and cell-of-origin caution. [DOI](https://doi.org/10.1126/science.aar2131)

**B31. Ransick et al., *Single-Cell Profiling Reveals Sex, Lineage, and Regional Diversity in the Mouse Kidney*.** Supports sex/segment heterogeneity and the need to distinguish proximal, loop, distal, stromal, vascular, and immune programs. [DOI](https://doi.org/10.1016/j.devcel.2019.10.005)

**B32. Tabula Muris Consortium, *A Single-Cell Transcriptomic Atlas Characterizes Ageing Tissues in the Mouse*.** Source for the external kidney aging axis and a core reference for deconvolution and age-generalization. [DOI](https://doi.org/10.1038/s41586-020-2496-1)

**B33. Xuanyuan et al., *Multimodal Spatial Transcriptomic Characterization of Mouse Kidney Injury and Repair*.** Direct source for the IRI Visium/Xenium contextual reference and the boundary between pathway resemblance and true spaceflight localization. [DOI](https://doi.org/10.1038/s41467-025-62599-9)

### Category 2 — Statistics and methodology (40 papers)

#### A. Differential expression, multiple testing, resampling, equivalence, and measurement error

**M01. Love et al., *Moderated Estimation of Fold Change and Dispersion for RNA-seq Data with DESeq2*.** Supports count modeling, shrinkage, and external-cohort RNA differential expression. [DOI](https://doi.org/10.1186/s13059-014-0550-8)

**M02. Ritchie et al., *limma Powers Differential Expression Analyses for RNA-Sequencing and Microarray Studies*.** Supports moderated linear-model inference used throughout the RNA and edge-regression history. [DOI](https://doi.org/10.1093/nar/gkv007)

**M03. Robinson et al., *edgeR: A Bioconductor Package for Differential Expression Analysis of Digital Gene Expression Data*.** Alternative negative-binomial framework and a useful corroborating reference for count-based cohort analysis. [DOI](https://doi.org/10.1093/bioinformatics/btp616)

**M04. Benjamini and Hochberg, *Controlling the False Discovery Rate*.** Primary justification for within-family BH correction. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

**M05. Benjamini and Yekutieli, *The Control of the False Discovery Rate in Multiple Testing under Dependency*.** Supports the repository’s conservative BY diagnostics where pathway membership or phosphosites are dependent. [DOI](https://doi.org/10.1214/aos/1013699998)

**M06. Storey, *A Direct Approach to False Discovery Rates*.** Useful for explaining q-values and the distinction between estimated discovery proportion and individual p-values. [DOI](https://doi.org/10.1111/1467-9868.00346)

**M07. Benjamini and Bogomolov, *Selective Inference on Multiple Families of Hypotheses*.** Direct anchor for the two-stage family/gene testing logic in `permutation_bootstrap.py`. [DOI](https://doi.org/10.1111/rssb.12028)

**M08. Phipson and Smyth, *Permutation P-values Should Never Be Zero*.** Direct support for the plus-one empirical p-value correction used in the repository and essential for the RR-1 exact-permutation floor discussion. [DOI](https://doi.org/10.2202/1544-6115.1585)

**M09. Efron, *Bootstrap Methods: Another Look at the Jackknife*.** Foundational support for resampling-based uncertainty and stability estimation. [DOI](https://doi.org/10.1214/aos/1176344552)

**M10. Efron, *Better Bootstrap Confidence Intervals*.** Supports BCa sensitivity analyses when percentile intervals show bias or skew; the preregistered percentile interval should remain primary unless amended. [DOI](https://doi.org/10.1080/01621459.1987.10478410)

**M11. Schuirmann, *A Comparison of the Two One-Sided Tests Procedure ... for Assessing Equivalence*.** Foundational TOST source for the `rna_only_supported` gate. [DOI](https://doi.org/10.1007/BF01068419)

**M12. Lakens, *Equivalence Tests: A Practical Primer*.** Clear modern source for smallest-effect-size-of-interest selection, interval interpretation, and the error of treating non-significance as evidence of absence. [DOI](https://doi.org/10.1177/1948550617697177)

**M13. Frost and Thompson, *Correcting for Regression Dilution Bias*.** Directly addresses attenuation of the LayerScore RNA-to-protein slope when RNA effects are measured with error. [DOI](https://doi.org/10.1111/1467-985X.00164)

#### B. Shrinkage covariance, unwanted variation, deconvolution, and network geometry

**M14. Ledoit and Wolf, *A Well-Conditioned Estimator for Large-Dimensional Covariance Matrices*.** Justifies shrinkage covariance/precision estimation for the frozen network backbone and noisy high-dimensional vectors. [DOI](https://doi.org/10.1016/S0047-259X(03)00096-4)

**M15. Leek and Storey, *Capturing Heterogeneity in Gene Expression Studies by Surrogate Variable Analysis*.** Supports unknown-confounder adjustment and motivates checking that residualization does not erase the biological contrast. [DOI](https://doi.org/10.1371/journal.pgen.0030161)

**M16. Johnson et al., *Adjusting Batch Effects in Microarray Expression Data Using Empirical Bayes Methods*.** Foundational ComBat reference for study/batch adjustment. [DOI](https://doi.org/10.1093/biostatistics/kxj037)

**M17. Zhang et al., *ComBat-seq: Batch Effect Adjustment for RNA-seq Count Data*.** Count-aware batch adjustment; relevant if any future pipeline moves batch correction before VST. [DOI](https://doi.org/10.1093/nargab/lqaa078)

**M18. Wang et al., *Bulk Tissue Cell Type Deconvolution with Multi-Subject Single-Cell Expression Reference (MuSiC)*.** Primary method citation for the multi-subject reference deconvolution already used/planned. [DOI](https://doi.org/10.1038/s41467-018-08023-x)

**M19. Newman et al., *Robust Enumeration of Cell Subsets from Tissue Expression Profiles (CIBERSORT)*.** Orthogonal reference for signature-based deconvolution and an alternative to MuSiC. [DOI](https://doi.org/10.1038/nmeth.3337)

**M20. Avila Cobos et al., *Benchmarking of Cell Type Deconvolution Pipelines for Transcriptomics Data*.** Supports the two-method agreement gate and emphasizes reference, marker, and mixture-dependent performance. [DOI](https://doi.org/10.1038/s41467-020-19015-1)

**M21. Langfelder and Horvath, *WGCNA: An R Package for Weighted Correlation Network Analysis*.** Method anchor for module construction and eigengene/module summaries. [DOI](https://doi.org/10.1186/1471-2105-9-559)

**M22. Kuijjer et al., *Estimating Sample-Specific Regulatory Networks*.** Primary LIONESS reference for converting an aggregate network into per-sample edge weights. [DOI](https://doi.org/10.1016/j.isci.2019.03.021)

**M23. Grover and Leskovec, *node2vec: Scalable Feature Learning for Networks*.** Supports the older exploratory embedding layer; it should not be allowed to outrank the preregistered contrast-vector analyses. [DOI](https://doi.org/10.1145/2939672.2939754)

**M24. Liu and Krishnan, *PecanPy: A Fast, Efficient and Parallelized Python Implementation of node2vec*.** Software/method reference for the repository’s actual node2vec engine and multi-seed sensitivity. [DOI](https://doi.org/10.1093/bioinformatics/btab202)

**M25. Gower, *Generalized Procrustes Analysis*.** Mathematical anchor for alignment of network embeddings across conditions or random seeds. [DOI](https://doi.org/10.1007/BF02291478)

#### C. Gene-set and regulator inference, cross-cohort pooling, and heterogeneity

**M26. Subramanian et al., *Gene Set Enrichment Analysis*.** Foundational source for ranked gene-set interpretation and external recurrence analyses. [DOI](https://doi.org/10.1073/pnas.0506580102)

**M27. Wu and Smyth, *Camera: A Competitive Gene Set Test Accounting for Inter-Gene Correlation*.** Important corrective to naïve gene-set testing when members are correlated; useful for LayerScore simulation benchmarks. [DOI](https://doi.org/10.1093/nar/gks461)

**M28. Casado et al., *Kinase-Substrate Enrichment Analysis*.** Primary KSEA source for inferring kinase output from phosphosite effects. [DOI](https://doi.org/10.1126/scisignal.2003573)

**M29. Badia-i-Mompel et al., *decoupleR*.** Supports consensus regulator/activity inference and provides a benchmark for LayerScore’s pathway-level labels. [DOI](https://doi.org/10.1093/bioadv/vbac016)

**M30. Schubert et al., *Perturbation-Response Genes Reveal Signaling Footprints in Cancer Gene Expression (PROGENy)*.** Shows how perturbation-derived footprints can outperform membership-only pathways; useful for future positive-control benchmarks. [DOI](https://doi.org/10.1038/s41467-017-02391-6)

**M31. DerSimonian and Laird, *Meta-Analysis in Clinical Trials*.** Foundational random-effects estimator used by the recurrence module. [DOI](https://doi.org/10.1016/0197-2456(86)90046-2)

**M32. Higgins and Thompson, *Quantifying Heterogeneity in a Meta-Analysis*.** Primary I-squared reference; critical because the repository’s transport recurrence is heterogeneous even where matrix recurrence is positive. [DOI](https://doi.org/10.1002/sim.1186)

**M33. Whitlock, *Combining Probability from Independent Tests: The Weighted Z-Method Is Superior to Fisher's Approach*.** Supports signed Stouffer combination while preserving direction. [DOI](https://doi.org/10.1111/j.1420-9101.2005.00917.x)

#### D. Multi-omics comparators, RNA-protein coupling, Deming regression, and observability

**M34. Paczkowska et al., *Integrative Pathway Enrichment Analysis of Multivariate Omics Data (ActivePathways)*.** Required comparator because it combines layer evidence but does not localize carriage or distinguish supported absence from uncertainty. [DOI](https://doi.org/10.1038/s41467-019-13983-9)

**M35. Meng et al., *A Multivariate Approach to the Integration of Multi-Omics Datasets (MOGSA)*.** Required comparator for per-omic contribution to an integrated gene-set score; LayerScore must demonstrate its distinct decision target. [DOI](https://doi.org/10.1186/1471-2105-15-162)

**M36. Argelaguet et al., *MOFA+: A Statistical Framework for Comprehensive Integration of Multi-Modal Data*.** Required latent-factor comparator and a useful stress test for whether LayerScore adds interpretable decisions beyond variance decomposition. [DOI](https://doi.org/10.1186/s13059-020-02015-1)

**M37. Liu et al., *On the Dependency of Cellular Protein Levels on mRNA Abundance*.** Central biological-statistical reference for why mRNA-protein concordance is neither expected to be perfect nor safely interpreted from raw correlation alone. [DOI](https://doi.org/10.1016/j.cell.2016.03.014)

**M38. Vogel and Marcotte, *Insights into the Regulation of Protein Abundance from Proteomic and Transcriptomic Analyses*.** Broad mechanistic context for transcriptional, translational, and degradation controls that generate buffering or inversion. [DOI](https://doi.org/10.1038/nrg3185)

**M39. Linnet, *Evaluation of Regression Procedures for Methods Comparison Studies*.** Direct methodological anchor for Deming/weighted Deming regression when both RNA and protein effects contain measurement error. [DOI](https://doi.org/10.1093/clinchem/39.3.424)

**M40. Lazar et al., *Accounting for the Multiple Natures of Missing Values in Label-Free Quantitative Proteomics Data Sets*.** Supports treating abundance-dependent missingness as structured observability rather than innocuous random absence. [DOI](https://doi.org/10.1021/acs.jproteome.5b00981)

### Category 3 — Papers that enable new directions (34 papers)

These are not merely additional background citations. Each one supplies an experimental platform, measurement technology, benchmark dataset, perturbational resource, or causal framework that can resolve a limitation visible in the current analyses.

#### A. Kidney validation systems and biological generalization

**F01. Chapin et al., *Development of a Kidney Microphysiological System Hardware Platform for Microgravity Studies*.** The most direct experimental bridge from the computational signature to a controlled microgravity-compatible proximal-tubule system; it also provides a model for flight-certified hardware, perfusion, and repeated sampling. [DOI](https://doi.org/10.1038/s41526-024-00398-0)

**F02. Takasato et al., *Kidney Organoids from Human iPS Cells Contain Multiple Lineages and Model Human Nephrogenesis*.** Establishes a multicellular human kidney model in which coordinated RNA, protein, and phosphoprotein responses could be collected under defined perturbations. [DOI](https://doi.org/10.1038/nature15695)

**F03. Schutgens et al., *Tubuloids Derived from Human Adult Kidney and Urine for Personalized Disease Modeling*.** Offers a patient-derived, renewable tubular system and a plausible path from the repository's urinary-protein observations to individualized validation. [DOI](https://doi.org/10.1038/s41587-019-0048-8)

**F04. Wu et al., *Comparative Analysis and Refinement of Human PSC-Derived Kidney Organoid Differentiation with Single-Cell Transcriptomics*.** Documents organoid immaturity and off-target cell states; this is essential quality-control guidance before using organoids as a LayerScore ground truth. [DOI](https://doi.org/10.1016/j.stem.2018.10.010)

**F05. Doke et al., *Multi-Omic and Spatial Analysis of Mouse Kidneys Highlights Sex-Specific Differences in Gene Regulation across the Lifespan*.** Supplies the sex-by-age generalization axis needed to test whether the flight/aging alignment and distal-nephron conclusions persist beyond the present cohorts. [DOI](https://doi.org/10.1038/s41588-025-02161-x)

#### B. Spatial, single-cell, proteomic, and phosphosite resolution

**F06. Stahl et al., *Visualization and Analysis of Gene Expression in Tissue Sections by Spatial Transcriptomics*.** Foundational spatial-transcriptomics framework for replacing pathway resemblance to an external injury atlas with direct anatomical localization in flown kidney. [DOI](https://doi.org/10.1126/science.aaf2403)

**F07. Rodriques et al., *Slide-seq: A Scalable Technology for Measuring Genome-Wide Expression at High Spatial Resolution*.** Provides finer spatial resolution for mapping DCT/CNT, vascular, and matrix programs without treating bulk-tissue enrichment as cell localization. [DOI](https://doi.org/10.1126/science.aaw1219)

**F08. Stickels et al., *Highly Sensitive Spatial Transcriptomics at Near-Cellular Resolution with Slide-seqV2*.** Increases sensitivity and near-cellular localization, especially relevant for sparse distal-nephron segments and low-abundance regulators. [DOI](https://doi.org/10.1038/s41587-020-0739-1)

**F09. Liu et al., *High-Spatial-Resolution Multi-Omics Sequencing via Deterministic Barcoding in Tissue*.** A direct technology precedent for measuring spatially matched molecular layers rather than inferring localization separately from bulk RNA and proteomics. [DOI](https://doi.org/10.1016/j.cell.2020.10.026)

**F10. Goltsev et al., *Deep Profiling of Mouse Splenic Architecture with CODEX Multiplexed Imaging*.** Shows how high-plex imaging can preserve cell neighborhoods; an adapted renal panel could jointly localize NCC, phosphorylated NCC/SPAK, endothelial, immune, and matrix markers. [DOI](https://doi.org/10.1016/j.cell.2018.07.010)

**F11. Giesen et al., *Highly Multiplexed Imaging of Tumor Tissues with Subcellular Resolution by Mass Cytometry*.** Imaging mass cytometry offers protein and phosphoprotein localization with morphology retained, directly addressing the current parent-protein and cell-of-origin limitations. [DOI](https://doi.org/10.1038/nmeth.2869)

**F12. Bendall et al., *Single-Cell Mass Cytometry of Differential Immune and Drug Responses across a Human Hematopoietic Continuum*.** Establishes single-cell phosphosignaling measurement and perturbation response, a conceptual template for nephron-segment-specific LayerScore validation. [DOI](https://doi.org/10.1126/science.1198704)

**F13. Specht et al., *Single-Cell Proteomic and Transcriptomic Analysis of Macrophage Heterogeneity Using SCoPE2*.** Demonstrates paired single-cell transcriptomic/proteomic reasoning that could separate true cross-layer buffering from bulk cell-composition shifts. [DOI](https://doi.org/10.1186/s13059-021-02267-5)

**F14. Schoof et al., *Quantitative Single-Cell Proteomics as a Tool to Characterize Cellular Hierarchies*.** Supports direct protein-level resolution of cell states and provides a route to test whether LayerScore labels remain stable after cell-type stratification. [DOI](https://doi.org/10.1038/s41467-021-23667-y)

**F15. Gillet et al., *Targeted Data Extraction of the MS/MS Spectra Generated by Data-Independent Acquisition*.** Foundational SWATH/DIA work; a future DIA design could reduce stochastic peptide missingness and strengthen the observability model underlying supported absence. [DOI](https://doi.org/10.1074/mcp.O111.016717)

**F16. Olsen et al., *Quantitative Phosphoproteomics Reveals Widespread Full Phosphorylation Site Occupancy during Mitosis*.** Establishes occupancy-aware phosphoproteomics and clarifies why phosphosite-minus-parent abundance is regulatory evidence but not, by itself, phosphorylation stoichiometry. [DOI](https://doi.org/10.1126/scisignal.2000475)

**F17. Johnson et al., *An Atlas of Substrate Specificities for the Human Serine/Threonine Kinome*.** Enables sequence-informed kinase attribution for regulated sites and can refine KSEA beyond incomplete literature-curated kinase-substrate lists. [DOI](https://doi.org/10.1038/s41586-022-05575-3)

**F18. Ochoa et al., *The Functional Landscape of the Human Phosphoproteome*.** Supplies functional-priority scores for phosphosites, useful for distinguishing mechanistically informative NCC/SPAK/WNK sites from merely detectable sites. [DOI](https://doi.org/10.1038/s41587-019-0344-3)

**F19. Hornbeck et al., *PhosphoSitePlus: Mutations, PTMs and Recalibrations*.** Core curated resource for site identity, regulatory function, and kinase relationships; mappings should be frozen by version to preserve reproducibility. [DOI](https://doi.org/10.1093/nar/gku1267)

**F20. Turei et al., *OmniPath: Guidelines and Gateway for Literature-Curated Signaling Pathway Resources*.** Provides signed and directed signaling priors that can test whether LayerScore gains accuracy from causal topology rather than pathway membership alone. [DOI](https://doi.org/10.1038/nmeth.4077)

#### C. Perturbational positive controls and actionability

**F21. Subramanian et al., *A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles*.** Offers large-scale perturbational signatures for asking which compounds or genetic perturbations reverse, reproduce, or uncouple the repository's RNA programs. [DOI](https://doi.org/10.1016/j.cell.2017.10.049)

**F22. Abelin et al., *Reduced-Representation Phosphosignatures ... Enable Large-Scale Comparison of Drug-Induced Phenotypes*.** The P100 phosphoproteomic resource is a strong positive-control setting for cross-layer state discrimination and drug-induced phosphosignature retrieval. [DOI](https://doi.org/10.1074/mcp.M116.058354)

**F23. Dixit et al., *Perturb-Seq: Dissecting Molecular Circuits with Scalable Single-Cell RNA Profiling of Pooled Genetic Screens*.** Establishes a scalable way to perturb candidate regulators and read out heterogeneous cellular consequences. [DOI](https://doi.org/10.1016/j.cell.2016.11.038)

**F24. Datlinger et al., *Pooled CRISPR Screening with Single-Cell Transcriptome Readout*.** CROP-seq supplies an independent pooled-CRISPR architecture for validating predicted regulators and interaction structure. [DOI](https://doi.org/10.1038/nmeth.4177)

**F25. Norman et al., *Exploring Genetic Interaction Manifolds Constructed from Rich Single-Cell Phenotypes*.** Shows how combinatorial perturbations reveal nonlinear interactions; useful for testing whether matrix, endothelial, and transport programs are parallel, hierarchical, or compensatory. [DOI](https://doi.org/10.1126/science.aax4438)

**F26. Replogle et al., *Mapping Information-Rich Genotype-Phenotype Landscapes with Genome-Scale Perturb-seq*.** Demonstrates genome-scale causal mapping and gives a benchmark for prioritizing a tractable regulator set from LayerScore outputs. [DOI](https://doi.org/10.1016/j.cell.2022.05.013)

**F27. Dhainaut et al., *Spatial CRISPR Genomics Identifies Regulators of the Tumor Microenvironment*.** Perturb-map is a model for combining in vivo perturbation with spatial phenotypes; the analogous kidney experiment could distinguish epithelial-autonomous regulation from stromal or vascular mediation. [DOI](https://doi.org/10.1016/j.cell.2022.02.015)

#### D. Large matched multi-omics benchmarks, tissue specificity, and causal translation

**F28. Clark et al., *Integrated Proteogenomic Characterization of Clear Cell Renal Cell Carcinoma*.** A large, kidney-derived matched RNA/protein/phosphoprotein cohort for testing LayerScore calibration, missingness gates, and label stability at a scale unavailable in OSD-462. Disease context prevents direct biological transfer, but not method benchmarking. [DOI](https://doi.org/10.1016/j.cell.2019.10.007)

**F29. Krug et al., *Proteogenomic Landscape of Breast Cancer Tumorigenesis and Targeted Therapy*.** An independent large matched multi-omics cohort for estimating false classifications, platform portability, and sensitivity to strong molecular subtypes. [DOI](https://doi.org/10.1016/j.cell.2020.10.036)

**F30. Imai et al., *A General Approach to Causal Mediation Analysis*.** Supplies formal estimands and assumptions for future tests of whether phosphoregulation mediates RNA-level or physiological responses; current observational LayerScore labels should not be described as mediation. [DOI](https://doi.org/10.1037/a0020761)

**F31. Greenland et al., *Causal Diagrams for Epidemiologic Research*.** DAGs provide a disciplined way to encode mission, sex, strain, preservation, batch, cell composition, and molecular-layer relationships before covariate adjustment. [DOI](https://doi.org/10.1097/00001648-199901000-00008)

**F32. Uhlen et al., *Tissue-Based Map of the Human Proteome*.** Supplies tissue and protein-expression priors for assessing whether a proposed translational marker is kidney-enriched and genuinely observable at the protein level. [DOI](https://doi.org/10.1126/science.1260419)

**F33. GTEx Consortium, *The GTEx Consortium Atlas of Genetic Regulatory Effects across Human Tissues*.** Provides cross-tissue expression and regulatory context for the preregistered kidney-versus-muscle specificity test and guards against treating a pan-tissue stress response as renal-specific. [DOI](https://doi.org/10.1126/science.aaz1776)

**F34. Lake et al., *An Atlas of Healthy and Injured Cell States and Niches in the Human Kidney*.** The strongest human cell-state and spatial-niche bridge for testing whether mouse matrix/endothelial and distal-nephron signals map to conserved human renal states. [DOI](https://doi.org/10.1038/s41586-023-05769-3)

### Recommended reading order

#### For revising the v12 biology paper

1. Start with B01-B05 and B11-B13 for direct spaceflight and multi-omic context.
2. Read B14-B29 as the mechanistic core for the DCT/NCC-WNK interpretation.
3. Use B30-B33 to keep cell-type, age, sex, injury-atlas, and localization claims properly bounded.
4. Use M31-M33 and M37-M40 when explaining cross-cohort heterogeneity and RNA-protein mismatch.

#### For developing the LayerScore methods paper

1. Start with M11-M13 and M37-M40: equivalence, measurement error, mRNA-protein coupling, and proteomic missingness define the method's central claim.
2. Compare directly against M34-M36, then benchmark gene-set behavior using M26-M30.
3. Use M04-M10 for multiplicity and resampling, and M14-M20 for covariance, nuisance structure, and composition.
4. Read F15-F20 and F28-F31 before freezing observability, phosphosite, validation, and causal-language rules.

### Concrete research directions derived from the repository

#### Priority 1 — Validate the decision rule before adding more score components

Build the preregistered simulation suite with four known-truth states: RNA-to-protein carriage, protein inversion, true protein equivalence, and low-observability indeterminacy. Vary pathway size, RNA uncertainty, protein abundance, peptide count, missingness, correlated genes, and a small number of high-leverage genes. Report label-wise sensitivity, specificity, abstention rate, calibration, and confusion matrices. Then run the identical frozen code on the large matched CPTAC cohorts in F28-F29. The decisive test is whether `rna_only_supported` remains distinct from `indeterminate`, not whether LayerScore produces the most significant pathway ranking.

#### Priority 2 — Resolve errors-in-variables and the equivalence margin

The through-origin protein-on-RNA slope is attenuated when the RNA contrast is noisy. Make weighted Deming regression or a hierarchical errors-in-variables model a prespecified sensitivity analysis (M13, M39), and include RNA standard error in the matched-null design. Derive the primary equivalence margin from assay-scale repeatability or negative-control null behavior, then show a complete margin-sensitivity curve (M11-M12). This is the most important statistical vulnerability in the current preregistration.

#### Priority 3 — Perform the same-animal tissue-specificity experiment

Use the RR-1 kidney-versus-liver or kidney-versus-muscle comparison as a strict paired test: identical animals, shared permutations, tissue-specific observability models, and no pooling of raw expression across tissues. B05 is the direct biological precedent; F32-F33 supply broad tissue-specificity priors. Predefine whether the target is a different score magnitude, a different label, or both.

#### Priority 4 — Turn the DCT2/CNT result into a spatially resolved hypothesis

The current enrichment is score-definition-sensitive, the DCT1 comparator also passes, and the source is whole kidney. A strong next experiment would combine segment markers with NCC, regulatory phospho-NCC, phospho-SPAK/OSR1, WNK bodies, endothelial markers, and matrix proteins in flown kidney. Spatial multi-omics or high-plex phosphoprotein imaging (F06-F12) can test whether suppression is DCT1, DCT2/CNT, broadly distal, or a composition artifact.

#### Priority 5 — Establish phosphosite mechanism rather than parent-adjusted association

Measure targeted NCC/WNK/SPAK/OSR1 sites with parallel parent proteins and, where possible, occupancy calibration (F15-F19). Challenge kidney chips, tubuloids, or organoids with potassium/chloride shifts, aldosterone, vasopressin, WNK-SPAK inhibition, radiation, and simulated microgravity (F01-F04; B21-B28). Collect RNA, protein, phosphosite, electrolyte-transport, and injury readouts from the same experimental units.

#### Priority 6 — Add perturbational positive controls and rescue hypotheses

Use L1000 and P100 (F21-F22) to select perturbations known to cause RNA-only, concordant RNA-protein, or phospho-dominant responses. These become positive controls for LayerScore's label accuracy. Then prioritize a small set of kidney-relevant regulators for Perturb-seq or spatial CRISPR validation (F23-F27), including tests of whether ECM/endothelial activation drives distal suppression or occurs in parallel.

#### Priority 7 — Test demographic and human generalization

Stratify or externally validate by sex and age using F05 and B30-B32. Map the mouse signatures into human healthy/injured kidney cell states (F34) and require kidney-enrichment and protein observability checks using F32-F33 before proposing urinary or clinical biomarkers. Treat conserved direction as evidence of generalization, not proof of the same causal mechanism.

### Citation placement guide

| Draft location or claim | Most useful references |
|---|---|
| v12 Introduction: renal effects and human relevance | B01-B13, B34-B37 |
| v12 Introduction/Discussion: DCT and NCC-WNK mechanism | B14-B29 |
| v12 Methods: RNA, networks, resampling, multiplicity | M01-M10, M14-M25 |
| v12 Results/Discussion: cross-cohort recurrence | M31-M33 |
| v12 Results/Discussion: RNA-protein mismatch and observability | M34-M40 |
| v12 limitations: composition, localization, aging, sex | B30-B33, F05-F14 |
| LayerScore Introduction: methodological gap | M11-M13, M34-M40 |
| LayerScore Methods: equivalence, nulls, phosphosite rules | M08-M13, M28-M30, M39-M40, F16-F20 |
| LayerScore validation and Discussion | F01-F34 |

### Interpretation and verification notes

- The catalog is deliberately DOI-only. Historically important papers without a DOI and data repositories with dataset DOIs should be retained separately rather than forced into this article bibliography.
- A paper's presence here means it is pertinent, not that every statement in it should be adopted. Direct flight data, simulated microgravity, radiation analogs, kidney disease, organoids, and cancer proteogenomics answer different questions and must be labeled accordingly.
- The spatial IRI reference supports contextual resemblance, not localization of the spaceflight signal. The current DCT2/CNT analysis is parent-gene prioritization in bulk phosphoproteomics, not proof of a DCT2 cellular origin.
- Parent-normalized phosphosite change is not phosphorylation occupancy. Occupancy requires additional quantitative assumptions or measurements (F16).
- Random-effects summaries do not erase heterogeneity. The repository's transport recurrence is weaker and more heterogeneous than the matrix recurrence, so cohort-specific estimates and leave-one-out results should stay visible.
- Any future causal or mediation language requires an intervention or defensible identification assumptions. LayerScore is presently a descriptive cross-layer decision framework.
- DOI links and titles were verified on 2026-07-19. Before journal submission, import them into the bibliography manager and retrieve complete author, journal, year, volume, issue, page/article number, and access metadata from Crossref or PubMed rather than transcribing those fields manually.

<a id="methods-paper-analysis-plan-2026-07-29"></a>

> **Source:** `docs/METHODS_PAPER_ANALYSIS_PLAN_2026-07-29.md` · **Status:** historical

## Methods paper: analysis plan

**Date:** 2026-07-29
**Status:** draft plan, not yet frozen. Nothing here should be run before §7.

---

### 0. Novelty check — do this before anything else

Two quick searches show the space is not empty, and the plan is positioned
accordingly.

**Already published, do not claim as new:**

- Gene-set method power comparisons (GSEA vs global test vs Wald-type), including
  correlation-aware simulations.
- RNA-seq power/sample-size analysis with mean–variance dependence.
- Sample size effects on gene-set analysis reproducibility and specificity.
- WGCNA module stability via resampling — `rWGCNA`, SABRE, and module-validation
  benchmarks all exist.

**Not covered, and where this paper lives:**

1. **Power as a function of prior accuracy.** Existing comparisons treat the gene
   set as given. Nobody parameterises the overlap between your external \(w\) and
   the truth and asks where the crossover is. That overlap is the practically
   decisive quantity and it is never reported.
2. **The derivation-source axis.** Same-\(X\)-derived \(w\) versus external \(w\)
   versus transfer-derived \(w\), compared at fixed everything else. The gap
   between the first and third is the empirical cost of Theorem 3, and it has not
   been measured.
3. **Identifiability/abstention as a unifying frame** across layer carriage,
   network derivation, and annotation attribution.
4. **Three worked negative cases on a heavily reused public cohort.**

Step 0 is a real literature review, not two searches. Budget a week. If (1) and
(2) turn out to be covered, the paper reduces to the abstention framework plus
the empirical cases — still viable, but decide that consciously rather than
discovering it in review.

---

### 1. Thesis

> In small-\(n\), bundled-exposure, heavily reused omics cohorts, the binding
> constraint is not power but whether the estimand is identifiable from the
> available structure. A reanalysis framework should screen claim classes for
> identifiability before testing, and abstain when the screen fails.

Each demonstration tests a different failure mode: **carriage** (does an effect
at one layer transfer to the next), **derivation** (can a statistic built from
\(X\) carry more than \(X\)), **attribution** (can a whole-tissue measurement be
assigned to a compartment).

If that sentence cannot be written cleanly at drafting time, do not merge
LayerScore and the network note — ship them separately.

---

### 2. S1 — The simulation (the main new work)

The only part requiring substantial new computation, and the paper's positive
half. Without it the paper is purely negative.

#### 2.1 Generative model — calibrated, not toy

- Take the RRRM-2 ground-control VST matrix; keep \(m = 5{,}000\) most variable
  genes.
- Fit \(X = \mu + \Lambda f + \varepsilon\) by PCA on GC samples only,
  \(K \in \{10,20\}\) factors, gene-specific residual variance taken from the
  real residuals. This inherits realistic correlation structure and mean–variance
  trend.
- Define "true modules" as gene blocks with high \(|\Lambda_{gk}|\) on factor
  \(k\). These are the objects an external prior is trying to match.

#### 2.2 Alternative classes

Injected as a mean shift in the flight arm. **Total signal energy
\(\lVert\delta\rVert_2\) is held constant across A1–A3** so the comparison is
about the distribution of signal, not its amount. This is the design decision
that makes the result interpretable.

| Class | Structure | Purpose |
|---|---|---|
| A0 | no shift | type I error calibration |
| A1 | 20 genes, large \(\delta\) | sparse–strong; DE should win |
| A2 | 200 genes of one true module, small \(\delta\) | dense–weak–aligned; a good \(w\) should win |
| A3 | 200 random genes, small \(\delta\) | dense–weak–**diffuse**; the control that stops "module scores always win" |
| A4 | A1 + A2 | mixed |
| A5 | within-module correlation 0.3 → 0.6, **no mean shift** | second-order only; Proposition 1 made empirical |

#### 2.3 Methods compared

| | \(w\) source | Tests |
|---|---|---|
| M1 | — (gene-wise limma + BH) | baseline |
| M2 | oracle module membership | upper bound |
| M3 | external \(w\) at overlap \(\rho \in \{1, .75, .5, .25, 0\}\) with truth | **prior-accuracy axis** |
| M4 | WGCNA eigengene fit on the *same* samples | the capped case |
| M5 | WGCNA eigengene fit on an *independent* draw | transfer case |
| M6 | differential correlation test | for A5 |
| M7 | node2vec → Procrustes → cosine rewiring | optional; the pipeline the theory targets |

\(n\) per group \(\in \{3, 5, 10, 20, 50\}\); 1,000 replicates per cell.

M7 is expensive and optional. Include it if feasible — it is the only way to
demonstrate the §5 circularity and Lemma 1 costs empirically rather than by
argument. Drop it first if time is short.

#### 2.4 Outcomes

- Type I error at nominal 5% under A0.
- Power at 5% FWER (set-level) and FDR (gene-level) under A1–A5.
- **The phase boundary:** for each \((n, \text{class})\), the minimum prior
  overlap \(\rho^\star\) at which M3 beats M1.

#### 2.5 Predictions — write these down before running

| | Prediction |
|---|---|
| P1 | M1 wins under A1 at every \(n\). |
| P2 | M2 and M3(\(\rho{=}1\)) win under A2, with the margin growing as \(n\) falls. |
| P3 | \(\rho^\star\) is high (0.5–0.7): imprecise priors do not help. |
| P4 | M4 is anticonservative under A0 and/or shows apparent power that does not transfer — Theorem 3's practical cost. |
| P5 | M5 is valid but attenuated relative to M2. |
| P6 | Under A5, **everything** has near-nominal power at \(n=5\). |
| P7 | Under A3, module scores do **not** beat DE. |

P4, P6 and P7 are the quotable results. P7 in particular is what keeps the paper
honest — a simulation in which the favoured method always wins is not evidence.

#### 2.6 Deliverable

A phase diagram over \((n, \text{sparsity}, \rho)\) with the decision rule
stated in one line, e.g. *use a module score when the alternative is dense and
weak and your prior overlaps truth by more than \(\rho^\star\); otherwise use
gene-wise testing; never use a \(w\) fitted on the samples you test.*

---

### 3. S2 — Generalise the Grey60 non-recovery (cheap, high value)

**Question:** is 0/27 specific to Grey60, or generic to WGCNA modules at
\(n \approx 20\)?

**Method:** for *every* module in the original RRRM-2 run — not just grey60 —
freeze membership, re-run flight-blind on BSL+VIV across the same 27
specifications, compute per-module Jaccard recovery.

**Outcome:** the distribution of recovery across modules. If the median Jaccard
is low, the claim becomes *"WGCNA modules at this sample size do not reconstruct
under a held-out sample split"* — general and citable, rather than an anecdote
about one module.

**Second output:** how often the colour-matched module differs from the
overlap-matched module across specs. This turns the
\(Z_{\text{summary}} \approx 20.6\) mislabelling into a quantified general hazard
rather than a one-off error.

Machinery already exists. Effort: low.

---

### 4. S3 — RNA-preparation reliability (do this first)

The best new empirical idea in the plan, and the cheapest way to de-risk
LayerScore's premise.

UPX 3′ tag, polyA mRNA and total RNA on the **same 20 animals** is a natural
reliability experiment. Nobody planned it that way; it exists.

**Steps:**

1. Estimate reliability of the flight effect at the RNA layer: cross-preparation
   correlation of per-gene effects, and ICC across the three preparations.
2. Do the same for the protein layer wherever a split is available (split-half
   across animals, or across plexes).
3. Compute the attenuation implied: an observed cross-layer correlation is
   bounded by \(\sqrt{r_R \, r_P}\) times the true one.
4. Ask the decisive question: **is the observed RNA–protein \(\rho = -0.034\)
   consistent with a true correlation of 0.3 given the measured reliabilities?**

If yes, "the RNA program does not propagate to protein" is demonstrated to be
unidentifiable — with data, not assertion. That is the strongest single result
available from this material, and it converts the preparation sign-flips from an
embarrassment into a measurement.

**De-risking value:** if reliabilities come back *high*, attenuation cannot
explain the cross-layer null, and LayerScore's central premise weakens. Better to
learn that in week two than month five. **Run S3 before committing to the merge.**

---

### 5. S4 and S5 — supporting analyses

**S4 — within-block reporter-position diagnostic.** As specified in
`ANALYSIS_TRIAGE_AND_NETWORK_REFRAME_2026-07-29.md` §1. Five exchangeable animals
per block means a within-block positional trend is a pure tag effect. Six
estimates (3 blocks × 2 plexes) per modality. Primary home is the data note; the
methods paper cites it as the attribution-failure exhibit.

**S5 — transfer template.** Mostly writing. Formalise structure-from-A evaluated
in held-out-B against panels matched on size, expression and detection.
`run_20260701_sf_classifier/` supplies the leave-one-cohort-out machinery; Grey60
(terminal meta \(g = 0.163\), CI −0.658 to 0.984) is the worked negative
instance.

---

### 6. Sequencing and effort

| Order | Analysis | Effort | Why here |
|---|---|---|---|
| 1 | Step 0 literature review | 1 week | Decides whether §2 is novel |
| 2 | S3 reliability | 1–2 weeks | De-risks the merge; highest payoff per unit work |
| 3 | S2 module recovery | 1 week | Cheap; generalises a result already in hand |
| 4 | S4 reporter position | 3–5 days | Also unblocks the data note |
| 5 | **Freeze S1 design (§7)** | 1 day | — |
| 6 | S1 simulation | 6–10 weeks | The main work |
| 7 | S5 + drafting | 4–6 weeks | — |

Realistic solo timeline: data note out in 4–6 weeks running in parallel; methods
preprint 4–6 months. Do not compress S1 by cutting cells from the grid — cut M7
instead.

---

### 7. Freezing discipline

The credibility of this paper depends entirely on the analyses being frozen
before they run. This is the one thing that distinguishes it from the previous
twelve revisions, and a simulation is the easiest thing in science to tune until
it looks good.

Before S1 runs, commit and tag: generative model and calibration source,
alternative classes and their energy normalisation, the method list and \(\rho\)
grid, the \(n\) grid, replicate count, outcome definitions, and the P1–P7
predictions verbatim. Record the commit hash in the manuscript. Any post-hoc
addition goes in a clearly labelled exploratory section.

Also: commit the v13 run directories and remove the `latex_paper/*` gitignore
exclusion. Every "frozen before testing" statement in this project is currently
unverifiable from repository history, and that is fixable in an afternoon.

---

### 8. Kill criteria — decide now, not later

| Finding | Consequence |
|---|---|
| Step 0 shows (1) and (2) are already published | Drop S1's novelty claim; paper reduces to framework + three cases. Still viable, but reframe deliberately. |
| S3 shows high reliability at both layers | LayerScore's premise weakens. Do not paper over it — report it, and the merged paper's carriage section becomes a negative result about the *method*, not the data. |
| S1 shows the useful regime is empty | Acceptable, and arguably a stronger result: *the regime where these methods help is empirically rare.* Agree to this outcome in advance. |
| S1 shows module scores win broadly, including A3 | Suspect a bug. A method that wins under diffuse signal is detecting something other than structure. Debug before believing. |
| S2 shows most modules *do* recover flight-blind | Grey60's failure becomes specific rather than generic. Weaker, still reportable, and an honest correction to §3. |

The third row is the important one. Agreeing in advance that a negative phase
diagram is a publishable outcome is what prevents S1 from being tuned.

---

# Part: OSD-462 Stage 0 provenance and v13 DCT2/ASDN phospho reanalysis (retired)

<a id="osd462-stage0-provenance-audit-2026-07-28"></a>

> **Source:** `docs/OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md` · **Status:** current fact: condition aliased with reporter-tag block

## OSD-462 Stage 0 provenance audit

Stage 0 now reads the OSD-462 MS workbooks and ISA metadata directly and
produces an exact sample/channel table, multiplex-level raw-file inventory,
residue-resolved NCC/SPAK audit, QC table, and SHA-256 manifest. The manifest
also records a deterministic `git status --porcelain` listing and digest.

Run:

```bash
venv/bin/python scripts/osd462/08_stage0_provenance_audit.py
PYTHONPATH=. venv/bin/pytest -q tests/test_osd462_stage0.py tests/test_regulator_activity.py tests/test_osd462_anchor.py
```

Outputs are in `data/results/run_20260728_osd462_stage0/`.

### Blocking scientific corrections

1. The detailed assay protocol specifies TMTpro reagent, the +304.207-Da tag
   mass, and TMTpro impurity correction. A separate legacy investigation
   description says iTRAQ. These evidence sources are emitted in separate
   fields. The defensible assay name is **TMTpro isobaric-tag proteomics**,
   with the legacy inconsistency disclosed.
2. Both modalities contain 30 WT female B6129SF2/J left-kidney samples: two
   15-plexes with five baseline, five flight, and five ground samples each.
   The primary contrast is 10 flight versus 10 ground animals. The broader
   RR-10 p21-null arm is not part of these MS workbooks.
3. Condition is perfectly aligned with tag blocks in both plexes and the map
   is reused without a label swap. Thus condition cannot be separated from a
   systematic reporter-tag effect by the current design alone.
4. NCC workbook positions 65 and 68 are **Y65 and Y68**, not canonical
   SPAK/OSR1 sites. The strong `65;68` feature is `Y65;Y68`. Mixed features
   such as `53;65` and `58;65` are `T53;Y65` and `T58;Y65`; their signals
   cannot be attributed to the canonical threonine alone.
5. The strict mouse NCC sites are T53/T58/S71 (PMID:24039833). Only an exact
   T53 rollup is present. The strict SPAK WNK-target sites are T243/S383
   (PMCID:PMC2944316). Only an exact S383 rollup is present.
6. The T53 and S383 rollups both display co-modified peptide sequences
   (`T53+Y65` and `S382+S383`). They are residue-indexed site features, not
   isolated single-site occupancy measurements. Therefore the current
   assay-qualified isolated-canonical feature table contains zero rows.
   The audit emits source sheet/row, accession, motif, AScore, redundancy,
   modified and unmodified peptide sequence, motif-anchored absolute
   phosphoform labels, peptide depth, and reporter completeness for tracing.
7. The protein `Samp6-10` raw-file sheet repeats aliases `tc-885_11` and
   `tc-885_12`, although the acquisition IDs themselves are unique.

The corrected literature reference is
`data/external/kinase_substrate/renal_kinase_substrate_core.tsv`. Runtime site
lists and legacy plotting/compendium scripts were corrected so Y65/Y68, SPAK
S382, and position-only T53/S383 matches are not counted as isolated canonical
evidence.

No manuscript file was edited. The next reanalysis should treat isolated
canonical-site coverage as absent, report T53- and S383-indexed co-modified
features only as context, and empirically assess reporter-tag confounding.

<a id="osd462-stage0-manuscript-reporting-2026-07-29"></a>

> **Source:** `docs/OSD462_STAGE0_MANUSCRIPT_REPORTING_2026-07-29.md` · **Status:** historical

## OSD-462 Stage 0 manuscript reporting

[`scripts/osd462/09_stage0_manuscript_reporting.py`](../scripts/osd462/09_stage0_manuscript_reporting.py)
is a read-only reporting layer over the frozen Stage 0 artifacts. It does not
read raw workbooks, recompute phosphosite effects, change assay qualification,
or modify manuscript files.

Run:

```bash
venv/bin/python scripts/osd462/09_stage0_manuscript_reporting.py
```

Inputs:

- `data/results/run_20260728_osd462_stage0/osd462_sample_plex_channel_design.tsv`
- `data/results/run_20260728_osd462_stage0/osd462_ncc_spak_phosphosite_provenance.tsv`

Outputs:

- `data/results/run_20260728_osd462_stage0/reporting/osd462_exact_sample_channel_inclusion.tsv`
  contains one row per biological sample/reporter channel. It explicitly marks
  the 20 FL/GC primary-contrast samples, the 10 BL context-only samples,
  presence in both MS modalities, ISA agreement, assay name, raw archives,
  condition/tag-block aliasing, and label-swap status.
- `data/results/run_20260728_osd462_stage0/reporting/osd462_slc12a3_stk39_phosphoform_provenance_compact.tsv`
  retains every Slc12a3 and Stk39 feature from the Stage 0 provenance audit,
  with source row, residue-resolved feature, observed peptide phosphoform,
  localization evidence, reporter completeness, canonical components, and an
  explicit isolated-canonical qualification and reason.
- `figures/v13/osd462_reporter_tag_map.{png,pdf,svg}` shows the exact TMTpro
  tag order, sample assignment, contiguous BL/FL/GC blocks, identical
  assignments across both plexes, and absence of a label swap. PNG is rendered
  at 600 dpi; PDF and SVG are vector outputs.

The script fails rather than silently drawing a figure if the two modalities
do not contain identical 30-sample maps, a plex does not contain the expected
5/5/5 BL/FL/GC blocks, an ISA mapping fails, a label swap appears, provenance
rows are dropped, or the frozen isolated-canonical count differs from zero.

### Interpretation boundary

The reporter-tag map is a design disclosure, not a correction for confounding.
Because the same condition-specific tag blocks are reused in both plexes, the
FL–GC coefficient cannot distinguish condition from a systematic reporter-tag
block effect. Likewise, the compact phosphoform table reports the T53- and
S383-indexed co-modified features as context; it does not convert them into
isolated canonical-site or phospho-occupancy measurements.

<a id="stage0-go-no-go-2026-07-29"></a>

> **Source:** `docs/STAGE0_GO_NO_GO_2026-07-29.md` · **Status:** historical

## Stage 0 go/no-go — protocol eligibility and effect-size anchor

**Date:** 2026-07-29
**Run:** `data/results/run_20260729_stage0_protocol_inventory/`
**Scripts:** `scripts/stage0/protocol_inventory.py`,
`scripts/stage0/coverage_confounding_gate.py`,
`scripts/stage0/axis_effect_size_anchor.py`

**Verdict: conditional go, but not for the four-axis ranking.** The data support
a narrower two-axis contrast. Details below.

---

### 1. Transcript integrity is degraded in every cohort, and RIN does not show it

GeneLab's published QC files contain RSeQC gene-body coverage, so the metric
Lai Polo et al. (2020) identified as diagnostic is downloadable — no realignment
needed. Ratio of the 5–20 % bin to the 80–95 % bin; 1.0 is uniform.

| Cohort | n | 5′/3′ ratio | SD | Range | Mean RIN | Library |
|---|---:|---:|---:|---|---:|---|
| OSD-102 | 12 | 0.837 | 0.013 | 0.815–0.864 | 9.43 | ribo-depletion |
| OSD-253 | 112 | 0.686 | 0.179 | 0.369–1.146 | 9.33 | ribo-depletion |
| OSD-163 | 18 | 0.639 | 0.035 | 0.569–0.693 | 8.33 | ribo-depletion |
| OSD-513 | 30 | 0.533 | 0.036 | 0.459–0.590 | 8.77 | ribo-depletion |

Every cohort shows 5′ loss, spanning a 1.6× range between cohorts, while RIN sits
at 8.3–9.4 throughout. That is Lai Polo's core observation reproduced in kidney:
**RNA quality metrics look fine and coverage does not.** OSD-253 is also
internally heterogeneous (SD 0.179, two read lengths, a "Ground Control Rerun"
factor level), so it is multi-batch.

OSD-462 and OSD-771 have no local QC file and are **unevaluated**. OSD-771 is the
primary RRRM-2 dataset, so this gap must be closed before anything is locked.

### 2. One cohort is confounded at the measurement layer

Within-cohort flight-versus-ground contrast on the same coverage ratio:

| Cohort | n FLT/GC | Coverage g | p | Gate |
|---|---|---:|---:|---|
| OSD-102 | 6/6 | +0.474 | 0.374 | pass |
| OSD-163 | 6/12 | +0.363 | 0.439 | pass |
| **OSD-253** | **20/92** | **−0.556** | **0.0023** | **CONFOUNDED** |
| OSD-513 | 10/20 | +0.290 | 0.404 | pass |

OSD-253 flight samples have systematically worse 5′ coverage than their controls.
Any flight estimate from that cohort is confounded by measurement.

Note the three passes are underpowered — g of 0.29–0.47 is not small, merely
non-significant at these sample sizes. "Pass" means *no difference detected*.

### 3. Observed effect sizes — the power anchor

Per-sample mean z across axis genes, Hedges g for flight vs ground control,
DerSimonian–Laird random effects. Gene sets are the repository's existing
`config/gene_sets.yaml` panels, **not** the frozen externally-sign-learned
panels, so these are design-calibration numbers rather than the study.

| Axis | Pooled g | 95 % CI | I² | p |
|---|---:|---|---:|---:|
| **Fibrosis** | **0.798** | 0.306 – 1.291 | 9.3 % | 0.0015 |
| ECM remodeling | 0.639 | 0.104 – 1.174 | 21.9 % | 0.019 |
| DCT/NCC-WNK | −0.307 | −1.364 – 0.751 | **77.8 %** | 0.57 |

Per cohort, the distal axis runs −0.29, +0.69, +0.26, **−2.01** (OSD-513).

### 4. Leave-one-cohort-out

| Axis | Full | −OSD-102 | −OSD-163 | −OSD-253 | −OSD-513 |
|---|---:|---:|---:|---:|---:|
| Fibrosis | 0.798 | 0.905 | 0.888 | 0.803 *(CI crosses 0)* | 0.618, I²=0 |
| ECM | 0.639 | 0.752 | 0.744 | 0.656 *(crosses 0)* | 0.441 *(crosses 0)* |
| DCT/NCC-WNK | −0.307 | −0.325 | −0.622 | −0.540 | **+0.229, CI −0.270–0.728, I²=0** |

Three things follow.

**Fibrosis is robust.** It survives removal of any single cohort, and removing
OSD-513 leaves g = 0.618 with I² = 0 — positive, significant, homogeneous.

**ECM is not.** It loses significance when either OSD-253 or OSD-513 is dropped.

**The distal-transport signal is one cohort.** Remove OSD-513 and the axis
becomes g = +0.229, CI −0.270 to 0.728, I² = 0 %. Three cohorts agree on
approximately nothing; a single live-return cohort at g = −2.01 generates the
entire pooled effect and all 78 % of the heterogeneity.

### 5. The two problem cohorts are the two driving the story

OSD-513 has the worst coverage (0.533) and the most extreme effect on all three
axes. OSD-253 fails the confounding gate outright. Exactly the pattern Lai Polo
predicts, and it means the apparent distal-transport effect and the ECM effect
both rest disproportionately on the least trustworthy measurements.

### 6. Verdict

**The four-axis ranking is not viable.** Fibrosis at 0.798 sits right at the
detectable threshold for this design; ECM at 0.639 is below it and not
LOO-robust. Pairwise separation among four axes needs more power than detecting
one, so the ranking would be uninterpretable.

**A two-axis contrast is viable**, and it is sharper than the ranking anyway:

> A fibrosis/remodeling program is reproducibly engaged across mouse kidney
> spaceflight cohorts (g = 0.80, I² = 9 %, robust to leave-one-cohort-out),
> whereas the distal-nephron transport program — the dominant published claim —
> is not (g = +0.23, CI −0.27 to 0.73, I² = 0 % after removing the single
> anomalous cohort that generates the entire apparent effect).

The negative is load-bearing here because after removing OSD-513 the distal
interval is *tight and homogeneous*, which is equivalence-quality evidence
against effects larger than about |g| = 0.73 — not merely a non-significant
result.

### 7. Required before locking

1. Pull QC metrics for **OSD-462 and OSD-771** and run both gates. OSD-771 is the
   primary dataset and is currently unevaluated.
2. Decide OSD-253's disposition. It fails the coverage gate; excluding it makes
   fibrosis borderline (CI −0.030 to 1.635). That tension must be resolved by a
   rule, not by preference.
3. Replace `config/gene_sets.yaml` panels with the externally sign-learned frozen
   panels. These numbers move once panels change.
4. Recompute p-values exactly; the current ones use a normal approximation.
5. **Declare prior knowledge in the preregistration.** The fibrosis and distal
   axes were examined before this analysis and the results were known. State it.

### 8. Boundary

Design calibration, not biology. The axes are annotation panels in bulk tissue;
none of this localises anything, and every cohort carries the collection and
preservation confounds documented in §1–2.

<a id="dct-subtype-reference-rebuild-2026-07-28"></a>

> **Source:** `docs/DCT_SUBTYPE_REFERENCE_REBUILD_2026-07-28.md` · **Status:** historical; frozen reference

## Flight-blind DCT subtype reference rebuild

### Purpose

This workflow defines the gene sets consumed by
`config/dct_asdn_phospho_reanalysis.yaml` without reading OSD-462 flight or
phosphoproteomic results. The production handoff is:

`data/processed/v13_dct_reference/frozen_gene_sets.tsv`

The frozen marker rules are in
`config/dct_subtype_reference_freeze_v1.yaml`. The ASDN genes in that file are
required to match the production analysis config exactly.

### Reference roles

1. **GSE228367 discovery:** the author-separated normal-potassium DCT1 and
   DCT2 objects supply cell barcodes, subtype membership, and `Rep` metadata
   only. Their `RNA@counts` slots are corrected and approximately 99.5%
   fractional, so they are rejected for edgeR. Every subtype barcode is
   matched to the official NK1–NK3 filtered 10x H5 matrices in
   `GSE228367_RAW.tar`; integer UMI counts are then summed by biological
   replicate. A paired edgeR quasi-likelihood model
   (`~ replicate + subtype`) estimates DCT2 minus DCT1. Individual nuclei are
   never treated as independent replicates.
2. **GSE150338 segment validation:** official microdissected DCT, CNT, and CCD
   replicate TPM profiles are used only to test whether a discovery candidate
   is retained from DCT into CNT. Technical aliquots are averaged within
   mouse. DCT is not relabeled as DCT1 or DCT2.
3. **Fine-subtype validation:** the official author-integrated GSE150338
   Seurat object supplies raw RNA counts, three `Batch_10X` replicates, and
   integrated clusters. The DCT1/DCT2/CNT cluster map is the pre-existing
   marker-checked mapping in `scripts/build_hybrid_reference.R`; it is frozen
   in the config and re-audited with canonical markers. It is not represented
   as an author-provided cell-type column.
   A separate `DCT2_CNT_external_validation` signature is derived entirely
   from these GSE150338 fine-subtype and segment data, followed by the frozen
   combined distal-specificity/breadth exclusion. It never consults GSE228367
   membership and is marked as an external-validation set rather than part of
   the primary hypothesis family.
4. **Whole-kidney specificity:** the integrated 141,401-cell Mouse Kidney
   Atlas supplies a true multi-compartment breadth flag, a separate combined
   distal-specificity/breadth flag, and all major-compartment comparator sets.
   Full `raw.X` (16,711 genes) is used instead of the
   3,000-variable-gene `counts` layer. `Celltype_finest` is primary and
   `Celltype` is the fallback label. Its `Origin` field identifies eight
   source studies—not donors or animals—so source-study-stratified detection
   is a reproducibility check rather than animal-level inference.

### Frozen rules

- `DCT1_core`: DCT1-enriched in the paired GSE228367 discovery, directionally
  replicated in an independent fine-subtype reference, and passing the combined
  distal-specificity/breadth exclusion.
- `strict_DCT2_peaked`: DCT2-enriched over DCT1 in discovery, directionally
  confirmed in the independent fine-subtype object, replicate-consistent,
  adequately detected, and passing the combined distal-specificity/breadth
  exclusion. DCT2-versus-CNT effects are retained as characterization rather
  than added as a post-freeze gate.
- `DCT2_CNT_transition`: DCT2-enriched over DCT1 in GSE228367, retained in CNT
  under the predeclared GSE150338 non-inferiority margin, and passing the
  combined distal-specificity/breadth exclusion.
- `DCT2_CNT_external_validation`: independently defined from GSE150338 genes
  that are DCT2-enriched over DCT1, retained in CNT in both the fine-subtype
  and microdissected-segment references, and passing the combined
  distal-specificity/breadth exclusion. This is a validation-only signature and
  is not in the primary multiplicity family.
- `ASDN`: literature-frozen categories copied exactly from the production
  analysis config.
- Major comparator sets are frozen for proximal tubule, TAL, DCT1, a curated
  late-DCT/CNT context set, principal and intercalated cells, podocytes,
  endothelium, fibroblasts, and immune cells.

The broad-expression table distinguishes target expression, true
multi-compartment breadth, and lack of distal specificity. `target_expressed`
requires maximum distal-target CPM at least 1. `broadly_expressed` is true only
when a target-expressed gene is detected above the configured floor in at least
four unrelated compartments. This is the flag used by the phosphoproteomic
broad-expression sensitivity.

The separate `non_distal_specific_or_broad` compatibility flag preserves the
earlier combined rule: a target-expressed gene is flagged when it is truly broad
or when its maximum unrelated-compartment expression is at least half its
maximum distal-target expression. Data-driven DCT signatures continue to use
this stricter specificity exclusion, so separating the meanings does not
silently broaden the frozen signatures. A gene absent from the distal target
but specific to one unrelated compartment is false for both flags.

The strict DCT1/DCT2 discovery thresholds are absolute log2 fold change at
least 1, BH FDR at most 0.05, target-cell detection at least 20%, and the same
direction in all three biological-replicate pairs. The transition discovery
rule follows the production plan: DCT2-minus-DCT1 log2 fold change at least
0.5, DCT2 detection at least 20%, and the same direction in all three pairs;
it does not add an unplanned discovery-FDR gate. External DCT-to-CNT retention
requires both an observed log2 fold change of at least -0.5 and a one-sided
lower confidence bound above -1 with BH FDR at most 0.05.

### Commands

```bash
venv/bin/python scripts/subtype_reference/01_inventory_inputs.py \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --output-dir data/processed/v13_dct_reference/inventory

Rscript scripts/subtype_reference/02_gse228367_pseudobulk.R \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --output-dir data/processed/v13_dct_reference/gse228367

Rscript scripts/subtype_reference/02b_gse150338_segment_validation.R \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --output-dir data/processed/v13_dct_reference/gse150338

Rscript scripts/subtype_reference/02c_gse150338_fine_subtype_pseudobulk.R \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --output-dir data/processed/v13_dct_reference/gse150338_fine

venv/bin/python scripts/subtype_reference/03_atlas_pseudobulk.py \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --input data/external/single_cell_atlases/mouse_kidney_atlas/mka.h5ad \
  --output-dir data/processed/v13_dct_reference/mouse_kidney_atlas \
  --reference-label mouse_kidney_atlas \
  --source-study-column Origin \
  --cell-type-column Celltype_finest \
  --fallback-cell-type-column Celltype

venv/bin/python scripts/subtype_reference/04_build_frozen_signatures.py \
  --config config/dct_subtype_reference_freeze_v1.yaml \
  --output-dir data/processed/v13_dct_reference \
  --discovery data/processed/v13_dct_reference/gse228367/gse228367_dct2_vs_dct1_paired_pseudobulk.tsv \
  --validation data/processed/v13_dct_reference/gse150338_fine/gse150338_fine_subtype_validation.tsv \
  --segment-validation data/processed/v13_dct_reference/gse150338/gse150338_segment_transition_validation.tsv \
  --atlas data/processed/v13_dct_reference/mouse_kidney_atlas/atlas_compartment_expression.tsv.gz
```

### Current input status and limitations

- Both author-separated GSE228367 control objects are present and their
  SHA-256 hashes match the frozen manifest. Their RDS count slots are not used:
  25,155 of 25,155 subtype-member barcodes map exactly to the official filtered
  10x matrices, and all six reconstructed pseudobulks contain integer counts.
- Both official GSE150338 references are present and checksum-verified: the
  microdissected segment TPM matrix and the author-integrated Seurat RData.
  Fine cell types are a frozen marker-based mapping of integrated clusters,
  not an embedded author cell-type field.
- The Mouse Kidney Atlas is present and checksum-verified (MD5
  `6a2e53086f100acffe99c054d3e8b7e9`). Full `raw.X` contains 16,711 genes;
  132,275 of 141,401 cells (93.55%) map to a frozen compartment, yielding 65
  retained source-study-by-compartment pseudobulks. Every required compartment
  is represented in 4–8 source studies. The atlas supports cross-compartment
  specificity, not animal-level p-values.

The workflow itself performs no downloads. Any future missing input generates
an explicit inventory and signature-gate record.

### Frozen handoff

The completed flight-blind build contains 6 `DCT1_core`, 12
`strict_DCT2_peaked`, 27 `DCT2_CNT_transition`, 17
`DCT2_CNT_external_validation`, and 29 literature-frozen `ASDN` genes. The
independent external set has `analysis_role=external_validation`; it is
available for a directional-concordance gate but is not part of the two-set
primary multiplicity family. These counts were frozen without consulting
phosphoproteome observability or flight effects.

<a id="dct-asdn-phospho-reanalysis-plan-2026-07-28"></a>

> **Source:** `docs/DCT_ASDN_PHOSPHO_REANALYSIS_PLAN_2026-07-28.md` · **Status:** historical plan

## Prospective DCT2/CNT–ASDN phosphoproteomic reanalysis

**Status:** Frozen replacement analysis specification  
**Frozen:** 2026-07-28  
**Starting repository commit:** `1d165c4`  
**Historical status:** Written after exploratory v11/v12 results were known  
**Controlling config:** `config/dct_asdn_phospho_reanalysis.yaml`

### 1. Primary question

After excluding prespecified canonical NCC/DCT1 machinery, are
flight-associated parent-gene phosphosite effects disproportionately shifted
toward lower phosphorylation among independently defined DCT2/CNT-transition or
aldosterone-sensitive distal-nephron (ASDN) programs?

The biological object is a set of **parent proteins associated with an external
cell-expression program**. Whole-kidney phosphoproteomics cannot assign a
phosphosite to a DCT2 or CNT cell, so neither the analysis nor the manuscript may
claim cell-of-origin localization.

### 2. Experimental estimand and unavoidable design limitation

The experimental contrast is ten space-flight versus ten ground-control WT
female kidneys from OSD-462/RR-10, split evenly across two TMTpro plexes.

The primary phosphosite effect is the plex-adjusted flight-minus-ground
difference in log2 official scaled reporter signal after channel median
centering. Uncentered official-scaled signal and channel-centered unscaled
signal-to-noise sums are prespecified sensitivities. The primary effect is a
**relative, site-specific phosphorylation estimand**. It is not an estimate of
absolute global phosphorylation.

Condition occupies the same reporter-channel ranges in both plexes. Reporter
position is therefore aliased with condition. No downstream model or label
permutation can remove that physical design limitation. The limitation must be
reported, and a strong biological headline requires concordance across the
predeclared normalization sensitivities and an orthogonal validation rationale.

### 3. Gate 0: sample and phosphopeptide provenance

No biological enrichment result may be promoted unless all of the following are
emitted and pass:

1. Exact sample, animal, condition, genotype, sex, plex, reporter, raw-file, and
   inclusion table.
2. Reconciliation of legacy `iTRAQ` metadata with the detailed TMTpro protocol.
3. NCC/SPAK peptide table containing accession/isoform, modified sequence,
   residue identity, site position, localization score, quantified-spectrum
   count, reporter completeness, and overlap with composite features.
4. Canonical regulatory-site annotation based on residue identity and literature,
   not position alone.
5. Separation of NCC Y65/Y68 features from the canonical
   SPAK/OSR1-regulated Ser/Thr set.
6. Deduplication of overlapping single/composite phosphoforms.

The primary global analysis uses uniquely localized, singly modified
phosphoforms with localization score at least 19. A localization-score threshold
of 13 and a deduplicated multi-modified analysis are sensitivities.

Filtering is label-blind: at least 16 of 20 finite reporter values and at least
6 of 10 finite values in each plex. Filtering is frozen before label
permutation.

### 4. Flight-blind subtype and compartment references

#### 4.1 Discovery reference

Use the three normal-potassium GSE228367 biological replicates. Sum raw counts
within each biological replicate and subtype. Fit paired DCT2-versus-DCT1
pseudobulk differential expression with edgeR quasi-likelihood or an equivalent
count model.

Record log2 fold change, FDR, counts per million, detection fraction, and
direction in every biological-replicate pair.

#### 4.2 Gene-set definitions

- **DCT1 core:** DCT1>DCT2 log2FC at least 1, FDR at most 0.05, detection at
  least 20%, same direction in all three pairs, and passing the frozen combined
  distal-specificity/breadth exclusion.
- **Strict DCT2-peaked:** DCT2>DCT1 log2FC at least 1, FDR at most 0.05,
  detection at least 20%, same direction in all three pairs, externally
  directionally validated, and passing the frozen combined
  distal-specificity/breadth exclusion.
- **DCT2/CNT transition:** DCT2>DCT1 log2FC at least 0.5, same direction in all
  three pairs, DCT2 detection at least 20%, retained or increased in CNT in the
  validation reference, and passing the frozen combined
  distal-specificity/breadth exclusion.
- **ASDN:** the literature-defined set frozen in the controlling config. It is
  not called DCT2-specific.

Strict-set FDR thresholds are not relaxed if a set is small or empty. The
transition set uses a predeclared effect/consistency/validation rule because
DCT2 is biologically transitional and the discovery reference has only three
replicates.

#### 4.3 Independent validation and broad-expression flag

Validate subtype direction in GSE150338 or an equivalent independent
distal-nephron reference. Use a whole-kidney atlas to distinguish DCT2-peaked,
DCT2/CNT-shared, ASDN-shared, truly multi-compartment broad genes, and genes
that fail the stricter distal-specificity screen.

The validation reference defines cell-expression identity only. It is not
another spaceflight result.

Build comparator sets for proximal tubule, thick ascending limb, DCT1,
DCT2/CNT, principal cells, intercalated cells, podocytes, endothelium,
fibroblasts, and immune cells using the same flight-blind rules.

### 5. Site and parent-gene effects

For each eligible unique phosphoform, calculate the flight-minus-ground
contrast within each plex and average the two estimable plex contrasts with
equal weight. With complete balanced data this is equivalent to the flight
coefficient from `log2 reporter signal ~ flight + plex`; the explicit
within-plex form keeps the exchangeability structure visible when a site has
missing reporters.

Positive parent-gene scores mean lower phosphorylation in flight:

- **Primary:** median of `-beta_site` within each parent gene.
- **Sensitivity 1:** arithmetic mean of `-beta_site`.
- **Sensitivity 2:** one-sided maxmean, the mean of
  `max(-beta_site, 0)`.

No primary score uses a nominal-p membership gate or selects the lowest-p site.

For each parent gene, standardize the observed score against that gene's own
animal-label-permutation distribution. This calibrates site count, missingness,
and within-gene site structure.

### 6. Experimental null and set statistic

Permute five flight and five ground labels within each plex, using the same
permuted assignment for every phosphosite. There are
`choose(10,5)^2 = 63,504` balanced assignments, so the primary analysis uses
exact enumeration.

For every assignment:

1. Refit all site effects.
2. Recompute parent-gene scores.
3. Recompute gene-specific standardized scores.
4. Recompute every set statistic and exclusion tier.

The primary competitive statistic is:

`mean(Z_gene in set) - mean(Z_gene in eligible non-set background)`.

The self-contained set mean is secondary. Empirical p values use the exact
permutation distribution with the observed assignment included.

The two primary sets, DCT2/CNT-transition and ASDN, form one max-T
family-wise-error-controlled family. Kidney-compartment comparisons form a
separate prespecified family with BH correction.

### 7. Canonical-axis exclusions

The primary "beyond the canonical axis" analysis removes:

- `Slc12a3`
- `Stk39`
- `Oxsr1`
- `Wnk4`

A stricter sensitivity additionally removes `Wnk1` and all manually selected
NCC/SPAK anchor phosphoforms.

The broad-expression sensitivity excludes only target-expressed genes detected
across at least the configured number of unrelated kidney compartments. The
stricter combined distal-specificity/breadth flag remains a reference-signature
construction rule and is not substituted for this sensitivity. No post-result
manual scaffold blacklist is allowed.

### 8. Robustness and claim gates

A DCT2/CNT or ASDN claim passes only if:

1. At least eight phosphoproteome-observable genes remain after the primary
   canonical-axis exclusion.
2. The competitive effect is positive.
3. The exact max-T-adjusted permutation p is at most 0.05.
4. Direction is unchanged in the raw-signal and official-scaled-signal
   normalization sensitivities.
5. Direction remains positive after broad-expression exclusion.
6. Direction remains positive in every leave-one-gene-out analysis.
7. An independently derived subtype signature gives a concordant direction.
8. The result is not equally or more strongly explained by unrelated kidney
   compartment sets.

The strict DCT2/CNT title requires both the transition set and the independent
validation signature to pass. If only ASDN passes, the title and claim must say
ASDN rather than DCT2. If neither passes, the DCT2/CNT extension is rejected.

### 9. Secondary analyses

The following are supportive only:

- Nominal-p contingency tables.
- Matched annotation-label permutation.
- Motif-based KSEA.
- Parent-protein subtraction.
- Composition adjustment.
- RNA recurrence and RNA–protein concordance.

KSEA must be described as motif compatibility from the same phosphosite data,
not independent validation. Lower phosphorylation outside functionally verified
sites must not be equated automatically with lower parent-protein activity.

### 10. Required outputs

Every run writes:

- Input, config, code, and output hashes.
- Git commit and dirty-state summary.
- Complete sample/channel table.
- Peptide/residue provenance table.
- Reference-gene tables and validation results.
- Eligible-site and parent-gene score tables.
- Exact permutation results.
- Exclusion, normalization, broad-expression, and leave-one-gene-out results.
- Kidney-compartment forest-plot data.
- A machine-readable claim-decision file.

The manuscript is rewritten only after the claim-decision file is produced.

<a id="v13-continuous-phospho-inference"></a>

> **Source:** `docs/v13_continuous_phospho_inference.md` · **Status:** historical

## V13 continuous parent-gene phosphoproteomic inference

### Purpose

This analysis answers one prospectively frozen question:

> After excluding the established NCC/DCT1 axis, is flight-associated
> phosphosite suppression disproportionately concentrated in independently
> defined DCT2/CNT-transition or aldosterone-sensitive distal-nephron programs?

The implementation is
[`src/v13/continuous_phospho_inference.py`](../src/v13/continuous_phospho_inference.py).
The executable wrapper is
[`scripts/v13/run_continuous_phospho_inference.py`](../scripts/v13/run_continuous_phospho_inference.py).
All production choices are read directly from
[`config/dct_asdn_phospho_reanalysis.yaml`](../config/dct_asdn_phospho_reanalysis.yaml).
The inference code does not build or alter the external subtype signatures.

### Primary estimand

No nominal phosphosite p-value threshold is used to define the primary
endpoint.

1. Load the official scaled signal from `siteQuant_360`.
2. Log2-transform it and median-center each channel within plex.
3. Apply the label-blind site filter:
   localization score at least 19, one modified residue per analytical
   phosphoform, no composite feature, at least 16/20 finite values, and at
   least 6/10 finite values in each plex.
4. De-duplicate by accession plus modified-peptide/phosphoform identity.
5. For every balanced label assignment, calculate FL-GC separately in each
   plex. Each plex must have at least 3 finite reassigned FL and 3 finite
   reassigned GC values. The site effect is the equal-weight mean of the two
   valid plex contrasts.
6. Collapse sites to a parent-gene score:

   `median(-site FL-GC effect)`.

   Positive values therefore mean lower phosphorylation in flight. Signed mean
   and one-sided maxmean are sensitivity scores.
7. Calibrate every parent gene against its own label-permutation null:

   `Z_g = (G_observed - mean(G_null)) / sd(G_null)`.

8. Test a frozen set competitively:

   `mean(Z in set) - mean(Z in eligible non-set background)`.

   The self-contained set mean is secondary.

The primary randomization p-value is obtained by rerunning the complete site,
gene, and set statistic under every balanced within-plex assignment. With two
10-channel plexes and 5 FL/5 GC labels in each, there are
`choose(10, 5)^2 = 63,504` assignments.

### Fixed inference universe under missingness

The 6/10 label-blind completeness rule does not mathematically guarantee that
every site will satisfy 3/3 under every reassignment. The code therefore:

- records the number of valid site and parent-gene statistics for every
  assignment;
- records each site's fraction of valid assignments; and
- fixes each score's inferential gene universe to genes with a finite observed
  Z and a valid parent-gene statistic in every assignment used for null
  calibration.

Set membership consequently does not vary across permutations. In sampled
smoke mode, that guarantee applies only to the sampled assignments; smoke
outputs are never confirmatory results.

### Frozen multiplicity and robustness

- DCT2/CNT-transition and ASDN are one primary family. Their competitive
  statistics use maxT family-wise adjustment.
- Major kidney compartment comparators use Benjamini-Hochberg adjustment in
  their declared family.
- Canonical exclusions are nested: the primary exclusion removes `Slc12a3`,
  `Stk39`, `Oxsr1`, and `Wnk4`; the strict exclusion additionally removes
  `Wnk1`.
- Leave-one-gene-out statistics rerun the permutation comparison for every
  member.
- The secondary annotation null matches set size within bins of site count,
  intensity, and missingness. It is restricted to the primary profile, parent
  score, canonical exclusion, and frozen primary sets; it does not replace the
  animal-label null.
- True multi-compartment broad-expression exclusion, the stricter
  non-distal-or-broad diagnostic, localization score 13, position-level
  de-duplication, a deduplicated multi-modified/composite phosphoform universe,
  uncentered official-scaled signal, summed S/N signal, and parent-protein
  subtraction are explicit sensitivity profiles.

Composite localization strings are parsed component by component and the
minimum component score must pass. The Stage-0 table is also checked for
isolated qualified NCC/SPAK anchor phosphoforms. There are none in the current
workbook, so the configured strict feature removal is an explicit, recorded
no-op rather than an unimplemented sensitivity.

Parent-protein subtraction is recalculated within every label assignment from
the protein workbook. A fixed observed protein coefficient is not subtracted
from permuted phosphosite effects.

### Normalization equivalence

The code audits the ratio between official scaled signal and summed S/N for
every row and plex. In the current workbook this ratio is effectively constant
within a row/plex, so uncentered log2 FL-GC contrasts are algebraically
equivalent. Scaled-versus-summed output is therefore a provenance audit, not
independent validation. Channel-centered versus uncentered is the meaningful
normalization sensitivity.

No normalization resolves the study's condition-to-reporter-tag aliasing. The
manifest carries that limitation explicitly.

### Claim gates

`claim_gates.tsv` reports pass, fail, or non-evaluable for each frozen gate:

- at least eight observable genes;
- positive competitive effect;
- primary-family maxT below alpha;
- every leave-one-gene-out competitive effect positive;
- centered-versus-uncentered and official-scaled-versus-summed-S/N direction
  concordance;
- one complete leave-one-gene-out result for every observable set member;
- positive true multi-compartment broad-expression-exclusion result;
- positive strict canonical-exclusion result;
- an independently derived `DCT2_CNT_external_validation` direction for a
  DCT2/CNT claim; and
- no unrelated kidney compartment with an equal or larger competitive effect.

If `DCT2_CNT_external_validation` is absent, the DCT2/CNT gate is
non-evaluable—not failed. `claim_tier.tsv` reports exactly one of:
`DCT2_CNT`, `ASDN_only`, `neither`, or `non_evaluable`.

The statistical tier is separate from publication promotion. The machine
output cannot permit a promoted biological title while condition remains
perfectly aliased with reporter-tag blocks. A title claiming extension from a
canonical NCC/SPAK anchor is additionally blocked because Stage 0 found no
isolated qualified anchor phosphoform. When DCT2/CNT is under-covered and ASDN
fails, the tier is `neither`: no beyond-axis claim is supported, while the
DCT2/CNT component is still described as non-evaluable rather than null.

### Run commands

Deterministic smoke run:

```bash
venv/bin/python scripts/v13/run_continuous_phospho_inference.py \
  --config config/dct_asdn_phospho_reanalysis.yaml \
  --output-dir data/results/run_YYYYMMDD_v13_continuous_phospho_smoke \
  --smoke
```

The smoke mode uses the observed assignment plus 31 deterministic balanced
null assignments and 100 matched-observability draws. It exercises every
selected profile and output contract but must not be cited.

Exact production run:

```bash
venv/bin/python scripts/v13/run_continuous_phospho_inference.py \
  --config config/dct_asdn_phospho_reanalysis.yaml \
  --output-dir data/results/run_YYYYMMDD_v13_continuous_phospho_exact
```

Run selected profiles while debugging:

```bash
venv/bin/python scripts/v13/run_continuous_phospho_inference.py \
  --config config/dct_asdn_phospho_reanalysis.yaml \
  --output-dir /tmp/v13_primary_smoke \
  --profile primary \
  --smoke
```

Do not launch or interpret the exact run until the flight-blind
`frozen_gene_sets.tsv` and its independent validation set pass their own
reference-builder gates.

### Output contract

| Artifact | Meaning |
|---|---|
| `set_level_permutation_inference.tsv` | Competitive and self-contained set statistics, empirical p-values, maxT, and comparator BH |
| `parent_gene_null_calibration.tsv` | Observed gene scores, gene-specific null mean/SD, Z, observability, and fixed-universe eligibility |
| `leave_one_gene_out.tsv` | Per-member deletion statistics and empirical p-values |
| `matched_observability_sensitivity.tsv` | Secondary gene-annotation null |
| `site_universe_<profile>.tsv` | Exact sites/phosphoforms used in each profile and permutation-validity frequency |
| `site_filter_audit.tsv` | Label-blind exclusion counts |
| `assignment_validity.tsv` | Valid site/gene counts for every assignment |
| `fixed_universe_attrition.tsv` | Site/gene attrition imposed by all-assignment estimability |
| `normalization_*audit.tsv` | Scaled-versus-summed algebraic-equivalence diagnostics |
| `claim_gates.tsv` | Machine-readable gate status |
| `claim_tier.tsv` | Statistical tier plus separate publication-promotion decision and blockers |
| `manual_anchor_exclusion_audit.tsv` | Stage-0-qualified anchor count and strict-exclusion equivalence check |
| `manifest.json` | Input hashes, commit, frozen estimands, limitations, and run mode |
| `provenance_manifest.json` | Post-run code, input, output, commit, and complete dirty-state hashes; generated after reporting |

After generating the read-only report, finalize provenance so every delivered
artifact is hashed without recursively hashing the provenance file itself:

```bash
venv/bin/python scripts/v13/finalize_inference_provenance.py \
  --run-dir data/results/run_YYYYMMDD_v13_continuous_phospho_exact
```

### Definitive production outcome

The corrected exact production run is
`data/results/run_20260729_v13_continuous_phospho_exact_final/`.
It completed all nine declared profiles and all 63,504 balanced assignments.
The machine-readable decision is:

- overall statistical tier: `neither`;
- DCT2/CNT: `non_evaluable` (5 observable genes; minimum 8);
- ASDN: `fail` despite a positive primary statistic, because the podocyte
  comparator is stronger;
- publication promotion: blocked by reporter-tag aliasing and zero isolated
  Stage-0-qualified canonical NCC/SPAK phosphoforms.

The read-only figures, robustness tables, and claim summary are under the
run's `reporting/` directory. `provenance_manifest.json` hashes the delivered
run outputs and the code and inputs used to generate them.

### Interpretation boundary

The unit attached to a subtype set is a parent protein, not a cell. Even a
passing DCT2/CNT set result means that parent proteins associated with an
external DCT2/CNT program carry disproportionate phosphorylation suppression
in whole-kidney tissue. It does not localize those sites to DCT2/CNT cells.

<a id="v13-reporting"></a>

> **Source:** `docs/v13_reporting.md` · **Status:** historical

## V13 inference reporting

`src/v13/reporting.py` is a read-only reporting layer for a completed v13
continuous phosphoproteomic inference directory. It does not refit sites,
recalculate parent-gene scores, rerun permutations, alter frozen memberships,
change multiplicity correction, or reevaluate claim gates.

Run it after either a smoke or exact inference:

```bash
MPLCONFIGDIR=/tmp/rrrm2-mpl-cache \
venv/bin/python scripts/v13/build_inference_report.py \
  --input-dir data/results/<v13-inference-run>
```

The default destination is `<v13-inference-run>/reporting`. A separate
destination can be supplied with `--output-dir`.

### Outputs

- `claim_decision_summary.tsv` and `.md`: one row per frozen primary claim,
  including the claim tier, exact gate status, primary statistic, empirical
  p-value, family-adjusted p-value, failed or non-evaluable gates, statistical
  eligibility, the separate publication-promotion status and blockers, design
  warning, and permitted-claim boundary. This keeps DCT2/CNT coverage
  non-evaluability distinct from an ASDN claim-gate failure.
- `primary_compartment_enrichment.tsv`, `.png`, `.svg`, and `.pdf`: the declared
  primary competitive test across the nephron and kidney-compartment
  comparators. The plotted horizontal bars are permutation-null intervals,
  not effect-size confidence intervals. Sets below the frozen minimum
  observable-gene count are shown explicitly as non-evaluable.
- `leading_parent_gene_matrix.tsv`, `.png`, `.svg`, and `.pdf`: observable ASDN and
  DCT2/CNT members ranked by primary parent-gene Z. The table retains raw
  score, site count, parent-protein-subtracted sensitivity where available,
  frozen subtype/ASDN annotations, and the true multi-compartment
  broad-expression flag. The flag is derived first from the run-internal
  `exclude_multicompartment_broad_expression` profile so that a subsequently
  rebuilt external reference cannot change an old report. The stricter
  `exclude_non_distal_or_broad_expression` profile remains a separate
  diagnostic and is not mislabeled as a broad-scaffold exclusion.
- `robustness_profiles_exclusions.tsv` and `.md`: the frozen primary score and
  competitive test across every executed profile and canonical-axis
  exclusion. Missing set rows are represented as non-evaluable rather than
  silently omitted.
- `report_manifest.json`: source run, smoke/exact status, output paths, and an
  explicit statement that inference was not recomputed.

Smoke reports carry a visible warning and must not be cited as inferential
results. Exact label permutation still cannot remove the OSD-462
condition-to-reporter-tag alignment recorded in the inference manifest.
Reporting also surfaces the summed-S/N normalization-direction gate and
leave-one-gene-out completeness gate directly from `claim_gates.tsv`; it never
recomputes either.

<a id="v13-compartment-adversarial-audit-plan-2026-08-02"></a>

> **Source:** `docs/V13_COMPARTMENT_ADVERSARIAL_AUDIT_PLAN_2026-08-02.md` · **Status:** historical

## V13 kidney-compartment adversarial audit

**Frozen:** 2026-08-02  
**Status:** post-hoc adversarial audit; primary podocyte and mesenchymal/stromal
results were already known. This is not a preregistration and cannot convert an
exploratory result into confirmatory evidence.

### Question

After applying one analysis to all major kidney compartments, does any
flight-labelled-channel phosphosite signal survive marker-specificity,
observability, normalization, parent-protein, contributor-stability, and
protein-class controls?

The inferential object is an externally annotated **parent protein** in
whole-kidney phosphoproteomics. It is not a cell of origin, a clinical kidney
injury endpoint, or proof of a spaceflight effect. Condition is perfectly
aliased with reporter-tag blocks in both plexes.

### What is already complete and will not be recomputed unnecessarily

The definitive v13 run already provides 63,504 balanced within-plex label
assignments, three parent-gene statistics, site-quality profiles, uncentered
and summed-signal profiles, parent-protein subtraction, and complete
leave-one-gene-out inference for the original capped atlas sets. Existing
reporter-position and phospho-versus-protein block diagnostics are also
retained.

NCC/SPAK cannot be used as a publication-grade positive control: Stage 0 found
zero isolated qualified canonical phosphoforms. A moderated fourth gene score
is not added post hoc because gene-specific exact-null standardization already
calibrates the declared scores, and another estimator cannot repair the tag
alias.

### Frozen marker tiers

The Mouse Kidney Atlas is kidney-only. It can support *within-kidney
compartment specificity*, not organ-level “kidney restriction.” For each of
ten compartments, genes must first have target mean CPM >= 1, target detection
in at least half of source studies, and target expression at least twofold
above every other mapped kidney compartment.

Five sets are then emitted per compartment:

1. `all_enriched`: every gene passing the twofold rule, with no top-200 cap;
2. `within_kidney_not_broad`: fewer than four non-target compartments meet
   CPM >= 1 and source-study detection >= 0.5;
3. `high_specificity`: target/max-other >= fourfold and target study detection
   >= 0.75;
4. `broad_enriched`: at least four non-target compartments meet the expression
   and detection thresholds;
5. `scaffold_excluded`: `all_enriched` after removing a frozen union of KEGG
   adhesion, ECM, focal-adhesion, actin, tight-junction, and vascular
   smooth-muscle genes.

The atlas `DCT_general` label is reported as `DCT1_context`; it is not true
subtype-resolved DCT1. The `DCT2_CNT_atlas` label is reported as
`DCT2_CNT_context`. The atlas fibroblast/stroma/pericyte grouping is reported
as `mesenchymal_stromal`.

### One exact family, in both directions

All 50 compartment-by-tier sets plus the broad structural/scaffold control are
one family. The primary profile is the qualified, singly modified,
non-composite, localization-score >= 19 universe. The primary statistic is the
competitive mean standardized parent-gene suppression score. All 63,504
balanced assignments are enumerated.

The run reports upper-tail, lower-tail, one-sided maxT, and two-sided
max-|T| familywise values. The max-|T| result across all 51 sets is the frozen
multiplicity decision for the primary median score. The signed-mean and
one-sided-maxmean sensitivities repeat the same 51-set family separately; they
are not a joint correction across all three score definitions. A negative
statistic is not silently converted into a new “increased phosphorylation”
story.

### Secondary observability null

For each of the ten `all_enriched` compartment sets and the scaffold control,
annotation labels are shuffled within propensity strata derived from:

- quantified site count;
- median phosphopeptide signal;
- missingness;
- phosphopeptide count;
- parent-protein availability;
- parent-protein abundance; and
- parent-protein peptide count.

There are 10,000 matched draws. The eleven p-values form one BH family. This
secondary gene-label null asks whether an annotation is unusual among similarly
observable genes; it does not replace the animal-label permutation.

### Contributor and sensitivity requirements

For each compartment the audit emits every leave-one-gene-out statistic,
positive-contribution concentration, top contributors, scaffold overlap,
uncentered direction, summed-signal direction, and parent-protein-adjusted
direction. Grey60 overlap is descriptive and cannot validate a phosphosite
result unless the overlapping genes are themselves observable and shifted.

A candidate survives the post-hoc adversarial gate only if all of the
following hold:

1. `all_enriched` is positive with max-|T| FWER <= 0.05;
2. median, signed mean, and one-sided maxmean statistics are all positive;
3. every leave-one-gene-out statistic remains positive;
4. the high-specificity tier has at least eight observable genes and remains
   positive;
5. the seven-covariate observability-matched BH q <= 0.05;
6. uncentered and parent-protein-adjusted directions remain positive;
7. no gene supplies >10% and the top ten supply <=50% of total positive Z.

Passing this gate would justify only a statement about concentration among
compartment-enriched parent proteins. It cannot override reporter-block alias,
whole-kidney dilution, lack of cell localization, or absence of renal
physiology, urine, histology, GFR, albuminuria, electrolyte, or injury-marker
measurements.

### Clinical-assay translation

The user-proposed clinical assay framework is used only to build a descriptive
observability map. Tissue RNA/protein/phosphopeptide coverage is not equated
with the corresponding serum or urine assay. No cancer analysis is performed
because the repository has neither renal-mass imaging nor tumor tissue.

### Stop rule

If no compartment survives the frozen adversarial gate, compartment mining in
OSD-462 stops. Remaining credible directions must then be design/methods work,
matched-library robustness, or new data acquisition with urine, histology,
physiology, and segment-resolved validation—not another post-hoc compartment
narrative.

---

# Part: Grey60 (retired, no-go)

<a id="grey60-adversarial-reanalysis-plan-2026-07-29"></a>

> **Source:** `docs/GREY60_ADVERSARIAL_REANALYSIS_PLAN_2026-07-29.md` · **Status:** historical

## Grey60 adversarial go/no reanalysis

**Authorized:** 2026-07-29  
**Status:** locked before the main adversarial rerun  
**Configuration:** `config/grey60_adversarial_reanalysis.yaml`

### Scope and disclosure

This analysis asks whether the historical 48-gene Grey60 result can support a
standalone paper. It is a prospective lock for the tests below, not a
preregistration that predates Grey60's discovery. The Grey60 genes, the
OSD-771 stratum effects, the old external projections, the preservation tables,
and a preliminary OSD-462 library-discordance screen were already known when
this document was written.

The primary proposition is deliberately narrow:

> In OSD-771 bulk kidney, the frozen 48-gene Grey60 score shows an
> ISS-terminal-associated FLT-minus-GC shift across ages that is not explained
> by a few genes or mice, technical or bulk-composition covariates, or merely
> the larger GC-derived green module, and recurs directionally in compatible
> terminal kidney cohorts.

The analysis cannot establish causal microgravity activation, a cell-intrinsic
response, kidney specificity, TLR4 causality, or network rewiring. OSD-771 arm
is inseparable from mission duration, live return/recovery, euthanasia
location, preservation, and dissection context. The correct exposure label is
therefore **ISS-terminal-associated**, not simply **spaceflight-induced**.

### Frozen object and inputs

- Membership is the 48 Ensembl IDs in
  `data/results/run_20260505_remediated_2500g/wgcna/module_gene_lists/grey60.txt`.
- Membership SHA-256:
  `cfefe6ff93204aa3a9607dd8cf8456a7f07b8980bf1b8ef51d731f074445a685`.
- Primary internal expression is the technically and composition-residualized
  Rtech matrix from `run_20260408_191759_2500g`.
- The primary score is the unweighted mean of per-gene z scores across the 48
  frozen genes. Its orientation is fixed to agree with saved ME17.
- Sensitivity scores are median-z, fixed historical kME-weighted mean-z, and
  saved ME17.
- OSD-771 inference uses one biological kidney per animal. External studies
  use the first NASA-designated technical replicate.
- External biological units are animals and cohorts, never genes.

### Gate A — internal, selection-adjusted evidence

1. Fit `score ~ Flight * Age * Arm` in the 40 OSD-771 FLT/GC mice.
2. Permute FLT/GC labels within the four Age-by-Arm strata, preserving 5/5
   allocation, for 100,000 Monte Carlo assignments.
3. On every assignment, refit all 20 non-grey saved module eigengenes and
   evaluate all seven factorial terms plus four stratum-specific flight
   contrasts. The null maximum is therefore over 220 inspected tests.
4. Grey60's expected-direction family-wise maxT p value must be at most 0.05.
5. A 10,000-replicate stratified animal bootstrap must place the pooled ISS-T
   FLT-minus-GC 95% interval entirely above zero. Both age-specific ISS-T point
   estimates must be positive.

Failure retires Grey60 as a post-selection discovery.

### Gate B — flight-blind recovery and compactness

1. Rebuild signed bicor WGCNA on BSL+VIV only (40 mice), selecting variable
   genes inside that reference only. Match the resulting modules to Grey60 by
   overlap without using FLT/GC labels.
2. Flight-blind recovery requires at least 24/48 genes, overlap BH q at most
   0.05, Jaccard at least 0.30, and a positive projected ISS-T effect with
   blocked-permutation p at most 0.05.
3. Audit the existing GC-only network by overlap rather than module color.
   The known 20.57 preservation statistic belongs to a 439-gene GC module
   containing 40 Grey60 genes; it is not compact-Grey60 preservation. The
   combined-network Grey60 statistic is 7.80.
4. Compare the Grey60 subset inside that GC module against the remainder and
   10,000 reference-mean/variance-matched subsets of equal size. Grey60 must
   exceed the remainder and the 95th matched-subset percentile.
5. Run the 27-member WGCNA grid:
   max genes {2,500, 5,000, 10,000}, minimum module size {20, 30, 50}, and
   merge height {0.15, 0.25, 0.35}. Recovery/co-clustering must pass in at
   least 18/27 specifications and the projected ISS-T effect must be positive
   in at least 22/27.

Failure means there is no compact-module paper, even if a broad ECM program
shifts.

### Gate C — animal/gene influence and coherence

- Every leave-one-mouse-out and leave-one-gene-out pooled ISS-T effect remains
  positive.
- Mean-z, median-z, kME-weighted mean-z, and ME17 agree in sign.
- Removing the top 1, 5, and 10 kME genes preserves a positive point estimate.
- Removing Grey60 genes overlapping independent endothelial/fibroblast marker
  panels preserves a positive point estimate.
- At least 32/48 gene-wise ISS-T contrasts are positive, with exact sign-test
  p at most 0.05.
- No gene contributes more than 20% of the sum of absolute gene contrasts.

### Gate D — technical, composition, and baseline falsification

1. Recompute the score from local VST data.
2. Fit a parsimonious technical model using library batch and scaled log depth,
   rRNA contamination, and RNA QA; then add composition PC1-PC2 derived from
   the ten CLR proportions.
3. Use HC3 uncertainty plus blocked Freedman-Lane permutation.
4. Rtech and VST effects must agree in direction; the composition-adjusted
   ISS-T coefficient must be positive, retain at least 50% of the unadjusted
   magnitude, have VIF below 5, and keep its direction when each nuisance
   covariate is omitted.
5. In BSL+VIV samples, an analogous arm-related pattern must not reproduce a
   large baseline artifact: maxT p must exceed 0.05 and absolute Hedges g must
   be below 0.5.

### Gate E — compatible external recurrence

- Terminal-study family: OSD-102, OSD-163, OSD-253 C57BL/6J, and OSD-462 WT.
- OSD-253 is synthesized within study across duration. The same-run original
  GC is primary but has a light-spectrum alias; white-light rerun GC is a
  sensitivity and is never double-counted.
- OSD-462's primary cohort score averages the three preparation-specific
  standardized scores within each animal. Preparation-by-flight interaction
  and each preparation are reported; no preparation may be selected because
  of its observed sign.
- OSD-513 is live-return, is a recovery-context moderator, and cannot rescue a
  failed terminal analysis.
- Report Hedges g and sampling variance per study, random-effects REML with
  Hartung-Knapp uncertainty, I-squared, study weights, and leave-one-study-out
  synthesis. DerSimonian-Laird is sensitivity only.

External recurrence passes only if at least 3/4 terminal-study point estimates
are positive, the pooled 95% interval is entirely above zero, I-squared is
below 60%, every leave-one-study pooled point estimate is positive, and no
study contributes more than 50% of the weight.

Failure retires Grey60 as a recurrent biological module paper. A positive
OSD-513 result alone is explicitly insufficient.

### Gate F — generic ECM/injury specificity

Compare Grey60 against frozen endothelial, fibroblast, podocyte, nephron,
ECM-remodeling, fibrosis, angiogenesis, EMT, TGF-beta, hypoxia, and wound
healing signatures. The Grey60 context effect must remain positive and retain
at least 50% of its magnitude after independent endothelial/fibroblast score
adjustment, and it must exceed the 95th percentile of expression/variance
matched 48-gene sets.

Failure does not change Gate E, but restricts wording to a generic
vascular/interstitial ECM or composition-associated state. Kidney specificity
cannot be tested with the kidney-only local cohort collection.

### Overall decision

Grey60 is a **GO** only if Gates A-E all pass. Gate F determines whether the
word *distinct* is justified. There are no rescue databases or additional
post-hoc signatures after a failed gate.

If Grey60 fails, the repository-wide alternative-direction audit ranks
directions by identifiability, independence, novelty, and local data
availability rather than by nominal p value.

### Execution audit amendment and final status

The completed analysis produced a NO-GO decision. Before the final external
result was issued, code audit identified and corrected:

- OSD-462 technical-replicate suffix parsing;
- scenario-dependent OSD-253 score scaling, replaced by one fixed
  cross-scenario score reference;
- unmodified small-study Hartung-Knapp scaling, replaced by the conservative
  modified form for the primary meta-analysis;
- silent signature-coverage and sample-count assumptions, replaced by
  fail-closed assertions.

These are conservative implementation corrections, not new biological
endpoints. They did not alter the declared cohort family, frozen 48-gene
membership, primary recurrence question, or all-gates-required decision rule.
The final results and interpretation are in
`docs/GREY60_GO_NO_GO_REPORT_2026-07-29.md`.

<a id="grey60-go-no-go-report-2026-07-29"></a>

> **Source:** `docs/GREY60_GO_NO_GO_REPORT_2026-07-29.md` · **Status:** historical; no-go

## Grey60 adversarial go/no report

**Decision date:** 2026-07-29  
**Decision:** **NO-GO — retire Grey60 as a standalone recurrent-module paper**  
**Locked specification:** `docs/GREY60_ADVERSARIAL_REANALYSIS_PLAN_2026-07-29.md`  
**Production results:** `data/results/run_20260729_grey60_adversarial/`

### Executive conclusion

Grey60 is a real and unusually coherent **within-OSD-771 expression score**.
It is not, however, supported as a stable compact coexpression module or as a
recurrent terminal-flight kidney program.

Two failures are decisive:

1. **Flight-blind network reconstruction failed in all 27 specifications.**
   The primary BSL+VIV network placed only 12 frozen Grey60 genes in a broad
   511-gene module (Jaccard 0.022), and that module's projected ISS-terminal
   effect was null (blocked-permutation p=0.831).
2. **Compatible external recurrence failed.** Only two of four terminal-study
   point estimates were positive. The modified Hartung-Knapp terminal
   meta-estimate was Hedges g=0.163 (95% CI -0.658 to 0.984, p=0.573).

The locked rule required Gates A-E all to pass. Gates B, D, and E failed.
Gate D failed narrowly and is cautionary rather than independently fatal;
Gates B and E retire the branch by themselves.

### Gate decisions

| Gate | Question | Result | Decision |
|---|---|---:|---|
| A | Does the frozen score retain selection-adjusted internal evidence? | maxT p=0.00235 for the strongest expected ISS stratum; pooled bootstrap CI 0.956 to 1.760 | PASS |
| B | Is Grey60 recovered as a compact flight-blind module? | 12/48 overlap in the primary 511-gene module; Jaccard 0.022; projected p=0.831; 0/27 grid recoveries | **FAIL** |
| C | Is the result robust to mice, genes, hubs, and marker removal? | 48/48 gene contrasts positive; every leave-one-mouse/gene effect positive; maximum contribution 3.05% | PASS |
| D | Does it clear technical, composition, and baseline falsification? | 89.0% of effect retained after adjustment, but baseline absolute g=0.563 exceeded the locked 0.50 ceiling | **FAIL** |
| E | Does it recur in compatible terminal kidney cohorts? | 2/4 positive; meta g=0.163, 95% CI -0.658 to 0.984 | **FAIL** |
| F | Is it more than a matched generic state within OSD-771? | 82.3% retained after independent endothelial/fibroblast-score adjustment; matched-set percentile 1.00 | PASS, wording only |

### What survived

#### A strong, distributed OSD-771 score

The primary 48-gene mean-z score increased in the ISS-terminal arm:

- pooled young/old flight-minus-control effect: 1.369 score units;
- young: 1.714;
- old: 1.023;
- pooled animal-bootstrap 95% interval: 0.956 to 1.760.

The selection-adjusted result is concentrated in the young stratum. Young
survived the 220-test maxT family (p=0.00235), whereas the concordant old
stratum did not independently survive that family (maxT p=0.334).

The result was not caused by one animal, hub, or gene:

- all 48 gene-wise ISS-terminal contrasts were positive;
- the exact sign-test p was 3.55e-15;
- no gene contributed more than 3.05% of the total absolute contrast;
- all leave-one-gene and leave-one-mouse effects remained positive;
- removing the top ten historical kME genes retained an effect of 1.275;
- removing all 17 Grey60 genes overlapping independent atlas-defined
  endothelial/fibroblast marker sets retained an effect of 1.417.

Technical and bulk-composition adjustment also did not erase the OSD-771
contrast. The raw-VST estimate fell from 1.470 to 1.309 after technical and
composition covariates, retaining 89.0% of its magnitude. The blocked
Freedman-Lane p was approximately 1e-4 and the maximum VIF was 3.86.

These results support:

> OSD-771 contains a large, distributed, ISS-terminal-associated
> vascular/stromal/ECM expression shift that is not explained by a few genes
> or by the measured bulk-composition covariates.

They do not establish a recurrent module, kidney specificity, cellular
localization, or causation by microgravity.

### Why the module claim failed

#### Grey60 does not reconstruct as a compact flight-blind network object

The 48 genes were frozen, then WGCNA was rerun using only BSL+VIV samples so
that FLT/GC outcomes could not determine the reference network. The primary
5,000-gene, minimum-size-30, merge-height-0.25 network produced:

- only 35 of the 48 frozen genes in its variance-selected universe;
- a best-matching 511-gene blue module;
- 12 overlapping Grey60 genes;
- Jaccard overlap 0.0219;
- overlap q=0.000788;
- projected ISS-terminal effect 0.0354;
- blocked-permutation p=0.831.

The small overlap q value does not rescue compactness. A large 511-gene module
can be statistically enriched for 12 genes while remaining almost entirely
different from the proposed 48-gene object.

None of 27 prespecified WGCNA settings recovered Grey60. All best-overlap
modules had a positive projected point estimate, but zero met the recovery
criteria and the primary projection was null.

The older preservation result also referred to a different object. The
reported Zsummary of approximately 20.57 belongs to a broad 439-gene GC-only
green module containing 40 Grey60 genes. Compact combined-network Grey60 had
Zsummary approximately 7.80. WGCNA color labels are run-specific and cannot be
used as module identity.

The defensible interpretation is therefore:

> Grey60 is an unusually flight-responsive subset of a broader
> vascular/stromal program, not an independently recovered compact
> coexpression module.

#### The baseline gate gave a caution, not a mechanistic explanation

Gate D failed because the BSL-versus-VIV negative-control Hedges g was 0.563,
narrowly above the locked absolute-g ceiling of 0.50. Its corresponding
factorial effects were imprecise and none survived maxT correction
(baseline maxT p=1.0).

This is not strong evidence that baseline context explains the OSD-771 flight
contrast. It is evidence that the score is somewhat responsive to housing,
handling, collection, or related context and therefore should not be described
as flight-specific. Gate B and Gate E remain the decisive failures.

### External recurrence

The frozen 48-gene score was projected without refitting membership. OSD-513
was designated in advance as a live-return moderator and excluded from the
terminal synthesis.

| Study | Context | Hedges g | 95% CI | Direction |
|---|---|---:|---:|---|
| OSD-102 | terminal | -0.342 | -1.483 to 0.800 | negative |
| OSD-163 | terminal | 0.625 | -0.539 to 1.789 | positive |
| OSD-253 | terminal, C57, original GC | 0.526 | -0.423 to 1.476 | positive |
| OSD-462 | terminal, three-preparation within-animal mean | -0.112 | -0.989 to 0.765 | negative |
| Terminal random-effects meta | terminal | 0.163 | -0.658 to 0.984 | unresolved |
| OSD-513 | live return | 2.456 | 1.200 to 3.712 | positive, excluded |

The terminal meta-analysis used REML with modified Hartung-Knapp uncertainty:
p=0.573, I-squared=0%, and maximum study weight 33.2%. I-squared=0% is not
evidence of biological equivalence here; four small, imprecise studies have
little power to detect heterogeneity. Unmodified Hartung-Knapp and
DerSimonian-Laird sensitivities also had intervals crossing zero.

OSD-253 was not a consistent duration replication. With a fixed score
reference, its original-control effects were -0.007 at approximately 25 days
and 1.283 at approximately 75 days. The pooled study estimate was driven by
the longer-duration cell.

OSD-462 is especially informative because the biological animals are matched
across RNA preparations:

| Preparation | Hedges g | 95% CI | permutation p |
|---|---:|---:|---:|
| UPX 3-prime tag | -0.091 | -0.968 to 0.786 | 0.838 |
| polyA mRNA | 0.975 | 0.042 to 1.908 | 0.0239 |
| total RNA | -1.162 | -2.117 to -0.207 | 0.0149 |

The same animals therefore yield near-null, positive, and negative Grey60
effects depending on RNA preparation. Averaging the three preparations in the
locked recurrence test prevents cherry-picking; it does not make the
underlying discordance biologically interpretable.

The strong OSD-513 result cannot rescue recurrence. OSD-513 is male and
post-return, whereas the primary recurrence question concerned compatible
terminal cohorts. It may reflect sex, recovery, timing, or other design
differences.

### Final scientific boundary

The repository supports this statement:

> In OSD-771, ISS-terminal flight is associated with a coherent,
> composition-robust vascular/stromal/ECM expression score, particularly in
> young mice.

It does not support:

- Grey60 is a preserved compact coexpression module;
- Grey60 recurs as a general terminal-flight kidney response;
- the response is kidney-specific rather than generic injury/remodeling;
- flight rewires the Grey60 network;
- the score localizes to one kidney cell type;
- microgravity, rather than the bundled mission and collection context, causes
  the score.

Grey60 may remain in a supplement, a design-heterogeneity analysis, or a
methods case study. It should not become the next standalone biology paper.

### Audit amendments

The first external execution exposed a technical-replicate suffix parsing bug
before a final decision was issued; it was corrected and the three OSD-462
preparations were verified to align to 20 unique animals.

An independent code audit also identified two conservative improvements:

1. OSD-253 primary and rerun-control sensitivities now use one fixed
   cross-scenario score reference rather than silently changing gene weights.
2. The primary meta-analysis uses modified Hartung-Knapp uncertainty, which
   cannot become narrower than the conventional random-effects interval when
   the small-study residual scale is below one.

Both corrections weakened the pooled result slightly and did not alter the
NO-GO decision. Complete 48-gene coverage and expected FLT/GC sample counts are
now asserted for every external matrix.

### Recommended next action

Proceed only with the locked **OSD-462 matched-library robustness** audit
described in `docs/NEXT_PAPER_DIRECTION_AFTER_GREY60_2026-07-29.md`.

That project asks an identifiable question using the same animals:

> How much does RNA library preparation alter the inferred kidney response to
> spaceflight?

It should run before a cross-mission control-choice paper because unresolved
OSD-462 preparation instability changes how OSD-462 can enter any larger RNA
synthesis.
