# Project status and decisions

Where the project stands, how it got here, and every direction-setting decision. Start here.

## Read this first: state of the project (2026-10-30)

- **Headline workflow: D, cross-mission clinical renal axes / podocyte layer** (see
  `docs/02_CLINICAL_AXES_PODOCYTE.md`). Of four frozen clinical axes, none is a recurrent injury signal. In the 49-set
  kidney-compartment family, only the 157-gene high-specificity podocyte set clears the family
  (pooled g = 0.689, mHK 95% CI 0.042-1.336, max-T FWER 0.019).
- **K0 (podocyte versus disjoint structural scaffold): not separable.** The podocyte flight
  coefficient goes from 0.198 to 0.112 score units (CI -0.031 to 0.255) after structural
  adjustment. Working description: *shared structural drift with a podocyte-leaning tail*,
  reported as a bounded observation.
- **G1 (preregistered sensitivities): ROBUST_DIRECTION and DEFINITION_ROBUST** (8/8 atlas
  leave-one-study-out rebuilds). Several variant intervals cross zero, so the family-wise
  margin is thin.
- **G2 (recovery persistence): INCONCLUSIVE for the podocyte set**, which was the expected
  outcome. The structural shift is smaller after live return (interaction p 0.009), aliased with
  shorter flight.
- **Draft manuscript:** `latex_paper/manuscript_v14.tex` (October 2026) compiles the Workflow-D
  methods, results, and figures. Figures 5-6 use values transcribed from the locked G1/G2
  report and should be regenerated from the run directory before submission.
- **Retired:**
  - Workflow A network rewiring (v5) and contrast vectors.
  - The v11/v12 NCC/SPAK phospho headline. It was retracted by the OSD-462 Stage-0 audit:
    condition is aliased with the reporter-tag block, and no isolated canonical phosphoforms
    exist.
  - The v13 DCT2/ASDN reanalysis (claim tier: neither).
  - Grey60 (no-go).
  - A clinical injury-axes paper (no-go).
- **Open items:**
  - Second-atlas validation (G1 item 9), deferred.
  - A RIN-adjusted LAR sensitivity (not preregistered).
  - A terminal arm matched to LAR's flight length, to separate recovery from exposure.
  - The v13-compartment stage still reads `data/results/run_*` paths in its frozen spec
    config, which were archived.
  - Gene map: the 2026-10-06 work treated the ~14k map behind the 2026-08-11 results as lost.
    A gitignored `data/processed/resources/id_map.tsv` on the owner's machine has 14,105 lines
    and was generated 2026-02-18. Its sha256 (`a81b0393…`) does not match the recorded Ensembl
    116 source (`98e622bc…`), so the clinical-axes stages cannot rebuild the reconstructed map
    from it. It may be the original map; whether it reproduces the published values has not
    been checked.

## How these files were assembled

On 2026-10-30, the 70 markdown files that were in `docs/` were consolidated into five files. Each
section reproduces one original document verbatim, with its headings demoted one level, under
a source line naming the original file. References inside a section to
`docs/<ORIGINAL>.md` mean the section with that source name; the map below gives its new
location. The originals as tracked in git are recoverable at commit `a550d39`
(`git show a550d39:docs/<ORIGINAL>.md`). The five files are:

| File | Contents |
|---|---|
| `docs/01_PROJECT_STATUS_AND_DECISIONS.md` | Where the project stands, how it got here, and every direction-setting decision. |
| `docs/02_CLINICAL_AXES_PODOCYTE.md` | Everything about the current headline analysis: the frozen design, primary results, adversarial audits, the K0 structural-specificity outcome as recorded in those reports, and the preregistered G1/G2 follow-ups. |
| `docs/03_ANALYSIS_ARCHIVE_V5_TO_V13.md` | Plans, results, and audits for the analysis branches that preceded Workflow D: network rewiring (v5), v10/v11 phenotype anchoring and OSD-462 multi-omics, the LayerScore/methods-paper idea, the OSD-462 Stage-0 provenance audit and the v13 DCT2/ASDN phospho reanalysis, and Grey60. |
| `docs/04_REPOSITORY_CLI_AND_CODE.md` | How to run things (`rrrm2` CLI), the file-reorganization plan and its execution status, and the archived code commentary. |
| `docs/05_PRIVATE_WORKING_NOTES.md` | Notes that were deliberately gitignored before consolidation. |

`docs/external_replication_protocol/` is a code input (read by `src/validation/`), not a note,
and stays as it is. Non-markdown attachments (`.pdf`, `.tex`) also remain in `docs/`.

### Map: original document to new location

| Original | Now in | Status |
|---|---|---|
| `_reorg_plan.md` | [`04_REPOSITORY_CLI_AND_CODE.md`](04_REPOSITORY_CLI_AND_CODE.md#reorg-plan) | plan; Batches 0-4 executed 2026-10-30 (see note above), Batch L2 not done |
| `ANALYSIS_TRIAGE_AND_NETWORK_REFRAME_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#analysis-triage-and-network-reframe-2026-07-29) | historical |
| `annotated_issues_v5.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#annotated-issues-v5) | historical |
| `biology_first_framing.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#biology-first-framing) | historical |
| `CLI.md` | [`04_REPOSITORY_CLI_AND_CODE.md`](04_REPOSITORY_CLI_AND_CODE.md#cli) | current reference |
| `CLINICAL_AXES_G1_G2_PREREGISTRATION_2026-10-06.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#clinical-axes-g1-g2-preregistration-2026-10-06) | preregistration, locked by commit e574feb (the YAMLs govern) |
| `CLINICAL_AXES_PODOCYTE_SENSITIVITIES_AND_RECOVERY_PERSISTENCE_2026-10-06.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#clinical-axes-podocyte-sensitivities-and-recovery-persistence-2026-10-06) | current results |
| `CLINICAL_RENAL_AXES_CROSS_MISSION_PLAN_2026-08-11.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#clinical-renal-axes-cross-mission-plan-2026-08-11) | frozen plan (retrospective lock) |
| `CLINICAL_RENAL_AXES_DECISION_REPORT_2026-08-11.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#clinical-renal-axes-decision-report-2026-08-11) | primary results |
| `CODE_COMMENTARY.md` | [`04_REPOSITORY_CLI_AND_CODE.md`](04_REPOSITORY_CLI_AND_CODE.md#code-commentary) | archive |
| `COMMENT_ARCHIVE.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#comment-archive) | archive |
| `DCT_ASDN_PHOSPHO_REANALYSIS_PLAN_2026-07-28.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#dct-asdn-phospho-reanalysis-plan-2026-07-28) | historical plan |
| `DCT_SUBTYPE_REFERENCE_REBUILD_2026-07-28.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#dct-subtype-reference-rebuild-2026-07-28) | historical; frozen reference |
| `DEFERRED_SECOND_ATLAS_VALIDATION_2026-10-06.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#deferred-second-atlas-validation-2026-10-06) | deferred plan (G1 item 9) |
| `email_to_casaletto_draft.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#email-to-casaletto-draft) | draft correspondence |
| `final_version_plan.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#final-version-plan) | superseded (declared v10 final; project later pivoted) |
| `GREY60_ADVERSARIAL_REANALYSIS_PLAN_2026-07-29.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#grey60-adversarial-reanalysis-plan-2026-07-29) | historical |
| `GREY60_GO_NO_GO_REPORT_2026-07-29.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#grey60-go-no-go-report-2026-07-29) | historical; no-go |
| `layerscore_literature_review_2026-07-19.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#layerscore-literature-review-2026-07-19) | historical |
| `manuscript_v11_critique_revision_plan.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#manuscript-v11-critique-revision-plan) | historical |
| `manuscript_v11_prose_audit.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#manuscript-v11-prose-audit) | historical |
| `manuscript_v12_prose_audit.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#manuscript-v12-prose-audit) | historical |
| `MANUSCRIPT_V1_V12_CROSS_VERSION_AUDIT_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#manuscript-v1-v12-cross-version-audit-2026-07-29) | reference audit |
| `mechanism_experiment_design.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#mechanism-experiment-design) | historical |
| `METHODS_PAPER_ANALYSIS_PLAN_2026-07-29.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#methods-paper-analysis-plan-2026-07-29) | historical |
| `NEXT_PAPER_DIRECTION_AFTER_GREY60_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#next-paper-direction-after-grey60-2026-07-29) | superseded by POST_V13 direction |
| `osd462_data_manifest.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#osd462-data-manifest) | reference (OSD-462 local data) |
| `osd462_multiomics_analysis_plan.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#osd462-multiomics-analysis-plan) | historical |
| `OSD462_STAGE0_MANUSCRIPT_REPORTING_2026-07-29.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#osd462-stage0-manuscript-reporting-2026-07-29) | historical |
| `OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#osd462-stage0-provenance-audit-2026-07-28) | current fact: condition aliased with reporter-tag block |
| `owner_decisions.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#owner-decisions) | living log |
| `phenotype_anchoring_plan.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#phenotype-anchoring-plan) | historical |
| `plan_changelog.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#plan-changelog) | living log |
| `PODOCYTE_CROSS_MISSION_PAPER_BLUEPRINT_2026-08-11.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#podocyte-cross-mission-paper-blueprint-2026-08-11) | headline superseded by K0 (see its addendum) |
| `PODOCYTE_K1_K4_ADVERSARIAL_AUDIT_2026-08-11.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#podocyte-k1-k4-adversarial-audit-2026-08-11) | current |
| `PODOCYTE_STRICT_MATCHING_AUDIT_2026-08-11.md` | [`02_CLINICAL_AXES_PODOCYTE.md`](02_CLINICAL_AXES_PODOCYTE.md#podocyte-strict-matching-audit-2026-08-11) | current |
| `POST_V13_DIRECTION_DECISION_2026-08-11.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#post-v13-direction-decision-2026-08-11) | current direction memo; podocyte headline later bounded by K0 |
| `PRIOR_ART_VERDICT_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#prior-art-verdict-2026-07-29) | historical |
| `project_closeout_packet.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#project-closeout-packet) | historical |
| `PROJECT_TECHNICAL_AUDIT_2026-08-25.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#project-technical-audit-2026-08-25) | reference audit (2026-08-25) |
| `provenance_audit_2026-06-06.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#provenance-audit-2026-06-06) | historical audit |
| `PUBLICATION_STRATEGY_AFTER_GREY60_NOGO_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#publication-strategy-after-grey60-nogo-2026-07-29) | superseded by POST_V13 direction |
| `regulator_activity_prioritization_plan.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#regulator-activity-prioritization-plan) | historical preregistration (v10) |
| `STAGE0_GO_NO_GO_2026-07-29.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#stage0-go-no-go-2026-07-29) | historical |
| `STATE_OF_PLAY_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#state-of-play-2026-07-29) | historical snapshot |
| `statistical_assessment_v5.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#statistical-assessment-v5) | historical |
| `v10_route_assessment_and_plan.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v10-route-assessment-and-plan) | historical |
| `v11_dct2_score_hardening_2026-07-10.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-dct2-score-hardening-2026-07-10) | historical |
| `v11_execution_research_plan.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-execution-research-plan) | historical; hashed as a manifest input by the v11-core code |
| `v11_execution_results.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-execution-results) | historical |
| `v11_gate0_negative_control_search_2026-06-07.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-gate0-negative-control-search-2026-06-07) | historical |
| `v11_layer_specificity_analysis_log_2026-06-07.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-layer-specificity-analysis-log-2026-06-07) | historical |
| `v11_layer_specificity_execution_summary_2026-06-07.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-layer-specificity-execution-summary-2026-06-07) | historical |
| `v11_novelty_extensions_implementation_plan_2026-06-06.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-novelty-extensions-implementation-plan-2026-06-06) | historical |
| `v11_perturbation_triangulation_analysis.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-perturbation-triangulation-analysis) | historical |
| `v11_prose_critique_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-prose-critique-2026-06-04) | historical |
| `v11_prose_critique_round2_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-prose-critique-round2-2026-06-04) | historical |
| `v11_reaudit_2026-06-03.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-reaudit-2026-06-03) | historical |
| `v11_reviewer_ready_revision_packet.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v11-reviewer-ready-revision-packet) | historical |
| `v11_revision_round3_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-revision-round3-2026-06-04) | historical |
| `v11_revision_round4_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-revision-round4-2026-06-04) | historical |
| `v11_revision_round5_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-revision-round5-2026-06-04) | historical |
| `v11_revision_round6_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-revision-round6-2026-06-04) | historical |
| `v11_revision_round7_2026-06-04.md` | [`05_PRIVATE_WORKING_NOTES.md`](05_PRIVATE_WORKING_NOTES.md#v11-revision-round7-2026-06-04) | historical |
| `V13_COMPARTMENT_ADVERSARIAL_AUDIT_PLAN_2026-08-02.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v13-compartment-adversarial-audit-plan-2026-08-02) | historical |
| `v13_continuous_phospho_inference.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v13-continuous-phospho-inference) | historical |
| `V13_FINAL_REANALYSIS_AND_MANUSCRIPT_DECISION_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#v13-final-reanalysis-and-manuscript-decision-2026-07-29) | historical; v13 claim tier = neither |
| `V13_INDEPENDENT_REVIEW_AND_PATH_FORWARD_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#v13-independent-review-and-path-forward-2026-07-29) | historical |
| `V13_MANUSCRIPT_DECISION_MEMO_STAGE0_2026-07-29.md` | [`01_PROJECT_STATUS_AND_DECISIONS.md`](01_PROJECT_STATUS_AND_DECISIONS.md#v13-manuscript-decision-memo-stage0-2026-07-29) | historical |
| `v13_reporting.md` | [`03_ANALYSIS_ARCHIVE_V5_TO_V13.md`](03_ANALYSIS_ARCHIVE_V5_TO_V13.md#v13-reporting) | historical |

## Contents

- **Direction and current decisions**
  - [Direction after v13 and the clinical-axes no-go](#post-v13-direction-decision-2026-08-11) — `POST_V13_DIRECTION_DECISION_2026-08-11.md` (current direction memo; podocyte headline later bounded by K0)
  - [Owner decisions](#owner-decisions) — `owner_decisions.md` (living log)
  - [Analysis plan changelog](#plan-changelog) — `plan_changelog.md` (living log)
- **Project-wide audits**
  - [RRRM2_Kidney_Transcriptome — Deep Technical Project Audit](#project-technical-audit-2026-08-25) — `PROJECT_TECHNICAL_AUDIT_2026-08-25.md` (reference audit (2026-08-25))
  - [Manuscript v1-v12 cross-version audit](#manuscript-v1-v12-cross-version-audit-2026-07-29) — `MANUSCRIPT_V1_V12_CROSS_VERSION_AUDIT_2026-07-29.md` (reference audit)
- **July 2026 decision record (v13, Grey60, publication strategy)**
  - [State of play — 2026-07-29](#state-of-play-2026-07-29) — `STATE_OF_PLAY_2026-07-29.md` (historical snapshot)
  - [Independent review of the v13 reanalysis, and what to do with this project](#v13-independent-review-and-path-forward-2026-07-29) — `V13_INDEPENDENT_REVIEW_AND_PATH_FORWARD_2026-07-29.md` (historical)
  - [V13 reanalysis outcome and manuscript decision](#v13-final-reanalysis-and-manuscript-decision-2026-07-29) — `V13_FINAL_REANALYSIS_AND_MANUSCRIPT_DECISION_2026-07-29.md` (historical; v13 claim tier = neither)
  - [V13 manuscript decision memo after the OSD-462 Stage 0 audit](#v13-manuscript-decision-memo-stage0-2026-07-29) — `V13_MANUSCRIPT_DECISION_MEMO_STAGE0_2026-07-29.md` (historical)
  - [Publication strategy after the Grey60 NO-GO](#publication-strategy-after-grey60-nogo-2026-07-29) — `PUBLICATION_STRATEGY_AFTER_GREY60_NOGO_2026-07-29.md` (superseded by POST_V13 direction)
  - [Next paper direction after Grey60](#next-paper-direction-after-grey60-2026-07-29) — `NEXT_PAPER_DIRECTION_AFTER_GREY60_2026-07-29.md` (superseded by POST_V13 direction)
  - [Prior-art verdict: LayerScore, the network bound, and the proposed simulation](#prior-art-verdict-2026-07-29) — `PRIOR_ART_VERDICT_2026-07-29.md` (historical)
  - [Analysis triage, and what network methodology can legitimately ask](#analysis-triage-and-network-reframe-2026-07-29) — `ANALYSIS_TRIAGE_AND_NETWORK_REFRAME_2026-07-29.md` (historical)
- **Correspondence**
  - [email to casaletto draft](#email-to-casaletto-draft) — `email_to_casaletto_draft.md` (draft correspondence)

---

# Part: Direction and current decisions

<a id="post-v13-direction-decision-2026-08-11"></a>

> **Source:** `docs/POST_V13_DIRECTION_DECISION_2026-08-11.md` · **Status:** current direction memo; podocyte headline later bounded by K0

## Direction after v13 and the clinical-axes no-go

**Date:** 2026-08-11
**Status:** historical pre-audit recommendation; K1–K4 are now completed
**Trigger:** `CLINICAL_RENAL_AXES_DECISION_REPORT_2026-08-11.md` returned no-go on
all four frozen axes, leaving one unexplained podocyte-associated lead.
**Constraint:** preprint by November 2026 – January 2027; ~3 months of work;
NASA PI available for tissue access, suggestions, and publishing help.

> **Post-audit note.** The K1–K4 predictions in this document are superseded by
> `PODOCYTE_K1_K4_ADVERSARIAL_AUDIT_2026-08-11.md`. In brief: Siew's
> PODXL/NID1 consensus is not urine-only and includes mouse kidney RNA; no
> forward-citing recurrent podocyte-transcript claim was found; forcing
> `Podxl`/`Nid1` did not weaken the program; and strict same-tier matching
> retained support across the five observed missions. Read the completed audit
> before using the directional-conflict language below.

---

### 1. Decision

Write **one paper**, and make it a positive directional claim rather than a
negative audit:

> Podocyte-associated transcripts are consistently *higher*, not lower, in
> mouse kidney after terminal spaceflight: a mission-level reanalysis of five
> independent cohorts.

The four-axis null becomes the specificity control inside that paper, not the
headline. The validation experiment becomes the closing section and the basis
for a collaboration request, not a precondition for submission.

This is achievable by January on work that is already done.

---

### 2. The reframe: the no-go was a category error

The 2026-08-11 report concluded no-go **as an injury-biomarker paper**. That
conclusion is correct and should stand. It was then read as "no paper," which
does not follow.

Every product decision in this repository since May has been scored against one
rubric: *is this a biology discovery paper?* The answer has been no thirteen
times. But the rubric was never the only one available. The repository has for
a year been producing a different object — a mission-level estimate with an
interval attached — and that object is publishable on its own terms.

The retrospective already states the operative principle and then does not
apply it:

> A null is publishable when it is narrow. "We failed to detect" is not a
> finding; "we can exclude effects above this size" is.

The structural error is older and simpler. Across v1–v13 the **fixed parameter
was the dataset** and the **floating parameter was the question**: PPAR →
rewiring → age interaction → LAR reversal → multi-omic anchor → DCT1 →
DCT2/CNT → ASDN → Grey60 → four clinical axes. Ten hypotheses, one corpus. That
is the parameter strategy inverted. Fixing the question and letting the
evidence base float is the correction, and it is what §3 does.

---

### 3. What changed today: the podocyte lead is not orphaned

The lead looked uninterpretable because nothing external anchored it. That was
wrong. Siew et al. 2024 (*Nat Commun*, doi:10.1038/s41467-024-49212-1) — the
field's flagship, ~100 authors including much of NASA GeneLab — contains three
glomerular observations that the repository has not connected:

1. **A glomerular lesion in their GCR arm.** NSRL22A GCRsim mice showed
   significantly greater urinary protein excretion, described as "consistent
   with a glomerular lesion," plus microthrombi in glomerular capillary tufts
   and overt thrombotic microangiopathy in 27% (3/11) of females versus 0% of
   shams.
2. **Glomerular disease ontologies.** Nephrotic syndrome, membranous
   glomerulonephritis, and amyloidosis are among the enriched ontologies shared
   across their spaceflight and simulated-GCR experiments.
3. **A directional conflict on a named gene.** They report Podocalyxin (PODXL,
   the podocyte glycocalyx constituent) and Nidogen-1 (NID1) as "two of the
   most frequently downregulated gene products across kidney datasets."

The repository's mission-level result points the other way. The high-specificity
podocyte program is positive in four of five missions (g = 0.689, mHK CI
0.042–1.336, maxT FWER = 0.0189, I² = 0%), and the barrier-core direction is
retained when Podxl and Cd2ap are explicitly added (g = −0.704 in adverse
orientation, i.e. higher expression).

So the glomerulus is already present in the flagship's data — but assigned to
the *radiation* arm, while the *spaceflight* headline stayed tubular
(DCT expansion, NCC dephosphorylation). The repository's contribution is to
show a recurrent podocyte-associated signal in the spaceflight arm across
missions, and to disagree with the reported direction.

**This is a much better paper than "no axis passed."** It is positive,
specific, gene-named, falsifiable, and it engages the flagship on its own
material rather than merely failing to reproduce it.

#### Why the direction disagreement is defensible

The PODXL claim rests on frequency of downregulation *across datasets* — a
vote-count over correlated corpora. The 2026-08-11 report already identifies
that inference mode as the reason the older matrix/ECM `p = 7e-4` was retired:

> That analysis treated correlated genes as inferential units; the animal- and
> mission-level analysis does not reproduce a general recurrent fibrosis
> program.

The same objection applies to a cross-dataset frequency count. The repository's
estimator — animal-level signed scores, mission-level Hedges g, REML with
modified Hartung–Knapp, 100,000 blocked permutations under maxT — is the
stronger design for a directional question. That argument is available and
should be made explicitly, not implied.

---

### 3b. AMENDMENT (same day): the frozen structural control nearly matches the lead

Added after inspecting `compartment_context_meta_results.tsv` directly. This
qualifies §3 substantially and takes priority over it.

Ranked by estimate across the 51-set family:

| Rank | Set | g | mHK CI | maxT FWER |
|---|---|---:|---:|---:|
| 1 | podocyte high_specificity | 0.689 | 0.042 – 1.336 | **0.0189** |
| 2 | podocyte all_enriched | 0.567 | −0.078 – 1.213 | 0.105 |
| 3 | podocyte broad_enriched | 0.554 | −0.090 – 1.198 | 0.120 |
| **4** | **broad_structural_scaffold_control__all** | **0.549** | −0.095 – 1.193 | 0.128 |
| 5 | podocyte scaffold_excluded | 0.537 | −0.108 – 1.181 | 0.149 |
| 6 | principal_cell broad_enriched | 0.530 | −0.102 – 1.162 | 0.143 |

`broad_structural_scaffold_control__all` is the frozen union of KEGG adhesion,
ECM, focal-adhesion, actin, tight-junction, and vascular smooth-muscle genes.
It exists for exactly one purpose, stated in
`ANALYSIS_TRIAGE_AND_NETWORK_REFRAME_2026-07-29.md`:

> If a protein-class set beats every compartment set, the compartment axis is a
> protein-class axis and every compartment framing dies in one line.

It does not beat every compartment set — podocyte high_specificity exceeds it,
and only that row clears the family. So the criterion as literally written is
not triggered. But the control ranks **4th of 51**, above every other podocyte
tier, and critically **above `podocyte__scaffold_excluded`** — the tier built by
removing those very structural genes. Principal cell sits alongside it. All
these rows have tau² = 0 and I² = 0.

The honest description of the data is therefore not "a podocyte program is
elevated." It is: **a cluster of broadly-expressed structural and compartment
sets drifts positive at g ≈ 0.45–0.57, and the high-specificity podocyte tier
sits at the top of that cluster at 0.689.** Whether 0.689 is a podocyte signal
or the upper tail of a general structural drift is not resolved by these
numbers, and the multiplicity result alone does not settle it — passing a
family-wise threshold that a negative control narrowly misses is a weak
discrimination when the point estimates differ by 0.14 against CI widths of
~1.3.

Note also that this pattern — several unrelated sets moving together, zero
heterogeneity, effects clustered in a narrow band — is the signature of a shared
global, compositional, or normalization-level shift. That is the same class of
explanation the report already entertains for the podocyte proxy.

#### K0 — the test that decides whether §3 exists at all

Run **before** K1–K4, and before writing anything:

> Regress the high-specificity podocyte score on flight while adjusting for the
> `broad_structural_scaffold_control__all` score, blocked by mission, HC3, with
> the same permutation scheme.

The machinery exists: `scripts/clinical_axes/run_barrier_specificity_adjustment.py`
already does exactly this shape of adjustment (it produced the 0.507 → 0.070
collapse when barrier-core was adjusted for the disjoint podocyte proxy).

| K0 outcome | Consequence |
|---|---|
| Podocyte coefficient survives adjustment with an interval excluding zero | §3 stands. Proceed to K1–K4. The paper is real and the structural control becomes a strength — a declared negative control that was run and reported. |
| Coefficient collapses toward zero, as barrier-core did | The podocyte framing dies, but the paper does not. The headline becomes the cross-mission reproducibility result (§5 alt), with the structural drift reported as the one positive and explicitly labelled non-attributable. |
| Ambiguous — attenuates but retains direction | Report as a bounded observation, not a headline. Do not promote it. |

Also run the reciprocal: regress the structural control score on flight
adjusting for the podocyte score. If both attenuate symmetrically, neither set
is the carrier and the shared-drift explanation is the parsimonious one.

**Do not skip K0 because the FWER passed.** The FWER answers "is this row
unusual within the family." It does not answer "is this row a podocyte
signal rather than a structural one," and that is the question the paper's
title makes.

---

### 4. Kill criteria — resolve these before writing a word

The last two novelty pitches in this repository died on contact with search.
Do not skip this. **K0 in §3b comes first and can retire all of these.**

| # | Check | Kills the paper if |
|---|---|---|
| K1 | Is Siew's PODXL/NID1 statement about **mouse kidney tissue RNA**, or about human/Roscosmos **urine proteomics** and cross-layer gene products (their Fig. 5 / Supplementary Data 3)? Read the figure and supplement directly. | It is urine-proteomic or cross-species only. Then there is no contradiction, only a different measurement — reframe as extension, not disagreement. **Most likely outcome; plan for it.** |
| K2 | Forward-citation search from Siew 2024 and da Silveira 2025 for any published spaceflight glomerular or podocyte transcript claim. | Someone has already reported recurrent podocyte-program elevation. |
| K3 | Re-run the podocyte program with Podxl and Nid1 **forced in**, and report the per-gene mission-level effects for both. | Podxl and Nid1 are individually negative while the program is positive — that is a real internal inconsistency and must be reported prominently, not buried. |
| K4 | Confirm the high-specificity tier result is not an artifact of the atlas abundance/specificity extreme flagged in the matched-panel caveat. | Matched-panel support collapses under a stricter pool. |

K1 is the load-bearing one. If K1 says "no contradiction," the paper still works
— the title becomes *A recurrent podocyte-associated kidney program across five
spaceflight missions*, and Siew's GCR glomerular lesion becomes converging
support rather than a foil. Either way there is a paper. Decide the framing from
K1's answer rather than choosing it now.

---

### 5. What the paper contains

1. **Design and eligibility.** Stage-0 gates, 5′/3′ coverage, OSD-253's
   confounded arm, OSD-462's reporter-tag alias and preparation instability.
   This is why the estimate is trustworthy and it is already written.
2. **The four-axis frozen family, reported honestly.** Fibrosis null and
   heterogeneous (g = 0.311, I² = 62.5%). Distal transport null
   (g = −0.153, I² = 68.8%). Tubular injury crosses zero. This is the
   specificity control: it shows the pipeline is capable of returning nulls.
3. **The podocyte result** with all ten adversarial checks — signed median,
   common-observable genes, expanded panel, leave-one-mission, leave-one-gene,
   three RNA preparations, OSD-253 rerun control, OSD-163 mapping-rate
   residualization, observability-matched panels (p = 0.0062), and the frozen
   49-set compartment family.
4. **The boundary, stated in the abstract.** Adjustment for a disjoint podocyte
   proxy absorbs the barrier-core effect (0.507 → 0.070). Bulk RNA cannot
   separate altered cell representation from coordinated per-cell transcription.
   Prediction interval crosses zero. No barrier function was measured.
5. **The resolving experiment**, specified precisely enough that someone with
   tissue can run it (§7).

Figures already exist in `figures/clinical_renal_axes_cross_mission/`. The
decision report is most of a draft.

---

### 6. Sequencing to a January preprint

| Weeks | Work |
|---|---|
| 1–2 | K1–K4. Read Siew Fig. 5 + Supplementary Data 3 directly. Forward-citation search. Re-run with Podxl/Nid1 forced in. |
| 2–3 | Send the PI a one-page summary: the mission-level podocyte result, the direction question, the proposed morphometry. Ask two things — is this already known internally, and who holds sections. This runs in parallel and gates nothing. |
| 3–7 | Draft. Reuse the decision report as the results skeleton. |
| 7–9 | Commit the run directories, drop the `latex_paper/*` gitignore exclusion, tag the frozen config. Every "frozen before testing" claim is currently unverifiable from repository history — a reviewer will check, and it is an afternoon of work. |
| 9–12 | Internal review by the PI, revise, post to bioRxiv. |

Target: bioRxiv by December, journal submission January. npj Microgravity is
the obvious venue given the prior publication, though the direction
disagreement may argue for a nephrology venue instead — ask the PI.

---

### 7. Validation: ask the consortium, do not file an NBISC request

The 2026-08-11 report's four validation options assumed acquiring tissue and
finding someone to assay it. That is the slow path and it is unnecessary as a
first move.

The capability already exists inside the Siew consortium:

- **Automated glomerular morphometry** — Sarder's group (U. Florida, Medicine-
  Nephrology / Intelligent Critical Care) performed the AI-based tubule and
  nuclear-density quantification in the flagship paper. Glomerular and podocyte
  morphometry is the same pipeline pointed at a different structure.
- **Renal pathology** — Roufosse (Imperial) read the histology.
- **3D imaging** — Walker-Samuel (UCL Centre for Advanced Biomedical Imaging).
- **The tissue and sections already exist** and have been through H&E, Masson,
  MSB, PAS, Picrosirius red, and Von Kossa.

The ask is therefore small and specific: **WT1-positive nuclei per glomerulus
and per tuft area, plus nephrin/podocin/synaptopodin staining, on sections that
are already cut.** That is a request an established group can absorb, and it is
exactly what distinguishes more podocytes from more expression per podocyte.

Route it through the PI. An NBISC request remains the fallback if the
collaboration does not materialize, but filing one now would consume the
timeline for a result that arrives after the preprint anyway.

---

### 5 alt. If K0 collapses: the same paper, different headline

The two branches share most of their structure, which is the point. §5 items 1,
2 and 4 are identical either way. Only the headline and one results section
change:

> Most reported renal responses to spaceflight do not recur across independent
> mouse missions: a mission-level reanalysis of five terminal cohorts.

Contents: the eligibility gates, the four-axis frozen family returning null
(fibrosis g = 0.311 with I² = 62.5%; distal transport g = −0.153 with
I² = 68.8%; tubular injury crossing zero), and one positive — a coordinated
structural transcript drift at g ≈ 0.45–0.57 spanning podocyte, principal-cell
and the frozen scaffold control alike, which no compartment annotation
resolves and which is reported as such.

This directly tests the field's two standing claims — the distal-transport/NCC
axis (Siew 2024) and the ECM/TGF-β axis (da Silveira 2025) — with a stronger
design than either, and reports what survives. The estimator sensitivity is
itself a result: the earlier Stage-0 synthesis gave fibrosis g = 0.798 robust
to leave-one-cohort-out, and the animal-level mission-level estimator gives
0.311 and null. Explaining that gap is a contribution, not an embarrassment.

**Consequence for scheduling: start drafting before K0 returns.** The
introduction, methods, eligibility, and null-axis results are common to both
branches. K0 decides the title and one section, not the manuscript.

---

### 8. The retrospective

`network_journey_retrospective.tex` is genuinely unusual — a dated, versioned
trail of claims made, tested, and retracted by the same author. Post it as a
standalone preprint or long-form piece *after* the primary paper, not before.
Publishing the postmortem first invites reviewers to read the primary paper as
the fourteenth attempt rather than as the first properly specified one.

---

### 9. Stays retired

No v14. No further OSD-462 compartment mining (the 2026-08-02 stop rule holds).
No Grey60 rescue. No S1 simulation. No LayerScore as a new method. No
matched-library robustness paper — library-preparation discordance is well
documented (PMC3747248, PMC4620295).

**No OSD-462 data note.** Owner decision, 2026-08-11. It is removed from the
portfolio entirely and is not a fallback.

One consequence to handle rather than ignore: OSD-462 is one of the five
missions in the primary synthesis, so a reviewer will ask why a cohort with
condition perfectly aliased to reporter-tag block and a −0.09 / +0.98 / −1.16
preparation sign flip is eligible at all. The Stage-0 material therefore does
not disappear — it moves into the eligibility and sensitivity subsections of the
main paper, where it is load-bearing:

- OSD-462 enters the RNA synthesis on total-RNA with mRNA and UPX as paired
  within-animal sensitivities, and the podocyte/structural result is reported
  under all three (g = −0.673 and −0.686 for the barrier orientation).
- The reporter-tag alias and the phospho-layer block shift are cited only to
  justify excluding OSD-462 phosphoproteomics from the evidence base, which the
  2026-08-11 report already does.
- The residue-indexing and co-modified-peptide corrections are not needed for
  an RNA paper and can simply go unpublished.

An OSDR curation ticket remains available at any time and costs nothing. It is
not a publication and does not conflict with this decision.

---

### 10. Honest risks

- **K1 probably removes the contradiction.** Siew's PODXL statement appears in
  a urine-proteomics paragraph. Plan for the extension framing.
- **The podocyte effect is not large and the prediction interval crosses zero.**
  The claim is coherence across the observed missions, not a guarantee for the
  next one. Say so.
- **The proxy-adjustment result is genuinely limiting.** The barrier-core genes
  do not move beyond the broader podocyte program. Anyone who reads carefully
  will find this; put it in the abstract.
- **The compartment scan followed the targeted result.** This is post-hoc and
  the lock is retrospective. It is a strong hypothesis, not a confirmatory
  endpoint, and the paper must say that in those words.
- **Political care is warranted.** Disagreeing on direction with a ~100-author
  consortium paper is fine and normal science; framing it as a correction to
  their work is not the way to get it read. Frame it as the mission-level
  reproducibility layer their design could not provide, plus a question about
  one gene's direction.

---

### 11. Prior-art search performed, and what it found

Approximately ten targeted searches (PubMed, Consensus, bioRxiv, web) on
2026-08-11. Not a systematic review. Findings:

**No in vivo spaceflight podocyte or glomerular transcript claim was found.**
PubMed `microgravity AND podocyte` returns exactly two records, both in vitro:

- Melica et al. 2024, *Stem Cell Res Ther*, doi:10.1186/s13287-024-03633-3 —
  modeled microgravity (rotary cell culture) **impairs** renal progenitor
  differentiation into podocytes, disrupts F-actin cytoskeleton and focal
  adhesions, reduces nephrin and nestin. This is real prior art on
  microgravity → podocyte and it must be cited. It is in vitro, uses a
  simulation device, and points toward impairment rather than elevation. It
  also independently implicates the **cytoskeleton**, which is uncomfortable
  given §3b.
- Nishimura & Wang 2021, *BBRC*, doi:10.1016/j.bbrc.2021.08.012 — simulated
  microgravity spheroid culture of developing kidney cells. Tangential.

**Astronaut literature points the other way on barrier function.** Urinary
albumin excretion is *reduced* during spaceflight relative to pre- and
post-flight, only partly explained, with hemodynamic and fluid-shift
contributions proposed. This is consistent with the report's refusal to claim
barrier failure, and it is an argument the paper must engage rather than avoid.

**No cross-mission animal-level meta-analysis of spaceflight kidney was found.**
The nearest works are Siew 2024 (pan-omic pooling across 11 mouse missions,
doi:10.1038/s41467-024-49212-1) and da Silveira 2025 (OSD-102/OSD-163 strain
comparison, npj Microgravity, doi:10.1038/s41526-025-00465-0). Neither performs
the mission-level effect-size synthesis with FWER control that this repository
has built.

**Still owed before submission:** forward-citation searches from Siew 2024,
da Silveira 2025, and Melica 2024.

---

### 12. What is actually being asked of the owner

Authorize **K0** (§3b), and authorize drafting the common sections in parallel.

K0 decides the title, not whether there is a paper. Both branches — the podocyte
headline (§5) and the reproducibility headline (§5 alt) — share their
introduction, eligibility gates, methods, four-axis null results, and boundary
statements. Waiting for K0 before writing spends three weeks of a
fourteen-week timeline on a question that only affects one results section.

There is no separate fallback product, by owner decision. The fallback is a
different headline on the same manuscript. If K0 collapses *and* the
reproducibility framing also proves unwritable, that is the point to stop and
re-plan rather than to reach for another asset.

<a id="owner-decisions"></a>

> **Source:** `docs/owner_decisions.md` · **Status:** living log

## Owner decisions

### 2026-08-02 compartment-wide adversarial audit authorization

The owner authorized one final, frozen kidney-compartment audit spanning
podocyte, mesenchymal/stromal, endothelial, TAL, proximal tubule, DCT context,
principal cell, intercalated cell, and immune annotations. The audit must use
one declared multiple-testing family, test marker breadth and observability,
retain negative compartments, and stop compartment mining if no candidate
survives. Clinical kidney-assay concepts may be used to define claim boundaries
and molecular coverage only; they may not be converted into unmeasured disease
endpoints.

### 2026-08-02 compartment-wide adversarial audit resolution

The 51-set, two-sided exact audit is complete. No compartment passed every
frozen adversarial gate. Podocyte-associated parent proteins remain the
strongest follow-up pattern (all-enriched conditional exact p=0.000819), but
the row does not pass the single max-|T| family (FWER=0.324). It otherwise
retains direction across three parent-gene scores, leave-one-gene-out,
uncentered signal, parent-protein subtraction, high-specificity markers, and
the seven-covariate observability null (BH q=0.0455).

Tier-specific mesenchymal/stromal, podocyte, and TAL rows pass the 51-set
family under selected score definitions, but none survives the full declared
cross-checks. Mesenchymal/stromal does not retain convincing scale robustness:
its uncentered statistic attenuates to 0.057 and its parent-protein-adjusted
statistic reverses to -0.171. TAL fails observability matching and contributor
concentration. Podocyte remains blocked by the all-enriched family result and,
regardless of statistics, by condition-to-reporter-block aliasing and lack of
cell origin.

The frozen stop rule is therefore activated: no further OSD-462 compartment
mining will be used to manufacture a biology paper. Podocyte is retained only
as a wet-lab validation target. The defensible repository directions are a
matched-library/design-sensitivity analysis, a provenance/reuse methods note,
or acquisition of urine, histology, physiology, and segment-resolved
validation data.

### 2026-07-29 Grey60 go/no authorization

The owner authorized an adversarial reanalysis of the historical Grey60
ECM/cell-migration module as the next paper candidate. If Grey60 fails the
locked gates, it is to be retired rather than reframed through additional
post-hoc analyses. The owner also authorized a repository-wide ranking of
genuine alternative directions using locally available OSD-771, OSD-462,
OSD-102, OSD-163, OSD-253, OSD-513, and other compatible data.

### 2026-07-28 phosphoproteomic manuscript rebuild

The owner authorized the following:

- Retire manuscript v12 as the analytical starting point rather than polishing
  its current headline.
- Repair OSD-462 assay, channel, sample, and phosphosite provenance first.
- Replace the low-DCT1 percentile endpoint with independently constructed DCT1,
  DCT2/CNT-transition, ASDN, and kidney-compartment gene sets.
- Replace nominal-significance contingency testing with continuous parent-gene
  scoring and within-plex animal-label permutation.
- Test the new question explicitly after canonical NCC/DCT1 machinery is
  removed.
- Rewrite the manuscript only after the locked analysis reports which claim
  tier passed.

Still unresolved and not needed to begin the analysis:

- Target journal.
- Availability of new wet-lab or spatial validation.
- Whether a negative DCT2/CNT result should lead to a separate matrix/ECM paper
  or a data/resource paper.

### 2026-07-29 exact-run resolution

The authorized reanalysis is complete. The owner-independent frozen decision
rule produced:

- DCT2/CNT transition: non-evaluable at 5 observable genes (minimum 8);
- ASDN: failed because an unrelated prespecified compartment statistic was
  stronger, despite a positive conditional exact set statistic;
- overall statistical tier: `neither`;
- publication promotion: blocked by reporter-tag aliasing and absence of an
  isolated qualified canonical NCC/SPAK phosphoform.

Accordingly, v13 is being written as a compact provenance/statistical-boundary
report, not as a DCT2/CNT, ASDN, or canonical NCC/SPAK biology paper. The
Grey60 ECM/cell-migration result remains the preferred candidate for a separate
RNA manuscript if the owner elects to pursue a second paper.

### 2026-07-29 Grey60 resolution

The authorized adversarial analysis is complete. Grey60 failed the locked
flight-blind compact-module gate and the compatible terminal-cohort recurrence
gate. It also narrowly failed the baseline falsification effect-size ceiling.
The final decision is to retire Grey60 as a standalone recurrent-module or
spaceflight-kidney biology paper.

The repository still supports a coherent OSD-771 ISS-terminal-associated
vascular/stromal/ECM score, but that result may be used only with explicit
single-study and design-context boundaries.

The recommended next project is an OSD-462 matched-library robustness audit
using its same-animal UPX, polyA mRNA, and total-RNA measurements. This is a
recommendation, not yet an owner authorization to start that new analysis.

<a id="plan-changelog"></a>

> **Source:** `docs/plan_changelog.md` · **Status:** living log

## Analysis plan changelog

### 2026-10-06 — G1/G2 run and results

Run `data/results/clinical-axes/20261006T004825Z_g1g2` (lock `e574feb`, code
`f04f84d`) reproduced every published target under the reconstructed gene map.
G1: ROBUST_DIRECTION (items 1-7) and DEFINITION_ROBUST (item 8, 8/8 rebuilds),
no verdict flips under the runner-up map. K0 Freedman-Lane P1 maxT 0.042
(baseline) / 0.056 (runner-up); verdict unchanged by rule. G2: podocyte
persistence INCONCLUSIVE (as powered); structural interaction p 0.009 (maxT
0.024), margin label INCONCLUSIVE after Holm. Results:
`docs/CLINICAL_AXES_PODOCYTE_SENSITIVITIES_AND_RECOVERY_PERSISTENCE_2026-10-06.md`.
The published "structural control ranks 4th" is map-dependent (2nd here; ranks
2-5 within 0.02) and is restated accordingly.

### 2026-10-06 — preregistration of 157-gene sensitivities and recovery persistence

After a month away and a fresh environment, all inputs were re-acquired (OSDR S3
mirror; Mouse Kidney Atlas from Zenodo 10.5281/zenodo.17395591, MD5 match) and
the frozen marker tiers rebuilt exactly. The lost id_map was replaced by a
pre-declared reconstruction (`config/gene_map_reconstruction.yaml`) that
reproduces the published podocyte, structural and K0 numbers; raw Ensembl 116 is
the runner-up, and every new verdict is computed under both.

Two follow-ups are locked before computation
(`docs/CLINICAL_AXES_G1_G2_PREREGISTRATION_2026-10-06.md`):
`config/clinical_axes_podocyte_sensitivities.yaml` (G1 items 1-8 on the 157-gene
set; item 9, a second atlas, deferred) and
`config/clinical_axes_recovery_persistence.yaml` (G2, persistence through the
OSD-771 live-animal-return arm with a margin sweep). K0's family-wise
permutation was found to use independent shuffles per model; Freedman-Lane
joint permutation is the K0 primary scheme going forward, and by rule cannot
upgrade the K0 verdict.

### 2026-08-02 — compartment-wide adversarial closure audit

After Grey60 and the DCT2/CNT-ASDN headline failed their locked gates, the
owner authorized a final compartment-wide audit. The controlling specification
is `docs/V13_COMPARTMENT_ADVERSARIAL_AUDIT_PLAN_2026-08-02.md`; thresholds,
families, controls, and seeds are in
`config/v13_compartment_adversarial_audit.yaml`.

This lock was written after the original capped-set podocyte and fibroblast
results were known. It is explicitly post hoc. Material changes are: removal
of the atlas top-200 cap; per-compartment breadth tiers; one 51-set exact
family; lower-tail and max-|T| inference; a frozen broad structural/scaffold
control; and a seven-covariate annotation-label null across all ten primary
compartments. The output remains blocked from biological promotion by perfect
condition-to-reporter-block aliasing and whole-kidney parent-protein
attribution.

### 2026-08-02 — compartment-wide exact-run decision

The reference-only freeze emitted 51 sets and 9,468 memberships. The exact
primary run enumerated all 63,504 balanced within-plex assignments on 8,021
qualified phosphosite features and 3,524 fixed-null-eligible parent genes.

- Podocyte all-enriched: 89 observable genes, statistic 0.783, conditional
  exact p=0.000819, two-sided max-|T| FWER=0.324.
- Mesenchymal/stromal all-enriched: 40 genes, statistic 0.577, conditional
  p=0.0128, FWER=0.703.
- TAL all-enriched: 16 genes, statistic 0.587, conditional p=0.0463,
  FWER=0.683.
- DCT2/CNT context: four observable genes, non-evaluable at the frozen minimum
  of eight.

Four tier/score rows passed their score-specific two-sided 51-set family, but
no compartment passed the complete adversarial gate. Podocyte passed the seven-covariate
annotation null (BH q=0.0455) but failed the primary family gate. The
mesenchymal/stromal high-specificity tier passed for the median score
(FWER=0.0348) yet lacked scale, matched-observability, and contributor-
concentration robustness: the uncentered statistic attenuated to
0.057 and the parent-protein-adjusted statistic reversed to -0.171. No primary
all-enriched compartment row was family-significant.

Protein and phosphosite reporter-position diagnostics showed no significant
within-block linear trend. This does not remove the step-shaped block alias;
condition remains non-identifiable from tag block. The stop rule retires
further compartment mining.

### 2026-07-29 — Grey60 adversarial go/no reanalysis

After the definitive DCT2/CNT-ASDN reanalysis returned no promotable claim, the
owner authorized a short adversarial evaluation of the historical 48-gene
Grey60 ECM/cell-migration result. The controlling specification is
`docs/GREY60_ADVERSARIAL_REANALYSIS_PLAN_2026-07-29.md`; parameters and frozen
input hashes are in `config/grey60_adversarial_reanalysis.yaml`.

This lock was written after Grey60's original effects, old external
projections, preservation tables, and a preliminary OSD-462 library screen
were known. It is not described as a preregistration predating discovery.

The paper is a go only if Grey60 survives selection-adjusted internal
inference, flight-blind module reconstruction, competition against the broad
GC-derived green module, mouse/gene and composition sensitivities, and
random-effects recurrence across compatible terminal cohorts. OSD-513 is a
live-return moderator and cannot rescue a failed terminal-cohort result.

### 2026-07-28 — DCT2/CNT and ASDN phosphoproteomic rebuild

The owner authorized implementation of the reanalysis developed after the
independent audit of manuscript v12. The new work is governed by
`docs/DCT_ASDN_PHOSPHO_REANALYSIS_PLAN_2026-07-28.md` and
`config/dct_asdn_phospho_reanalysis.yaml`.

This is a prospective specification written **after** the exploratory v11/v12
results were known. It must not be described as a preregistration that predates
those results. Its purpose is to lock the replacement analysis before computing
the new flight-label-permutation results.

The older `agents_instruction.md` remains authoritative only for the historical
cross-OSDR network-aging project. It does not govern this phosphoproteomic
rebuild.

Material changes from v12:

1. Assay/channel and phosphopeptide provenance become hard gates.
2. DCT2/CNT and ASDN annotations are defined without flight contrasts and
   validated against an independent reference.
3. Nominal `p < 0.05` membership is removed as the primary endpoint.
4. The parent gene is the primary inferential unit.
5. The no-flight null is generated by balanced animal-label permutations within
   plex.
6. Canonical NCC/DCT1 machinery is removed before testing the "beyond the
   canonical axis" claim.
7. DCT2/CNT and ASDN are compared with a prespecified family of kidney
   compartments.
8. Manuscript claims and title are determined by explicit pass/fail gates.

### 2026-07-29 — computation-only exact-run amendment

The first exact run was interrupted during label-blind site preparation,
before any exact permutation result was produced or inspected. Profiling showed
that the de-duplication function was performing thousands of one-row pandas
reductions even when every canonical phosphoform key was already unique.

Two computation-only changes were made:

1. An exact fast path now returns already-unique canonical keys without
   one-row reductions. The general duplicate-key path and its per-sample median
   rule are unchanged.
2. The permutation batch size was increased from 256 to 1,024 assignments.

Neither change alters the site universe, assignment space, parent-gene score,
null distribution, set statistic, multiplicity correction, or claim gates.
Smoke-output equivalence is checked before the exact run is restarted.

### 2026-07-29 — pre-interpretation audit corrections

An independent code and estimand audit was completed while the first full
exact run was executing. That run completed and is retained as an audit
baseline, but it is not the definitive claim-decision run because the audit
identified omissions in the implementation of already planned sensitivities
and gates. The corrections below were specified before interpreting that
baseline as a manuscript result:

1. The normalization gate now requires positive, concordant direction under
   both the official-scaled uncentered profile and the summed
   signal-to-noise, channel-centered profile.
2. Leave-one-gene-out direction is accepted only when one result exists for
   every observable set member.
3. The old ratio-or-breadth atlas flag is renamed
   `non_distal_specific_or_broad` and retained as a diagnostic/reference-set
   construction filter. The manuscript claim gate now uses the narrower
   `broadly_expressed` flag: target expression plus detection in at least four
   unrelated compartments.
4. A deduplicated multi-modified/composite phosphoform sensitivity is
   implemented. Composite localization strings are evaluated by their minimum
   component score.
5. The configured strict manual-anchor removal is checked against the Stage-0
   phosphoform table. Because Stage 0 identifies zero isolated qualified
   anchors, this is an explicit no-op; the code fails closed if a future
   qualified anchor lies outside the strict parent-gene exclusions.
6. Statistical eligibility is separated from publication promotion. Perfect
   condition-to-reporter-tag-block aliasing and the absence of an isolated
   canonical NCC/SPAK phosphoform prevent a promoted mechanistic title even if
   a gene-set statistic were to pass.
7. The claim decision now distinguishes DCT2/CNT non-evaluability from ASDN
   failure. If DCT2/CNT is under-covered and ASDN fails, the output says that
   no beyond-axis claim is supported while preserving the fact that DCT2/CNT
   was not tested with adequate coverage.
8. The secondary observability-matched annotation null is restricted to the
   primary profile, primary parent-gene score, primary canonical exclusion,
   and the two frozen primary sets. This changes computation only; it avoids
   thousands of unplanned profile-by-score-by-comparator diagnostics.

The frozen gene-set membership file remains byte-identical
(`ed64f0e20361d21ebc4d2483fce383f5f82e94bb7ec43b66156826c8eb86b945`).
The primary site filter, parent-gene score, exact 63,504-assignment null,
set statistic, minimum observable-gene threshold, and multiplicity rules are
unchanged.

### 2026-07-29 — definitive exact-run decision

The corrected production run completed at
`data/results/run_20260729_v13_continuous_phospho_exact_final/` with all nine
declared profiles and all 63,504 balanced assignments. The frozen primary
universe contains 8,021 phosphosite features and 3,524 fixed-null-eligible
parent genes. The finalized run records:

- DCT2/CNT transition: 5 observable genes, below the minimum of 8;
  `non_evaluable`.
- ASDN: 16 observable genes, competitive statistic 0.718, conditional exact
  \(p=\) maxT \(=0.0291\), but `fail` because the podocyte comparator has a
  larger statistic.
- overall statistical claim tier: `neither`.
- publication promotion: blocked by condition--reporter-tag aliasing and zero
  isolated Stage-0-qualified canonical NCC/SPAK phosphoforms.

The true multi-compartment broad-expression exclusion remains directionally
positive for ASDN but attenuates to statistic 0.538 and \(p=0.0696\). The
observability-matched annotation sensitivity is null (\(p=0.247\)); strict
canonical exclusion and uncentered processing also attenuate the ASDN
evidence. These results were read only after the corrected code and frozen
reference memberships had passed their focused tests.

Read-only reporting and PDF/SVG/PNG figures were generated under the exact run
directory, visually checked, and included in the post-run provenance manifest.

### 2026-07-29 — Grey60 adversarial no-go decision

The owner-authorized Grey60 audit completed under
`config/grey60_adversarial_reanalysis.yaml`.

- Gate A passed: the frozen 48-gene score retained selection-adjusted
  OSD-771 ISS-terminal evidence.
- Gate B failed: zero of 27 flight-blind WGCNA specifications recovered a
  compact Grey60 module. The primary reconstruction overlapped 12 genes in a
  511-gene module (Jaccard 0.0219) and projected with p=0.831.
- Gate C passed: all gene and mouse influence checks retained direction.
- Gate D failed narrowly because the baseline BSL-versus-VIV Hedges g was
  0.563, above the frozen 0.50 ceiling, although technical/composition
  adjustment retained 89.0% of the main effect.
- Gate E failed: only two of four terminal-study effects were positive and the
  modified Hartung-Knapp meta-estimate was g=0.163 (95% CI -0.658 to 0.984).
- Gate F passed as an internal specificity sensitivity but could not establish
  kidney specificity.

The final decision is `NO_GO_RETIRE_STANDALONE_GREY60`. The branch may be used
only as exploratory context or a technical case study. The recommended next
locked project is the OSD-462 matched-library robustness analysis, followed
only if warranted by a cross-mission control-choice sensitivity analysis.

Post-run code audit corrections were conservative: OSD-462 technical-replicate
suffix parsing, a fixed OSD-253 score reference, modified Hartung-Knapp
uncertainty, and explicit signature-coverage/sample-count assertions. None
changed the decision.

---

# Part: Project-wide audits

<a id="project-technical-audit-2026-08-25"></a>

> **Source:** `docs/PROJECT_TECHNICAL_AUDIT_2026-08-25.md` · **Status:** reference audit (2026-08-25)

## RRRM2_Kidney_Transcriptome — Deep Technical Project Audit

**Audit date:** 2026-08-25
**Auditor basis:** direct inspection of the repository at `main` (HEAD `1d165c4`), including source, configs, tests (executed), run outputs, manuscripts, planning documents, and commit history. Not based on README claims.
**Repository state at audit:** 67 commits (2025-12-15 → 2026-07-17); 19 modified and 63 untracked paths; last file-level activity 2026-08-11; test suite executed on 2026-08-25 → **225 passed, 0 failed, 26.4 s**.

---

### 1. What this project is

RRRM2_Kidney_Transcriptome is a **computational research project in statistical genomics**, not a software product. Its object of study is the renal response of mice to spaceflight, and its output is a sequence of inferential claims about that response — most of which the project itself has tested and retired.

#### Origin: this did not begin as a reanalysis

The current README calls the project a "reanalysis." That word describes the last quarter of its life and should not be read backward onto the whole. The founding artifact is an ASGSR-style poster/proposal dated **9 December 2025** (`node2vec_asgsr_osd771_kidney_transcriptomics.pdf`), six days before the first commit. The first README states the motivating gap in the project's own terms:

> The Gap: Transcriptomic mechanisms underlying these changes remain unclear, specifically regarding genes that rewire networks without changing expression levels.

That is an original hypothesis about an unexamined class of signal, not a check on a published result. It was pursued on a newly released dataset chosen for a specific structural reason — per the project's own retrospective, RRRM-2/OSD-771 is "the only kidney dataset that crosses age, mission arm, and flight in a single design." The category the work set out to find, **silent shifters**, was named by the project, not borrowed. The word "reanalysis" first appears in `docs/` on 2026-07-28, with the v13 rebuild.

The accurate three-part shape is therefore:

| Period | What the project was |
|---|---|
| Dec 2025 – May 2026 | **Original method-driven investigation.** New dataset, self-identified gap, novel application of graph embeddings to a co-expression rewiring question, author-named target category, conference proposal |
| May – Jul 2026 | **Self-audit and repeated pivot.** The original method failed its own prespecified validation; the dataset stayed fixed while the question moved |
| Jul 2026 – present | **Reanalysis *and* original synthesis.** The v13 phospho work is genuinely a reanalysis of OSD-462; the cross-mission layer is not a reanalysis of any published claim — by the project's own forward-citation audit, no published equivalent exists |

Calling the whole project a reanalysis understates it in a specific way: it implies the question came from someone else's paper. It did not.

It spans four activity types that are genuinely entangled:

1. **Data analysis / bioinformatics.** Bulk RNA-seq and isobaric-tag phosphoproteomics from NASA Open Science Data Repository (OSDR) missions.
2. **Statistical methodology.** Purpose-built exact and blocked permutation inference, meta-analysis, and null-calibration machinery that does not exist off the shelf in the form used here.
3. **Forensic data auditing.** Reconstruction of assay provenance from raw ISA metadata and MS workbooks, which overturned the project's own prior headline.
4. **Scientific writing.** Thirteen numbered manuscript versions plus supplements, audits, posters, and a retrospective.

#### The problem it addresses

**As posed at the start:** ordinary differential expression measures how much each gene changes, not how genes change what they are co-regulated *with*. The project's founding claim was that spaceflight-associated renal biology includes regulatory reorganization invisible to DE, and that graph embeddings of co-expression networks could measure it — quantifying, per gene, how far its network context moved between flight and control, and whether flight amplifies, dampens, or redirects the ordinary aging trajectory.

**Field context, not the trigger:** the flagship result (Siew et al. 2024, *Nat Commun*, doi:10.1038/s41467-024-49212-1) reports distal-nephron remodeling and NCC dephosphorylation after spaceflight. That work supplied the biological anchor genes and the tubule-centered expectation the project tested against; it did not supply the question.

**As the problem now stands:** after the rewiring premise failed its own validation and the OSD-462 phospho anchor failed provenance audit, the operative question became **which reported renal spaceflight effects actually recur when the analysis unit is one animal and one mission rather than one gene or one dataset, and how large an effect can be excluded for those that do not.**

#### Inputs

| Input | Detail |
|---|---|
| Primary cohort | OSD-771 / GLDS-674 — RRRM-2 mouse kidney bulk RNA-seq, **n = 80** female C57BL/6NTac, 57,278 genes. Full factorial: Age (Young 16 wk / Old 34 wk) × Arm (ISS-Terminal / Live-Animal-Return) × Environment (FLT / HGC / VIV / BSL), 5 mice per cell (`config/metadata_design.yaml`) |
| External missions | OSD-102, OSD-163, OSD-253, OSD-462, OSD-513 bulk RNA-seq from OSDR (`data/external/osdr/`) |
| Phosphoproteomics/proteomics | OSD-462 (RR-10) two 15-plex isobaric workbooks, 20 wild-type female mice |
| Single-cell references | Mouse Kidney Atlas; Tabula Muris Senis kidney; Chen atlas; GSE228367; GSE150338 |
| Spatial references | GSE269622 Visium, GSE269719 Xenium |
| Prior-knowledge resources | Johnson 2023 Ser/Thr kinome atlas, Yaron-Barir 2024 Tyr atlas, LINCS/CMap (GSE92742), decoupleR priors, KEGG/GO/Reactome sets |
| Human context | OSD-656 Inspiration4 urine; NASA Twins Study supplementary tables |

#### Outputs

Frozen YAML specifications; timestamped run directories (81 under `data/results/`) containing TSV result tables, permutation nulls, PDF/PNG/SVG figures, and JSON manifests carrying SHA-256 hashes of inputs, code, outputs, and git state; decision documents in `docs/`; and LaTeX manuscripts.

#### What distinguishes it from a simpler implementation of the same idea

Three things, concretely:

- **The inference is built, not called.** The v13 endpoint is a full enumeration of all 63,504 balanced within-plex label assignments, with each parent gene standardized against *its own* null distribution — computed by re-running site contrasts, gene aggregation, and set statistics for every assignment. There is no library that does this; `src/v13/continuous_phospho_inference.py` (3,048 lines) does it in two chunked passes.
- **Claim gates are code.** `config/*.yaml` files encode minimum observable-gene counts, selectivity criteria, and go/no-go rules *before* the run; the engine emits `claim_tier.tsv` and `claim_gates.tsv` as computed artifacts. The current tier is the machine-produced string `neither`.
- **Negative controls are frozen into the design.** `broad_structural_scaffold_control__all` exists in the compartment family for the express purpose of killing the compartment framing if it wins. That control now ranks 4th of 49 — and the project's own documentation says so rather than hiding it.

---

### 2. The technical workflow as it actually exists

There are **four parallel workflows**, built in sequence. Only the fourth is the current development frontier; the first is retired; the second and third are complete and locked.

#### Workflow A — RNA network rewiring (Dec 2025 – May 2026). Retired.

```
raw counts (n=80) → MuSiC deconvolution (R) → DESeq2 VST + SVA residualization (R)
  → gene panel selection (2,500 protein-coding, biotype-filtered, anchor force-include)
  → cell-standardized shared skeleton (Ledoit-Wolf shrinkage → partial correlation → top-k=80)
  → LIONESS sample-specific edge weights → limma edge-wise regression → predicted networks
  → PecanPy node2vec embeddings (multi-seed, signed pos/neg channels)
  → orthogonal Procrustes alignment on configured anchors → cosine-distance rewiring
  → "silent shifters" (high rewiring ∧ |log2FC| < 0.3 ∧ DE FDR > 0.2)
  → permutation + bootstrap inference → GO/KEGG/Reactome grounding
```

Implemented in `src/preprocessing/`, `src/networks/` (16 modules, 5,976 LOC), `src/statistics/`, `src/enrichment/`, orchestrated by `src/run_all_phases.py` (1,413 lines, phases {0,1,2,3,5,6,7}). Manual intervention: R steps run separately; anchors curated in `config/anchor_genes.yaml`.

Where it stops: the leakage-safe classifier validation (`src/validation/enhanced_cv.py`, all transforms inside folds) **returned negative** — network features did not beat expression baselines. `METHODOLOGY.md` states this plainly: "The audited run is negative." The retrospective (`latex_paper/network_journey_retrospective.tex`, §"why the network never beat differential expression") is the postmortem.

#### Workflow B — OSD-462 Stage 0 provenance audit (July 2026). Complete.

```
OSD-462 ISA metadata + MS workbooks
  → sample/plex/reporter-tag design table (src/multiomics/osd462_stage0.py, 1,110 lines)
  → assay-label reconciliation (protocol TMTpro +304.207 Da vs legacy field "iTRAQ")
  → reporter-position map (baseline 126–128C, flight 129N–131N, ground 131C–133C, both plexes)
  → peptide-level phosphoform qualification (localization score, singly-modified, composite detection)
  → isolated_canonical_assay_features() → count of qualified NCC/SPAK phosphoforms
Output: run_20260728_osd462_stage0/, figures/v13/osd462_reporter_tag_map.*
```

Three findings, each verified in the run outputs:
1. Assay chemistry is internally inconsistent between protocol and metadata field.
2. **Condition is perfectly aliased with reporter-tag block in both plexes, with no cross-plex label swap.** A flight coefficient is therefore not separable from a systematic tag-position effect.
3. **Zero** isolated, qualification-passing canonical NCC/SPAK regulatory phosphoforms exist in the workbook. The feature indexed as NCC T53 is a T53/Y65 co-modified peptide; the SPAK S383 feature is S382/S383 co-modified; positions 65 and 68 are tyrosines, not the canonical regulatory Thr/Ser.

This audit **retracted the project's own v11/v12 headline.**

#### Workflow C — v13 exact continuous phospho inference (July 2026). Complete and locked.

```
frozen config (config/dct_asdn_phospho_reanalysis.yaml)
  + flight-blind gene sets (config/dct_subtype_reference_freeze_v1.yaml, SHA-256 ed64f0e0…)
  → label-blind site universe (loc score ≥ 19, singly modified, no composites, completeness rules)
     → 8,021 phosphosite features, 3,524 parent genes
  → enumerate_balanced_labels(): C(10,5)² = 63,504 assignments, observed forced to row 0
  → PASS 1 (_first_pass_calibration): per-gene null mean/SD over all assignments, chunked (1,024)
  → PASS 2 (_second_pass_inference): competitive set statistic = mean gene Z in set − mean Z in background
  → maxT family {DCT2/CNT, ASDN}; BH family {compartment comparators}
  → claim gates → claim_tier.tsv
  → src/v13/reporting.py → figures + claim_decision_summary.md
  → finalize_inference_provenance.py → provenance_manifest.json (input/code/output SHA-256 + git state)
```

Nine analysis profiles run in parallel (primary, loc-13, site-position collapse, dedup multi-modified, two broad-expression exclusions, uncentered, summed S/N, parent-protein subtracted). Run directory: `data/results/run_20260729_v13_continuous_phospho_exact_final/` (74 MB, 41 files).

Result: **`claim_tier = neither`.** DCT2/CNT non-evaluable (5 observable genes vs frozen minimum 8); ASDN nominally positive (0.718, exact p = maxT = 0.0291) but failed the selectivity gate because podocyte scored higher (1.112, p = 2.36e-4) and the observability-matched ASDN test was null (p = 0.247). Publication promotion blocked by the design/provenance gate.

Manuscript v13 (`latex_paper/manuscript_v13.tex`, 8 pages) reports exactly this.

#### Workflow D — cross-mission clinical renal axes (August 2026). Complete run; paper not written.

```
5 terminal missions (OSD-102, -163, -253, -462, -771), 83 animals (12/12/19/20/20)
  → per-mission VST matrices, symbol mapping, CPM ≥ 0.1 eligibility (src/clinical_axes/data.py)
  → animal-level signed gene z-scores → equal-weight subdomain → axis score (statistics.py)
  → Hedges g per exchangeability stratum → inverse-variance fixed effect within mission
  → REML random effects across missions + modified Hartung–Knapp CI + prediction interval
  → 100,000 blocked whole-pipeline label permutations, max-|T| FWER over the 4 frozen axes
  → adversarial layer: leave-one-mission, leave-one-gene, signed median, common-observable,
     3 RNA preparations, OSD-253 rerun control, OSD-163 mapping-rate residualization,
     10,000 observability-matched panels, 49-set frozen compartment family,
     strict same-tier optimal matching (Hungarian assignment)
Output: run_20260811_clinical_renal_axes_cross_mission/ (94 files),
        figures/clinical_renal_axes_cross_mission/ (3 figures)
```

Primary result, verified directly from `primary_meta_results.tsv` and the decision report:

| Frozen axis | Pooled g (mHK 95% CI) | maxT FWER | I² | Decision |
|---|---:|---:|---:|---|
| Glomerular barrier identity loss | −0.716 (−1.361, −0.072) | 0.0018 | 0.0% | Reject "identity loss"; opposite-direction lead |
| Tubular injury (Havcr1/Lcn2) | 0.570 (−0.095, 1.234) | 0.0263 | 8.0% | No-go — CI crosses zero |
| Fibrosis / maladaptive repair | 0.311 (−0.732, 1.355) | 0.785 | 62.5% | No-go — null, heterogeneous |
| Distal transport identity loss | −0.153 (−1.319, 1.012) | 0.986 | 68.8% | No-go — null, heterogeneous |

Compartment family (verified by reading `compartment_context_meta_results.tsv` directly, 49 sets):

| Rank | Set | g | mHK CI | maxT FWER | I² |
|---:|---|---:|---:|---:|---:|
| 1 | podocyte high_specificity | 0.689 | 0.042 – 1.336 | **0.0189** | 0% |
| 2 | podocyte all_enriched | 0.567 | −0.078 – 1.213 | 0.105 | 0% |
| 3 | podocyte broad_enriched | 0.554 | −0.090 – 1.198 | 0.120 | 0% |
| **4** | **broad_structural_scaffold_control__all** | **0.549** | −0.095 – 1.193 | 0.128 | 67.3% |
| 5 | podocyte scaffold_excluded | 0.537 | −0.108 – 1.181 | 0.149 | 0% |
| 6 | principal_cell broad_enriched | 0.530 | −0.102 – 1.162 | 0.143 | 0% |

Only row 1 clears the family. But the declared structural negative control is row 4 — above the podocyte tier built by *removing* structural genes. This is the open question the project is currently sitting on.

---

### 3. Capability audit

#### A. Implemented and demonstrated

- **Exact conditional permutation inference over the full balanced label space** (63,504 assignments), with per-gene null standardization, chunked two-pass computation, nine parallel analysis profiles, and machine-emitted claim gates. Run artifacts and hashes exist.
- **Cross-mission random-effects meta-analysis under 100,000 blocked whole-pipeline permutations** with REML τ², modified Hartung–Knapp intervals, prediction intervals, and max-|T| FWER. Implemented in a batched/vectorized form (`_batch_tau2_reml`, `_batch_reml_mkh` in `src/clinical_axes/statistics.py`) so that the full REML fit is recomputed for every permutation rather than approximated.
- **MS assay-provenance forensics.** Reporter-tag design reconstruction from ISA metadata; peptide-level phosphoform qualification; detection of co-modified peptides and residue mis-indexing.
- **Flight-blind reference construction.** GSE228367 raw-count reconstruction from 10x matrices, replicate-summed DCT1/DCT2, paired edgeR pseudobulk; GSE150338 fine-subtype and microdissection checks; Mouse Kidney Atlas compartment tiers. Built without reading flight effects (`src/subtype_reference/reference_builder.py`, 788 lines).
- **Observability-matched null panels.** Genes matched on abundance, variance, atlas specificity, source-study detection fraction, and non-target compartment breadth, with balanced unique panels and optimal (Hungarian) assignment (`src/clinical_axes/matching.py`).
- **Provenance manifesting.** SHA-256 over inputs, code files, every output, plus git commit and porcelain-status hash.
- **Reproducibility harness.** 225 tests, executed clean at audit time.
- **Manuscript production.** 13 numbered versions plus supplements; v13 compiles to an 8-page PDF.

#### B. Implemented but preliminary or approximate

- **The podocyte cross-mission result.** Real, adversarially tested eleven ways, and it survives all of them — but the effect is moderate, the mHK CI barely excludes zero (0.042–1.336), the prediction interval crosses zero, and the declared structural control sits 0.14 below it against CI widths of ~1.3. The project's own §3b amendment states the honest reading: a band of structural/compartment sets drifting positive at g ≈ 0.45–0.57 with the podocyte tier at the top.
- **The compartment lock is retrospective.** `plan_changelog.md` says so explicitly for both the 2026-08-02 and 2026-08-11 locks. These are post-hoc specifications written before *computing new results*, not preregistrations predating discovery — and the documents refuse the stronger word.
- **OSD-462 reporter-position bounding.** Within-block slopes are non-significant across all six block × plex estimates (pooled +0.0072 log2/step, predicting −0.036 vs observed −0.179/−0.157). This bounds a *linear* positional trend at ~20–23% of the effect. A step-shaped block effect remains invisible to it. Position is also confounded with animal-ID fill order. The project labels this "bounded, not resolved."

#### C. Partially implemented

- **Cell-type deconvolution.** MuSiC pipeline, hybrid reference build, DCT_early/DCT_late splitting, and three generations of sanity checks (`data/results/deconvolution_sanity_check*.tsv`) exist. Composition is used as a residualization covariate and in composition-aware phospho robustness tests, but deconvolved proportions are not the basis of any surviving claim.
- **`scripts/run_full_pipeline.py`** — 157 lines, described in `FILE_SUMMARY.md` as "Legacy placeholder (not currently used)." Accurate.
- **`src/v11/cmap_screen.py`** (LINCS/CMap) and **`kinome_atlas_ksea.py`** — implemented and tested, but explicitly labelled appendix-tier / hypothesis-generating; they feed no current claim.
- **OSD-656 human urine context** (`src/clinical_axes/osd656_context.py`) — implemented, run, and deliberately non-inferential by design; the module docstring forbids using it as validation.

#### D. Currently under active implementation

Nothing is mid-edit. The last file modification is 2026-08-11 16:27. The frontier is defined but paused:

- **K0** — regress the high-specificity podocyte score on flight adjusting for `broad_structural_scaffold_control__all`, blocked by mission, HC3, same permutation scheme, plus the reciprocal. **Not implemented.** The nearest machinery, `scripts/clinical_axes/run_barrier_specificity_adjustment.py`, hardcodes barrier-core as outcome and the disjoint podocyte tier as proxy (lines 68–83); K0 requires generalizing outcome/adjuster selection. This is a small change to an existing, working script.
- **The podocyte manuscript.** Fully blueprinted (`docs/PODOCYTE_CROSS_MISSION_PAPER_BLUEPRINT_2026-08-11.md` — title, one-sentence paper, evidence tables, prior-art position). No `.tex` exists.

#### E. Planned or documented but not implemented

- Glomerular morphometry validation (WT1⁺ nuclei per glomerulus and per tuft area; nephrin/podocin/synaptopodin staining) — specified precisely, routed as a collaboration ask through the NASA PI, contingent on external tissue and an external group.
- Repository hygiene for reviewer verification: committing run directories, dropping the `latex_paper/*` gitignore exclusion, tagging frozen configs. Scheduled at weeks 7–9 in the plan; not done.
- Forward-citation searches from Melica 2024; the Siew/da Silveira ones are done.
- Standalone publication of the retrospective, sequenced *after* the primary paper.

Explicitly retired in `docs/POST_V13_DIRECTION_DECISION_2026-08-11.md` §9: no v14, no further OSD-462 compartment mining (2026-08-02 stop rule), no Grey60 rescue, no LayerScore method paper, no OSD-462 data note.

---

### 4. What was actually built

**The exact permutation inference engine** (`src/v13/continuous_phospho_inference.py`). Designing the estimand is the substantive part: replacing a nominal-p phosphosite contingency endpoint with one continuous score per parent gene (`median(−site effect)`), standardized against a gene-specific null that preserves that gene's own site count, missingness pattern, and within-protein site dependence. Then making it computable: two passes, chunked at 1,024 assignments, with the observed assignment pinned to row 0 and verified by assertion.

**The cross-mission meta-analytic estimator** (`src/clinical_axes/`, 2,274 LOC across 6 modules). Choosing one biological animal as the unit and one estimate per mission — rather than treating correlated genes as inferential units — is the design decision that retired the project's own earlier `p = 7e-4` matrix/ECM result. The batched REML implementation exists because a whole-pipeline permutation requires refitting τ² 100,000 times.

**The Stage-0 forensic audit.** This is the single highest-value piece of work in the repository and it is destructive of the author's own prior claim. Finding that the T53-indexed feature is co-modified, that positions 65/68 are tyrosines, and that condition is perfectly aliased with reporter-tag block required reading the ISA metadata and MS workbooks at peptide level rather than trusting summary tables.

**Flight-blind reference construction.** Rebuilding DCT1/DCT2 references from GSE228367 raw 10x matrices with replicate-summed pseudobulk and paired edgeR, plus GSE150338 microdissection validation, specifically so that the marker sets could not have been influenced by the flight effects they would later be tested against.

**Observability-matched and same-tier-matched nulls.** Two generations: 10,000 six-gene panels matched on RNA observability/expression/variability/breadth; then a stricter audit where every comparator was drawn from the same frozen `high_specificity` atlas rule and matched on seven variables including atlas specificity ratio and detection breadth, with common-support trimming and optimal unique assignment.

**The claim-gate architecture.** Encoding go/no-go criteria in frozen YAML and emitting the tier as a computed artifact is a design decision that removes the author's discretion at the point where discretion is most dangerous.

**The network pipeline** (Workflow A) — skeleton construction, LIONESS, edge regression, node2vec/Procrustes rewiring, silent shifters, leakage-safe CV. Built, audited, found negative, documented as negative.

**Division of labor.** The repository is single-author. `agents_instruction.md` (34 KB), `docs/plan_changelog.md`, and `docs/owner_decisions.md` show the working pattern: Ibrahim writes the specification, estimand, guardrails, thresholds, and acceptance criteria; AI coding agents implement against that specification; decisions are recorded as owner decisions. One external interaction is visible in git — PR #1 (`copilot/fix-marker-validation-issue`, 2026-02-17), a marker-validation and two-stage deconvolution change, merged after code review. A NASA PI is referenced as available for tissue access and publishing help; no PI-authored artifact appears in the repository.

---

### 5. Technical depth

**Enumerating the exact null instead of sampling it.** With 5 flight and 5 ground animals in each of two plexes, the balanced label space is C(10,5)² = 63,504 — small enough to enumerate, large enough that naively recomputing site contrasts → gene aggregation → set statistics 63,504 times over 8,021 sites × 3,524 genes is expensive. The solution is a two-pass chunked design where pass 1 accumulates per-gene sums and sums-of-squares to get the null moments and pass 2 reuses them. *Status: complete and correct as implemented; validated by contract tests in `tests/test_v13_corrected_engine_contracts.py`.*

**Gene-specific null calibration under structured missingness.** Phosphosites are unevenly observed across genes, and sites on the same protein are dependent. Standardizing each gene against its own permutation null — rather than a pooled null — preserves site count, missingness pattern, and dependence structure. *Status: complete; this is the methodological core of v13.*

**Refitting REML inside a permutation loop.** A "whole-pipeline" permutation means the mission-level Hedges g, the inverse-variance within-mission pooling, the REML τ², and the Hartung–Knapp adjustment must all be recomputed for each of 100,000 label draws. Done naively this is intractable in Python; `_batch_reml_score` / `_batch_tau2_reml` / `_batch_reml_mkh` vectorize the τ² root-find across permutations. *Status: complete.*

**Non-identifiability that no estimator can fix.** OSD-462's condition is perfectly aliased with reporter-tag block. The project's response — bounding the linear component, showing the phospho-vs-protein layer asymmetry, and then declaring the claim blocked regardless of the p-value — is the correct one. *Status: correctly diagnosed, correctly declared unresolvable with these data. Genuinely unresolved and unresolvable without a label-swapped experiment.*

**Separating a compartment signal from a protein-class signal.** If broadly-expressed structural genes drive the effect, "podocyte program" is the wrong name for it. The frozen scaffold control was built for this, and it now ranks 4th of 49. The literal kill criterion ("beats every compartment set") is not triggered; the spirit of it is in question. *Status: **unresolved**. This is the K0 gap, and the project has correctly identified it as the load-bearing open question rather than declaring victory on the FWER.*

**Composition vs. per-cell transcription in bulk RNA.** Higher podocyte-marker abundance can mean more podocytes, different tissue sampling, or more transcription per podocyte. *Status: acknowledged as unresolvable in bulk RNA; correctly deferred to morphometry.*

**Debugging a pipeline that kept producing attractive results.** The commit history and audit documents record the pattern: `docs/statistical_assessment_v5.md` (25 KB) and `annotated_issues_v5.md` produced the May 2026 remediation, which removed post-hoc focused permutation, replaced unsigned Stouffer aggregation as primary inference, moved all transforms inside CV folds, tightened the silent-shifter definition to require contrast-matched DE, and forbade selecting Procrustes anchors from observed low-rewiring genes (which would have been circular). Each of these is a self-inflicted correction that reduced the strength of an existing claim.

---

### 6. Technical maturity

The right question for this project: **could its analyses support a defensible scientific conclusion, and how far can its outputs be carried?**

**Yes, for negative and boundary claims — at manuscript strength.** The v13 manuscript exists, compiles, and states a conclusion that the run artifacts support exactly: OSD-462 does not support a selective extension of phosphosite suppression into DCT2/CNT or ASDN, and its design and phosphoform provenance prevent attribution to flight or isolated canonical NCC/SPAK regulation. Every number in the abstract traces to a hashed table in the locked run directory.

**Provisionally, for the one positive claim.** The cross-mission podocyte result has more adversarial testing behind it than most published spaceflight-omics results: five missions, animal-level units, blocked whole-pipeline permutation with FWER control, a 49-set frozen comparator family, two generations of matched nulls, and leave-one-out at both mission and gene level. What it lacks is (a) K0, and (b) any measurement that separates cell number from per-cell expression. It is a strong hypothesis at manuscript-draft strength, and the blueprint is honest that the compartment scan followed the targeted result.

**No, for mechanism or physiology.** The README's "Claim boundaries" section lists seven things the repository does not support, including transporter flux, electrolyte, aldosterone, renin, and blood-pressure conclusions, and cell-of-origin localization from whole-kidney phosphoproteomics. That list is accurate.

**Reproducibility, with one real caveat.** Code, configs, tests, and provenance manifests are in good shape — 225 tests pass from a clean checkout, and every locked run carries input/code/output hashes. But `.gitignore` excludes `data/results/`, `data/external/`, `data/processed/`, and all of `latex_paper/*` except v11; the last commit is 2026-07-17 while the current analyses date to 2026-08-11. **The claim that configurations were frozen before testing is currently unverifiable from git history.** The project's own plan flags this as "an afternoon of work" and schedules it at weeks 7–9.

---

### 7. Intended system, direction, and what "done" means

#### A. What exists now, as part of the intended endpoint

The cross-mission estimator (`src/clinical_axes/`), the frozen 4-axis family, the 49-set compartment family, the adversarial suite, the three figures, and the decision report are not preparation for the intended paper — they *are* its results section. The blueprint says the decision report "is most of a draft." The Stage-0 material is also load-bearing in the new context: it justifies why OSD-462 enters the RNA synthesis on total-RNA with mRNA/UPX as within-animal sensitivities, and why its phosphoproteomics is excluded from the evidence base.

#### B. What is being built

One test (K0 + its reciprocal) and one manuscript. K0 decides the title, not whether the paper exists — the blueprint carries two headline branches that share introduction, methods, eligibility gates, four-axis null results, and boundary statements:

- **If K0 survives:** *A recurrent podocyte-associated kidney transcript program across five mouse spaceflight missions.*
- **If K0 collapses:** *Most reported renal responses to spaceflight do not recur across independent mouse missions* — with the structural drift reported as the one positive and explicitly labelled non-attributable.

#### C. What remains

1. K0 implementation and run (small — generalize an existing script).
2. Manuscript drafting (~4 weeks planned).
3. Repository verifiability work: commit run directories, un-ignore `latex_paper/`, tag frozen configs.
4. Remaining forward-citation search (Melica 2024).
5. PI contact and the morphometry collaboration ask.
6. Internal review → bioRxiv → journal submission.

#### Definition of "done"

A researcher opens the preprint and finds: a mission-level effect estimate with a confidence interval and a prediction interval for each of four clinically anchored renal programs across five independent mouse spaceflight missions, computed from one score per animal and one estimate per mission; the eligibility gates (5′/3′ coverage, OSD-253's confounded arm, OSD-462's reporter alias and preparation instability) that justify which cohorts entered; one positive compartment-level result reported alongside the frozen structural control that nearly matches it; the specific boundary statement that bulk RNA cannot separate cell representation from per-cell transcription; and a precisely specified morphometry experiment (WT1⁺ nuclei per glomerulus and per tuft area, plus nephrin/podocin/synaptopodin) that would resolve it. They can clone the repository, run `pytest`, re-execute the locked run from the frozen config, and reproduce every number by hash.

Concretely, "done" means someone can answer a question they cannot answer today: **which reported renal spaceflight effects survive when each mission contributes one estimate, and how large an effect can be excluded for the ones that do not?** No existing work provides this — Siew 2024 pools across missions without mission-level effect-size synthesis; da Silveira 2025 compares two studies by strain.

#### Is the current architecture consistent with that endpoint?

Yes, and this is a change from the project's earlier state. Workflow A (networks) was a dead end and is architecturally irrelevant to the endpoint — it survives as a retired module tree and a retrospective. Workflows B–D are all load-bearing. `src/clinical_axes/statistics.py` is deliberately free of repository paths, cohort names, gene panels, and biological interpretation, which is what makes it reusable across axis families; the compartment family, the strict-matching audit, and (with a small change) K0 all plug into the same primitives. Reaching the endpoint requires *adding* one test and writing prose, not redesigning anything.

One structural tension is worth naming: the project's own diagnosis is that across v1–v13 the **dataset was fixed and the question floated** — PPAR → rewiring → age interaction → LAR reversal → multi-omic anchor → DCT1 → DCT2/CNT → ASDN → Grey60 → four clinical axes. Ten hypotheses, one corpus. Workflow D inverts this (fixed question, five cohorts), which is why it is the right frontier. But the podocyte headline was itself found by scanning a 49-set family after the targeted axes failed, so the *newest* result was again produced by the old pattern. The blueprint says this in those words, which is the correct handling.

---

### 8. Where the chain stops

```
scientific question   ██████████ implemented (frozen, four axes + compartment family)
cohort assembly       ██████████ implemented (5 missions, 83 animals, eligibility gates)
preprocessing         ██████████ implemented (VST, symbol mapping, CPM eligibility, QC audit)
estimator             ██████████ implemented (animal → mission → REML/mHK → blocked permutation)
adversarial audit     ██████████ implemented (11 checks + strict matching + K1–K4)
specificity resolution ███░░░░░░░ K0 NOT RUN  ← the chain stops here
manuscript            ░░░░░░░░░░ blueprinted, no .tex
external validation   ░░░░░░░░░░ specified; requires tissue + external group
preprint / publication ░░░░░░░░░░ target Dec 2026 – Jan 2027
```

The parallel phospho chain (Workflows B–C) runs to completion — question → audit → exact inference → claim gate → manuscript v13 — and terminates at a documented boundary rather than a gap. The network chain (Workflow A) terminates at a negative validation result and a retrospective.

---

### 9. Gaps between current state and endpoint

**K0: podocyte-vs-structural-scaffold specificity.**
*Missing:* a regression of the high-specificity podocyte score on flight adjusting for `broad_structural_scaffold_control__all`, blocked by mission, HC3, same permutation scheme, plus the reciprocal.
*Why it matters:* it decides whether the paper's title names podocytes. The declared negative control ranks 4th of 49, and the FWER result answers "is this row unusual within the family," not "is this a podocyte signal rather than a structural one."
*Status:* clearly planned, authorization-blocked, not implemented.
*Where it belongs:* inside the project — generalize `run_barrier_specificity_adjustment.py` to parameterize outcome and adjuster.
*Closure artifact:* a `podocyte_scaffold_adjustment_meta.tsv` giving adjusted and reciprocal-adjusted estimates with mHK intervals, in the same format as the existing `barrier_proxy_adjustment_meta.tsv` (which showed 0.507 → 0.070 for the barrier case).

**Cell representation vs. per-cell transcription.**
*Missing:* any measurement that distinguishes more podocytes from more expression per podocyte.
*Why it matters:* the paper's central biological claim is unresolvable without it; bulk RNA cannot do it in principle.
*Status:* specified in detail, requires external tissue and an external group; not scheduled as a precondition for the preprint.
*Where it belongs:* experimental measurement, outside the project — Sarder's morphometry pipeline (already used in the flagship paper), on sections that already exist.
*Closure artifact:* WT1⁺ nuclei per glomerulus and per tuft area, plus nephrin/podocin/synaptopodin staining, on flight vs. ground sections.

**Reviewer-verifiable freeze history.**
*Missing:* commits for the run directories and configs; `latex_paper/*` is gitignored except v11; last commit predates the current analyses by ~4 weeks.
*Why it matters:* every "frozen before testing" statement in the manuscript is currently unverifiable from repository history, and a reviewer will check.
*Status:* known, scheduled, trivial.
*Closure artifact:* a tagged commit containing `config/clinical_renal_axes_cross_mission.yaml` and the run directory, dated before the results commit.

**The podocyte manuscript.**
*Missing:* the `.tex`.
*Status:* blueprinted in full; both headline branches specified; figures exist.
*Closure artifact:* `latex_paper/manuscript_podocyte_cross_mission.tex` compiling to a preprint PDF.

**Prediction beyond the observed missions.**
*Missing:* nothing implementable — the prediction interval crosses zero and a sixth mission would be required.
*Status:* correctly reported as a limitation rather than treated as a gap.

---

### 10. Validation and evidence

| Mechanism | What it validates | What it does not | Strength |
|---|---|---|---|
| 225 unit/contract tests (executed clean, 2026-08-25) | Statistical primitives, config consistency, engine contracts, fold safety, provenance schema | That the biological conclusion is correct | Strong for code; silent on science |
| Exact enumeration of all 63,504 balanced assignments | The conditional p-value is exact, not Monte Carlo | Exchangeability itself — which the reporter alias breaks | Strong, but conditional on an assumption the project says is violated |
| 100,000 blocked whole-pipeline permutations + maxT | Family-wise error over the frozen axes | Whether the frozen family was the right family | Strong within the family |
| Observability-matched panels (10,000 draws; pools of 20/50/100/200) | The effect is unusual against genes matched on expression/variance/breadth (p = 0.0062) | Whether matching variables capture the relevant nuisance | Good |
| Strict same-tier matching (Hungarian, 7 covariates, 142 targets vs 543 candidates) | The atlas abundance/specificity extreme does not explain the result | Generalization of the target-minus-matched contrast to new missions | Good; the strongest single check |
| Leave-one-mission / leave-one-gene | No single mission or gene carries the effect (all retained direction; Nphs2 = 34.2%, removal still g = −0.524) | Correlated-gene structure across the panel | Good |
| Three RNA preparations of the same 20 animals | Result holds under total-RNA, mRNA, UPX (g = −0.673, −0.686) | Library-prep discordance in general | Good |
| Frozen structural negative control | That a protein-class explanation was *tested* | Which of podocyte vs. structural drift carries the signal — **it ranks 4th of 49** | Currently the weakest link |
| Provenance manifests (SHA-256 inputs/code/outputs/git) | That a given table came from a given code state and input | That the config predates the result — git history does not currently show this | Strong in file, weak in repository |
| Flight-blind reference construction | Marker sets were not selected using the flight effects they test | Whether the atlas itself is right for mouse kidney | Good |
| Prior-art audit (51 Siew-citing papers screened, Crossref/OpenAlex/Semantic Scholar) | No published recurrent podocyte-transcript program across missions | Systematic-review completeness — the project says it is not one | Adequate and honestly scoped |
| Leakage-safe cross-validation (all transforms in-fold) | That network features do **not** beat expression baselines | — | Strong; a validated negative |

**Outputs with little or no independent validation:** everything downstream of bulk RNA compartment attribution. There is no histology, no cell-resolved expression, no protein-level podocyte measurement, no urinary albumin/creatinine, and no independent sixth mission.

**Validation that only becomes relevant later:** morphometry and ultrastructure are meaningless until the K0 question fixes what the claim is about.

---

### 11. Important technical decisions and project evolution

**9 Dec 2025 — the founding proposal.** An ASGSR-style poster/proposal (`node2vec_asgsr_osd771_kidney_transcriptomics.pdf`) predates the git history by six days. It specifies the method concretely — node2vec biased random walks (p = 0.25, q = 4.0, walk length 80, 200 walks/node, window 10, ten seeds), Procrustes alignment on housekeeping/ribosomal anchors, rewiring read off as cosine distance — and names four aims, the fourth of which is validating the embeddings through cross-condition predictive modeling. That fourth aim is the one that later kills the premise; the project promised the test in advance and then ran it.

**Dec 2025 – Feb 2026 — the network premise.** node2vec embeddings on sample-specific networks to find "silent shifters": genes that rewire without changing expression. Deconvolution via MuSiC with a hybrid Tabula Muris Senis + Chen reference; DCT split into early/late (commit `250187f`); DCT residualized for anti-confounding (`b096e3c`). PR #1 added a two-stage deconvolution and marker guards after code review.

**Mar 2026 — first writeup, first cracks** (`latex_paper/main.tex`). The retrospective's §"Anatomy of a silent shifter (and why the definition was ill-posed)" records the core problem: the definition mixed a rewiring statistic with a null DE result without requiring the DE contrast to match the rewiring contrast.

**Apr–May 2026 — the audits land.** `docs/statistical_assessment_v5.md` (25 KB) and `annotated_issues_v5.md` drove commit `35ab40c` ("Remediate methodology and add validation modules"). Effects: post-hoc focused permutation removed entirely; unsigned Stouffer aggregation demoted from primary inference to a signed incident-edge t-statistic calibrated by within-stratum permutation; silent shifters redefined to require contrast-matched DE; Procrustes anchors moved from observed low-rewiring genes (circular) to a config file with a ≥20 mapped-anchor hard failure; ribosomal/translation genes excluded from anchors because translation biology is a result of interest, not a neutral reference.

**May 10 — the cross-validation that would not cooperate.** Fold-safe rerun of the network-vs-expression classifier came back negative. This is the moment the network premise stops being viable, and it is recorded as such rather than buried.

**May 12–20 — three pivots in eight days.** WGCNA module activity (`manuscript_wgcna_pivot.tex`); then the contrast-vector framework (`agents_instruction.md`, locked May 2026) reformulating the question as a projection of the flight aging vector onto the control aging vector with β/cosθ/ρ interpretation categories and five explicit guardrails; then the LAR-reversal detour and the v5 reckoning.

**May 22 – Jul 2026 — the phosphoproteomic pivot.** OSD-462 multi-omics enters (`125e2a2`). v11 builds DCT1 phospho-mediation, kinome KSEA, CMap screening, human concordance, and a proteome observability-bias audit. v12 promotes the DCT2 subtype result to the headline.

**Jul 28–29 — Stage 0 invalidates the anchor.** The provenance audit finds the reporter alias, the assay-label inconsistency, and zero isolated canonical phosphoforms. The v11/v12 headline is retracted by its own author. v13 is rebuilt from scratch as an 8-page provenance/boundary report with a new estimand, and returns `claim_tier = neither`.

**Jul 29 — Grey60 no-go.** The last standing positive RNA result (48-gene ECM/cell-migration module) is put through six gates. Gates B (flight-blind module reconstruction: 12/48 overlap, Jaccard 0.022, projected p = 0.831, 0/27 grid recoveries), D (baseline falsification g = 0.563 vs 0.50 ceiling), and E (external recurrence: meta g = 0.163, CI −0.658 to 0.984) fail. Retired.

**Aug 2 — compartment-wide stop rule.** A final post-hoc audit across ten kidney compartments. Four tier/score rows pass their score-specific family; none passes the complete adversarial gate. Further compartment mining is retired by rule.

**Aug 11 — the reframe.** The cross-mission clinical-axes analysis returns no-go on all four axes plus one podocyte lead. The direction document diagnoses the structural error — dataset fixed, question floating, ten hypotheses on one corpus — and inverts it: fix the question, float the evidence base. Same day, the §3b amendment self-corrects the podocyte enthusiasm after reading `compartment_context_meta_results.tsv` directly and finding the structural control at rank 4.

**Net effect:** the project has retired more claims than it has kept. That is visible in the artifacts, not just asserted.

---

### 12. Failures, limitations, unresolved problems

#### Major — affect what the current work can claim

1. **Podocyte vs. structural drift is unresolved** (K0). Rank 4 of 49 for the declared negative control; point estimates differ by 0.14 against CI widths of ~1.3.
2. **OSD-462 condition is perfectly aliased with reporter-tag block.** Non-identifiable from these data. Blocks the entire phospho layer from causal attribution regardless of statistics.
3. **Bulk RNA cannot separate cell representation from per-cell transcription.** Structural, not fixable in software.
4. **The prediction interval crosses zero** (−1.455, 0.023 for the glomerular panel). Coherence across five observed missions is not a guarantee for a sixth.
5. **Adjustment for a disjoint podocyte proxy absorbs the barrier-core effect** — verified directly: 0.507 (CI 0.162–0.854) → 0.070 (CI −0.379–0.533), with I² rising 0% → 72%. The six barrier-core genes do not move beyond the broader program.
6. **Locks are retrospective.** Stated in `plan_changelog.md` for the 2026-08-02 and 2026-08-11 specifications; the compartment scan followed the targeted result.
7. **Freeze history is not verifiable from git.** Last commit 2026-07-17; the August analyses, configs, and run directories are uncommitted or gitignored.
8. **Small n throughout.** 5 mice per design cell in OSD-771; 12–20 animals per mission; five missions in the synthesis; k = 5 for every REML fit.

#### Secondary

- Documentation drift: `README.md` reports "199 passed" against an actual 225; `FILE_SUMMARY.md` references `src/utils.py`, which does not exist (`src/common.py` does); `METHODOLOGY.md` carries a scope notice because most of its content describes the retired pipeline.
- `scripts/run_full_pipeline.py` is a 157-line unused placeholder alongside the real orchestrator `src/run_all_phases.py`.
- Repository hygiene: `.DS_Store` files, a stray `.swp`, `__pycache__` directories tracked in `scripts/`, `permutedStats-actualModules.RData` (564 KB) at root, `venv/` (1.2 GB) and `tmp/` (43 MB) in the working tree, and zipped run archives under `data/results/`.
- `LICENSE` is a zero-byte file.
- Environment drift: `requirements.txt` pins Python 3.11 while `environment.yml` specifies Python 3.10; several dependencies are commented out with notes about conflicts.
- Deconvolution has three generations of sanity-check outputs and no single authoritative one.

#### Expected incompleteness — not failures

- No podocyte manuscript: drafting has not started, by plan.
- No histology or morphometry: requires external tissue and an external group, and is deliberately not a precondition for the preprint.
- No sixth mission: none exists.
- K0 not run: awaiting owner authorization per §12 of the direction document.

---

### 13. Actual technical ambition

The ambition has changed once, and the change is the substance of the project's second year.

**Originally:** demonstrate that co-expression network rewiring carries renal spaceflight signal that differential expression misses, and deliver a ranked set of "silent shifter" genes as candidate drivers of distal-tubule remodeling. This was an original bet on an unexamined signal class, pursued on a dataset chosen for its unique three-way design. It was tested by the project's own prespecified classifier validation and did not survive.

**Now:** the project is trying to build **a mission-level reproducibility layer for spaceflight renal biology** — an estimator that takes independent rodent missions, produces one effect estimate per mission with a confidence interval and a prediction interval, controls family-wise error across a prespecified set of biological programs, and reports both what recurs and what can be excluded.

That is a different object from what the field currently has. Siew 2024 pools ~11 mouse missions pan-omically but does not synthesize mission-level effect sizes with FWER control; da Silveira 2025 compares two studies by strain. The forward-citation audit found no cross-mission animal-level meta-analysis of spaceflight kidney.

The existing components are the layer: `src/clinical_axes/` is the estimator, the frozen configs are the program definitions, the adversarial suite is the credibility layer, the Stage-0 material is the eligibility layer, and the retired workflows are the specificity control that shows the pipeline returns nulls. When the chain completes, someone can ask "does effect X recur across missions, and if not, how large an effect can be excluded?" and get a numeric answer with an interval.

**How much of that is in the repository today:** the machinery, entirely. The application to four clinical axes and 49 compartments, entirely. The one open specificity question, not yet. The write-up, not yet. The experimental validation, not at all and not intended to be.

**Is development moving toward it?** Yes, and the trajectory corrected in August. The first year fixed the dataset and floated the question. Workflow D fixes the question and floats the evidence base, which is the design the ambition requires. The remaining risk is that the newest positive result was itself found by scanning a 49-set family — the pattern the reframe was meant to end — and the project's own documents say so.

---

### 14. Project scale

| Measure | Value |
|---|---|
| Git-tracked files | 253 (184 `.py`, 23 `.R`, 22 `.md`, 10 `.yaml`) |
| Python in `src/` | 39,443 lines across 16 subpackages, 95 modules |
| Largest modules | `v13/continuous_phospho_inference.py` 3,048; `v11/core_analysis.py` 2,004; `v13/reporting.py` 1,529; `run_all_phases.py` 1,413; `v13/compartment_adversarial_audit.py` 1,314; `multiomics/osd462_stage0.py` 1,110 |
| Analysis scripts | ~80 under `scripts/`, organized into 8 workflow subdirectories |
| R code | 27 scripts, 8,088 lines (deconvolution, DESeq2/limma, WGCNA, pseudobulk references) |
| Tests | 44 files, 225 tests, 5,586 lines — all passing at audit |
| Frozen configurations | 16 YAML files (`config/`) |
| Decision & planning documents | 65 files in `docs/` (~1.2 MB) |
| Manuscript versions | 13 numbered (v1–v13) plus supplements, methods, results compendia, critique reports, posters, a retrospective, and a preregistration — 300 files in `latex_paper/` (~51 MB) |
| Timestamped run directories | 81 under `data/results/` |
| Data volume | 14 GB |
| Commits | 67 (2025-12-15 → 2026-07-17) |
| Primary cohort | 80 mice × 57,278 genes, 2 × 2 × 4 factorial |
| Cross-mission synthesis | 5 missions, 83 animals (12/12/19/20/20) |
| Phospho analysis universe | 8,021 sites → 3,524 parent genes |
| Exact permutations | 63,504 (complete enumeration) |
| Monte Carlo permutations | 100,000 blocked, per axis family |
| Frozen gene-set families | 4 clinical axes; 49-set compartment family; 51-set coherence family; 10 compartments × breadth tiers |
| Matched-null draws | 10,000 (observability); balanced same-tier panels over 142 targets vs 543 candidates |

---

### 15. External dependencies vs. project work

| Dependency | What it does | What the project supplies |
|---|---|---|
| NumPy / pandas / SciPy | Array math, tabular I/O, distributions | The permutation design, chunking strategy, per-gene null calibration, and every statistic computed on top |
| statsmodels | Regression fitting, HC3 covariance | The estimand (animal → mission → meta), the blocking structure, the exchangeability strata |
| — (no meta-analysis library) | — | **REML τ² estimation, modified Hartung–Knapp intervals, prediction intervals, and their batched forms are implemented in-repo** (`src/clinical_axes/statistics.py`) |
| PecanPy | node2vec random walks and embedding training | Graph construction from the skeleton, signed pos/neg channel design, multi-seed protocol, Procrustes alignment and rewiring metric |
| limma / edgeR (via R) | Empirical-Bayes moderation, pseudobulk DE fitting | Design matrices, contrast definitions, covariate policy (`validate_covariate_policy`), replicate-summed pseudobulk construction |
| MuSiC | Cell-type deconvolution solve | Reference assembly (TMS + Chen hybrid), DCT subtype splitting, marker curation, sanity-check design |
| DESeq2 / SVA | VST normalization, surrogate variables | Which covariates are removed, and the policy forbidding double-adjustment downstream |
| WGCNA | Module detection | The 27-specification flight-blind grid, the preservation criteria, the Jaccard/projection gates |
| scikit-learn | Classifiers, PCA, scaling | The fold-safe protocol that puts *every* transform inside folds — the design decision that turned the classifier result negative |
| gseapy | Preranked GSEA | Gene-set curation, direction registry, the `context_detected` vs `replicated` distinction |
| SciPy `linear_sum_assignment` | Hungarian assignment | The matching covariates, common-support trimming, balanced-panel construction |
| Mouse Kidney Atlas / GSE228367 / GSE150338 | Expression reference data | Compartment tier rules, specificity thresholds, the flight-blind construction protocol, the frozen membership file (SHA-256 `ed64f0e0…`) |
| AI coding assistance | Implementation against written specifications | The estimands, guardrails, thresholds, claim gates, negative controls, kill criteria, and every scientific decision — recorded in `agents_instruction.md`, `docs/plan_changelog.md`, and `docs/owner_decisions.md` before implementation |

The pattern throughout: standard tools do the numerical work; the project defines the question, the unit of analysis, the null, the family, the gates, and the boundary.

---

### 16. Factual evidence for later writers

#### Technical independence

- The scientific question changed ten times across v1–v13; each change is a documented decision with a dated specification, a config, and a run directory. The current question was written by the author, not assigned.
- Every claim gate, kill criterion, and negative control in the repository was specified by the author before the corresponding run.
- The August reframe (`POST_V13_DIRECTION_DECISION_2026-08-11.md`) diagnoses the project's own structural error — dataset fixed, question floating — and redesigns around it.

#### Technical depth

- Exact enumeration of C(10,5)² = 63,504 balanced within-plex label assignments with per-gene null standardization, implemented as a chunked two-pass computation.
- Batched REML τ² estimation with modified Hartung–Knapp intervals recomputed inside 100,000 blocked whole-pipeline permutations.
- Peptide-level phosphoform forensics that identified co-modified peptides and tyrosine mis-indexing behind features labelled as canonical NCC T53 and SPAK S383.
- Detection of a perfect condition-to-reporter-tag-block alias from ISA metadata, followed by a quantitative bound on the linear positional component (pooled slope +0.0072 log2/channel step; predicted −0.036 vs observed −0.179/−0.157) and an explicit statement that a step-shaped effect remains unbounded.
- Seven-covariate strict same-tier matching with optimal unique assignment and common-support trimming.

#### Persistence and debugging

- The May 2026 remediation removed post-hoc focused permutation, replaced unsigned Stouffer aggregation as primary inference, moved all CV transforms inside folds, tightened the silent-shifter definition, and eliminated circular Procrustes anchor selection — each reducing the strength of an existing claim.
- The fold-safe classifier rerun (May 10) returned negative and ended the network premise; the result is documented as a negative rather than discarded.
- Grey60 was put through six gates; three failed; it was retired.
- The §3b same-day amendment: after writing a positive-headline direction document, the author read `compartment_context_meta_results.tsv` directly, found the frozen structural control at rank 4 of 49, and amended the document to say the podocyte framing might not survive.

#### Research judgment

- Retracted the project's own v11/v12 headline after Stage 0, and rebuilt v13 from scratch as a boundary report.
- Retired the gene-wise Stouffer matrix/ECM `p = 7e-4` result on the grounds that it treated correlated genes as inferential units.
- Refused to claim barrier failure despite a significant glomerular result, because astronaut literature reports *reduced* urinary albumin excretion in flight.
- Refused to frame the direction disagreement with a ~100-author consortium paper as a correction, after reading their Fig. 5 and Supplementary Data 3 directly and finding the claim was neither urine-only nor cross-species (K1).
- Declared the OSD-462 phospho claim blocked by design regardless of its p-value.
- Wrote a stop rule (2026-08-02) retiring further compartment mining, and a "stays retired" list (§9 of the direction document) enumerating seven abandoned directions.

#### Initiative

- Assembled an external evidence base spanning six OSDR missions, three single-cell atlases, two spatial references, two kinome atlases, LINCS/CMap, and human urine cohorts — none of which was part of the original single-dataset scope.
- Built a cross-mission meta-analytic estimator that, by the project's own forward-citation audit, does not exist in the published spaceflight kidney literature.
- Wrote `network_journey_retrospective.tex` — a dated trail of claims made, tested, and retracted by the same author — and sequenced it deliberately *after* the primary paper.

#### Collaboration and mentorship

- Single-author repository. One merged external PR (`copilot/fix-marker-validation-issue`, 2026-02-17) addressing marker validation and two-stage deconvolution, with code-review responses.
- A NASA PI is referenced as available for tissue access, suggestions, and publishing help; no PI-authored artifact is present.
- The identified validation path routes through the existing Siew consortium (Sarder's morphometry pipeline, Roufosse's pathology, Walker-Samuel's imaging) on sections already cut, rather than a new tissue request.

#### Tangible outputs

13 numbered manuscripts (v13 compiles to an 8-page PDF); a preregistration document; a poster; 81 timestamped run directories with hashed provenance manifests; 3 publication figures for the cross-mission analysis plus the v13 reporter-tag map and two v13 result figures; 16 frozen configurations; 225 passing tests; a frozen gene-set membership file with a published SHA-256; ~39 k lines of Python and ~8 k lines of R; 65 decision and audit documents.

---

### 17. Factual characterization for later use

1. Began the project from a self-identified gap rather than an assigned or derivative question: designed and proposed (ASGSR, 9 Dec 2025) an original study measuring co-expression network *rewiring* — regulatory reorganization invisible to differential expression — in the only mouse kidney dataset crossing age, mission arm, and flight in one factorial design, and named the target category ("silent shifters").
2. Built a cross-mission meta-analytic estimator for mouse spaceflight kidney RNA that computes one signed score per animal, one Hedges g per mission, REML random-effects pooling with modified Hartung–Knapp intervals, and family-wise error control over 100,000 blocked whole-pipeline label permutations — applied to five missions and 83 animals across four prespecified clinical renal programs and a 49-set kidney-compartment family.
3. Built an exact conditional permutation engine for isobaric-tag phosphoproteomics that enumerates all 63,504 balanced within-plex label assignments and standardizes each of 3,524 parent genes against its own null, preserving site count, missingness, and within-protein dependence.
4. Reconstructed OSD-462's assay provenance from ISA metadata and MS workbooks, establishing that condition is perfectly aliased with reporter-tag block in both plexes and that zero isolated, qualification-passing canonical NCC/SPAK phosphoforms exist — and retracted the project's own prior headline on that basis.
5. Built the RRRM-2 network-rewiring pipeline (deconvolution → residualization → shrinkage skeleton → LIONESS → edge regression → node2vec → Procrustes rewiring → permutation inference), then designed the leakage-safe cross-validation that showed network features do not outperform expression baselines, and retired the approach.
6. Constructed flight-blind kidney subtype and compartment references from GSE228367 raw 10x matrices, GSE150338 microdissection data, and the Mouse Kidney Atlas, frozen by SHA-256 before any flight-effect testing.
7. Designed a claim-gate architecture in which go/no-go criteria are frozen in YAML and the decision tier is emitted as a computed artifact — currently `neither` for the v13 phospho analysis and no-go for all four cross-mission clinical axes.
8. Identified a recurrent podocyte-associated bulk-kidney transcript program elevated in four of five terminal spaceflight missions (g = 0.689, mHK CI 0.042–1.336, maxT FWER = 0.0189, I² = 0%), and independently identified that a frozen broadly-expressed structural control ranks 4th of 49 in the same family — the specificity test that would resolve it is specified and not yet run.
9. Wrote 13 manuscript versions, of which v13 is a completed 8-page provenance-and-boundary report whose every reported number traces to a hash-manifested run directory.
10. Currently extending the cross-mission layer into a preprint targeted for December 2026 – January 2027, with two prespecified headline branches selected by one outstanding specificity test.

---

### 18. Canonical project fact sheet

**Project** — RRRM2_Kidney_Transcriptome

**Project type** — Computational research: statistical genomics, with substantial custom statistical-methods implementation, data-provenance forensics, and scientific writing. Not a software product; not an experimental or hardware project.

**Origin** — Not a reanalysis. Began 9 Dec 2025 from an ASGSR proposal predating the repository, testing an original hypothesis — that spaceflight-associated renal regulation includes co-expression network rewiring invisible to differential expression — on RRRM-2/OSD-771, chosen as the only mouse kidney dataset crossing age, mission arm, and flight in one factorial design. The target category, "silent shifters," was named by the project. Reanalysis framing enters only in July 2026, and covers the OSD-462 phospho work specifically.

**Original objective** — Quantify per-gene co-expression rewiring between flight and control, determine whether flight amplifies, dampens, reverses, or redirects the ordinary aging trajectory, and prioritize silent shifters as candidate drivers of distal-tubule remodeling. Retired after the project's own prespecified classifier validation returned negative.

**Current objective** — Determine which reported renal responses to spaceflight actually recur across independent mouse missions when the unit of analysis is one animal and one mission, and quantify what can be excluded for those that do not.

**Current state** — Three analysis workflows complete and locked (Stage-0 provenance audit, v13 exact phospho inference, cross-mission clinical axes); one retired with a documented negative result (network rewiring). One manuscript published-ready (v13, 8 pages, compiled). One specificity test (K0) outstanding, blocking a title decision on the next manuscript, which is blueprinted but undrafted. Last file activity 2026-08-11; last commit 2026-07-17.

**What currently exists** — `src/clinical_axes/` (cross-mission estimator, 2,274 LOC); `src/v13/` (exact permutation engine + reporting + compartment audit, 5,914 LOC); `src/multiomics/osd462_stage0.py` (assay forensics, 1,110 LOC); `src/subtype_reference/` (flight-blind references); `src/v11/` (9,595 LOC of superseded phospho analyses, tests still green); `src/networks/`, `src/statistics/`, `src/validation/`, `src/enrichment/`, `src/preprocessing/` (retired RNA pipeline, 39 k LOC total in `src/`); 16 frozen YAML configs; 225 passing tests; 81 run directories with SHA-256 provenance manifests; 13 manuscripts; 65 decision documents; 3 cross-mission figures.

**What is currently under implementation** — Nothing mid-edit. Frontier defined and paused: K0 (podocyte score adjusted for `broad_structural_scaffold_control__all`, plus reciprocal) and the podocyte cross-mission manuscript.

**Intended completed system** — A published mission-level reproducibility layer for spaceflight renal biology: frozen program definitions, eligibility gates, an animal→mission→meta estimator with FWER control, an adversarial suite, and a precisely specified validation experiment — reproducible from the repository by hash.

**Definition of "done"** — A preprint reporting, for four clinically anchored renal programs across five independent mouse missions, one mission-level effect estimate each with confidence and prediction intervals; the eligibility gates that determined cohort inclusion; one positive compartment-level result reported alongside the frozen structural control that nearly matches it; the explicit boundary that bulk RNA cannot separate cell representation from per-cell transcription; and a morphometry experiment specified precisely enough to execute. Reproducible: clone → `pytest` → re-run from frozen config → match hashes.

**Inputs** — OSD-771/GLDS-674 (n = 80, 57,278 genes, 2×2×4 factorial); OSD-102/-163/-253/-462/-513 bulk RNA-seq; OSD-462 two 15-plex TMTpro phospho/proteomics (20 mice); Mouse Kidney Atlas, Tabula Muris Senis, Chen atlas, GSE228367, GSE150338; GSE269622/GSE269719 spatial; Johnson 2023 + Yaron-Barir 2024 kinome atlases; LINCS/CMap; OSD-656 human urine.

**Core process** — Frozen YAML specification → label-blind eligibility and scoring → animal-level signed scores → mission-level Hedges g → REML/mHK meta-analysis (RNA) *or* exact enumeration of all balanced within-plex assignments with per-gene null standardization (phospho) → blocked/exact permutation with maxT or BH → adversarial sensitivity suite → machine-emitted claim gates → figures, reports, and a hashed provenance manifest.

**Outputs** — `claim_tier.tsv` / `claim_gates.tsv`; per-axis and per-set meta results with intervals, τ², I², prediction intervals, and FWER; permutation nulls; matched-panel nulls; leave-one-out tables; coverage and attrition audits; publication figures (PDF/PNG/SVG); `provenance_manifest.json`; decision documents; LaTeX manuscripts.

**Major components** — (1) cross-mission clinical-axis estimator; (2) exact phospho permutation engine; (3) Stage-0 assay-provenance auditor; (4) flight-blind reference builder; (5) adversarial/matching audit suite; (6) reporting and provenance layer; (7) retired RNA network-rewiring pipeline; (8) manuscript corpus.

**Key technologies and methods** — Hedges g; REML random effects with modified Hartung–Knapp; prediction intervals; blocked whole-pipeline label permutation with max-|T| FWER and BH; exact conditional permutation by complete enumeration; per-gene null standardization; competitive gene-set statistics; observability- and specificity-matched null panels with Hungarian assignment; Ledoit-Wolf shrinkage partial correlation; LIONESS; limma/edgeR; node2vec (PecanPy) with orthogonal Procrustes; WGCNA; MuSiC deconvolution; DESeq2 VST + SVA; preranked GSEA; KSEA; SHA-256 provenance manifesting.

**My major technical contributions** — Estimand design (unit of analysis, null construction, family definitions); the exact enumeration engine and its two-pass chunked implementation; the batched REML/mHK permutation machinery; the assay-provenance forensics that retracted the project's own headline; flight-blind reference construction; the claim-gate architecture and its frozen negative controls; the matched-null designs; the leakage-safe CV that produced a validated negative; the full manuscript corpus and decision record.

**Strongest demonstrated capabilities** — Exact conditional inference over a complete balanced label space; whole-pipeline permutation meta-analysis at 100 k draws with REML refit; detecting and quantifying a design confound (condition ↔ reporter-tag block) that invalidates an entire measurement layer; running a positive result through eleven independent adversarial checks and reporting where it weakens.

**Major current limitations** — Podocyte-vs-structural specificity unresolved (K0); OSD-462 condition non-identifiable from reporter-tag block; bulk RNA cannot separate composition from per-cell transcription; prediction interval crosses zero; barrier-core effect absorbed by the disjoint podocyte proxy (0.507 → 0.070); locks are retrospective; freeze history not verifiable from git; small n throughout (k = 5 missions, 5 mice per design cell).

**Major unfinished components** — K0 test; podocyte manuscript; repository verifiability commit; morphometry validation (external); one remaining forward-citation search.

**Validation performed** — 225 tests passing (executed 2026-08-25); exact enumeration; 100 k blocked permutations with FWER; 10 k observability-matched panels (p = 0.0062); strict same-tier matching (142 targets, 543 candidates, 7 covariates); leave-one-mission and leave-one-gene; three RNA preparations of the same animals; OSD-253 rerun control; OSD-163 mapping-rate residualization; 49-set frozen compartment family; SHA-256 provenance manifests; prior-art audit over 51 forward citations.

**Current development frontier** — K0 and the two-branch manuscript. Paused since 2026-08-11 pending owner authorization.

**Intended endpoint** — bioRxiv preprint December 2026, journal submission January 2027 (npj Microgravity or a nephrology venue); the retrospective published separately afterward; morphometry pursued as collaboration, not as a submission precondition.

**Most important next technical steps** — (1) Generalize `run_barrier_specificity_adjustment.py` to parameterize outcome and adjuster; run K0 and its reciprocal. (2) Draft the sections common to both branches (introduction, eligibility, methods, four-axis nulls, boundary) — they do not depend on K0. (3) Commit run directories and configs, un-ignore `latex_paper/`, tag the freeze. (4) Contact the PI regarding morphometry on existing sections.

**Tangible artifacts and results** — `latex_paper/manuscript_v13.pdf` (8 pp., compiled); `figures/clinical_renal_axes_cross_mission/` (3 figures); `figures/v13/osd462_reporter_tag_map.*`; `data/results/run_20260729_v13_continuous_phospho_exact_final/` (41 files, 74 MB, hash-manifested); `data/results/run_20260811_clinical_renal_axes_cross_mission/` (94 files); `data/results/run_20260728_osd462_stage0/`; `data/results/run_20260729_grey60_adversarial/`; frozen gene-set membership SHA-256 `ed64f0e20361d21ebc4d2483fce383f5f82e94bb7ec43b66156826c8eb86b945`; `latex_paper/network_journey_retrospective.pdf`; `docs/layerscore_design_preregistration_2026-07-19.pdf`.

**Useful quantitative context** — 39,443 LOC Python in `src/` + ~8,000 LOC R + 5,586 LOC tests (225 tests); 253 tracked files; 67 commits over 8 months; 81 run directories; 14 GB data; 16 frozen configs; 65 decision documents; 13 manuscript versions; 5 missions / 83 animals in the primary synthesis; 63,504 exact permutations; 100,000 blocked permutations; 8,021 phosphosites → 3,524 parent genes; 49-set compartment family.

---

### 19. Concise descriptions

#### One sentence

RRRM2_Kidney_Transcriptome began as an original investigation into whether spaceflight reorganizes kidney gene co-regulation in ways differential expression cannot see, and — after that premise failed its own validation and an assay-provenance audit invalidated the project's phosphoproteomic anchor — is now a mission-level reproducibility layer under development, built on an exact permutation engine for isobaric-tag phosphoproteomics and an animal-level cross-mission meta-analytic estimator, that determines which reported renal spaceflight effects recur across independent mouse missions and how large an effect can be excluded for those that do not.

#### Three sentences

The project set out in December 2025 to test an original hypothesis — that spaceflight-associated renal biology includes co-expression network rewiring invisible to differential expression — on the only mouse kidney dataset crossing age, mission arm, and flight in one design, and is now intended to become a published mission-level reproducibility layer for spaceflight renal biology: frozen program definitions, cohort eligibility gates, an estimator that yields one effect size per mission with confidence and prediction intervals, family-wise error control, and a specified validation experiment. What exists is the machinery and its application — an exact conditional permutation engine over all 63,504 balanced label assignments for OSD-462 phosphoproteomics, a cross-mission estimator applied to five missions and 83 animals across four clinical renal programs and a 49-set compartment family, a Stage-0 assay audit that established the OSD-462 flight contrast is non-identifiable from reporter-tag position, flight-blind reference construction, 225 passing tests, hashed provenance manifests, and thirteen manuscript versions of which v13 is a completed 8-page boundary report. What remains is one specificity test that decides whether the surviving positive result is a podocyte signal or the upper tail of a broad structural drift, the manuscript itself, a repository commit that makes the config freeze verifiable to reviewers, and glomerular morphometry that only an external group with tissue can perform.

#### Technical paragraph

RRRM2_Kidney_Transcriptome began as an original study of whether spaceflight reorganizes kidney gene co-regulation — building a pipeline from cell-type deconvolution through sample-specific co-expression networks, node2vec embeddings, and Procrustes-aligned rewiring to find genes whose network context shifts without changing expression. That premise was retired when the project's own leakage-safe cross-validation showed network features did not outperform expression baselines. The work now determines which reported renal responses to spaceflight recur when each mission contributes a single effect estimate. Three analysis layers are complete. A Stage-0 forensic audit reconstructed OSD-462's sample, reporter-channel, and phosphoform provenance from ISA metadata and MS workbooks, establishing that condition is perfectly aliased with reporter-tag block in both 15-plexes and that no isolated, qualification-passing canonical NCC or SPAK phosphoform exists — which retracted the project's own v11/v12 headline. A v13 inference engine then enumerated all 63,504 balanced within-plex label assignments over 8,021 phosphosites and 3,524 parent genes, standardizing each gene against its own null and emitting a machine-computed claim tier of `neither`. A cross-mission estimator computes animal-level signed scores, mission-level Hedges g, REML pooling with modified Hartung–Knapp intervals, and 100,000 blocked whole-pipeline permutations with max-|T| control; applied to five missions and 83 animals, it returned no-go on all four frozen clinical axes and one surviving positive — a high-specificity podocyte transcript program elevated in four of five missions (g = 0.689, FWER = 0.0189, I² = 0%). An earlier network-rewiring pipeline was built, audited, found not to outperform expression baselines, and retired. Active development is one specificity test — whether the podocyte result survives adjustment for a frozen broadly-expressed structural control that ranks 4th of 49 in the same family — followed by a preprint targeted for December 2026.

---

*Audit produced 2026-08-25 by direct repository inspection. Test suite executed during the audit (225 passed). All quantitative claims above were read from run outputs, configs, source, or git history rather than from README or planning prose; where a document and the artifacts disagree, the artifacts are reported.*

<a id="manuscript-v1-v12-cross-version-audit-2026-07-29"></a>

> **Source:** `docs/MANUSCRIPT_V1_V12_CROSS_VERSION_AUDIT_2026-07-29.md` · **Status:** reference audit

## Manuscript v1-v12 cross-version audit

**Date:** 2026-07-29  
**Scope:** `manuscript_draft.tex`, `manuscript_wgcna_pivot.tex`, and `manuscript_v2.tex` through `manuscript_v12.tex`, checked against the Stage 0 OSD-462 provenance audit and the locked exact v13 continuous-phosphoproteomic run.

### Executive conclusion

The repository does not contain a stronger, hidden DCT2/CNT result in an earlier manuscript. Before v11, “DCT” was a curated bulk-RNA transport score; it was not a subtype-resolved phosphorylation endpoint. V11 introduced the genuinely new question, but v12 promoted essentially the same thresholded, low-DCT1 enrichment result into a stronger headline while simultaneously documenting that the result was score-dependent and null in the adjusted parent-gene models.

The revision history is therefore a sequence of scientifically useful falsifications and rhetorical pivots, not twelve independent discoveries:

1. a cohort-confounded PPAR/sex claim;
2. a credible ISS-T-associated, preserved ECM/cell-migration RNA module;
3. an unstable age-rewiring hypothesis replaced by a matrix-high/DCT-low cross-cohort RNA direction;
4. an overcalled live-return reversal corrected to attenuation;
5. a multi-omic architecture built around an already published RR-10 NCC result;
6. a thresholded subtype-prior analysis promoted beyond what its inferential unit and score sensitivity supported.

The current repository boundary is stricter still. Stage 0 found no isolated, assay-qualified canonical NCC/SPAK phosphoform, and flight status is perfectly aliased with reporter-tag blocks. In the exact v13 run, the DCT2/CNT-transition set is non-evaluable because only 5 genes are phosphoproteomically observable (frozen minimum 8). ASDN has 16 observable genes and a positive competitive shift after canonical exclusions (empirical/maxT \(p=0.0291\)), but it fails the prespecified selectivity gate because a podocyte annotation has a larger statistic; no direct ASDN-versus-podocyte contrast was tested. The corrected machine-readable tier is therefore `neither`: the DCT2/CNT component remains explicitly non-evaluable, while the ASDN component fails. Neither a DCT2/CNT title nor an ASDN “beyond-axis” claim is permitted.

### Corpus identity and audit method

`latex_paper/main.tex` is an incomplete journal scaffold with placeholder text, not the first scientific manuscript. The substantive lineage begins with `latex_paper/manuscript_draft.tex`. For every revision, the title, abstract, declared primary endpoint, Methods estimand, Results, and Discussion claim were checked directly. The final disposition also uses:

- `docs/OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md`;
- `docs/V13_MANUSCRIPT_DECISION_MEMO_STAGE0_2026-07-29.md`;
- `data/results/run_20260729_v13_continuous_phospho_exact_final/claim_tier.tsv`;
- `data/results/run_20260729_v13_continuous_phospho_exact_final/claim_gates.tsv`;
- `data/results/run_20260729_v13_continuous_phospho_exact_final/set_level_permutation_inference.tsv`.

### Verified manuscript lineage

| Revision | Headline and visible primary endpoint | Inferential unit | What actually changed, and what is not defensible |
|---|---|---|---|
| **Original draft** | “Sex-dependent PPAR signaling…”; male OSD-513 PPAR enrichment, female OSD-102 null, and a comparison of LIONESS/network classification with expression. | Per-gene expression/edge statistics, gene-set enrichment, and mouse-held-out classification. | The sex claim is not identified: sex is confounded with mission, strain, duration, processing, and cohort, and no sex-by-flight interaction is estimated. Calling male \(q=0.079\) replication “strong” is inflated. The useful result is the negative method comparison: sample-specific network features did not outperform expression. |
| **WGCNA pivot** | “Mission-arm-dependent activation of a preserved ECM/cell-migration module…”; grey60/ME17 becomes the main result. | Module eigengene per mouse under the factorial model; GC-reference network preservation; per-animal external module scores. | This is the strongest distinct positive result in the early manuscripts: a 48-gene ECM/cell-migration module shifts in ISS-T young (\(q=6.1\times10^{-5}\)) and old (\(q=0.0108\)), not LAR; ECM enrichment OR 29.8, \(q=0.0138\); GC-reference preservation \(Z_{\rm summary}=20.6\). “Activation” should be “eigengene shift,” and ISS-T is entangled with recovery/dissection context. External corrected support occurs only in OSD-513, not universally. |
| **v2** | “ISS-T-specific activity shifts…”; expands WGCNA, LIONESS, node2vec, direct differential correlation, hubs, and external projections. | Same mouse-level eigengene analysis plus gene/edge/network summaries. | Correctly changes the interpretation from topology rewiring to an activity shift in a preserved module. It then overextends hub membership into TLR4/TGF-\(\beta\) mechanism and overreads a single \(n=10\) LAR-young classifier comparison. No new endpoint improves on grey60. |
| **v3** | “ISS-T-aligned extracellular-matrix and tubular-transport remodeling…”; abandons age rewiring for cross-cohort pathway-vector recurrence. | Nine curated pathway-effect dimensions; cosine between cohort contrast vectors; bootstrap resampling of the external cohort while holding RRRM-2 fixed. | The rejection of the unstable age-rewiring vector is scientifically important. The ISS-T/OSD-513 cosine of 0.641 is driven mainly by matrix/fibrosis, with a smaller DCT component. The bootstrap omits RRRM-2 reference uncertainty, the dimensions are correlated and curated, and “recurrence” is stronger than the design warrants. |
| **v4** | “ISS-T, but not LAR, aligns…”; adds a matrix-high/DCT-low sample score and mechanism axes. | Contrast-vector cosine plus a per-mouse derived state score. | The manuscript explicitly reports an OSD-513 fixed-reference label-permutation \(p=0.127\) yet calls the alignment claimable. Worse, the state axis is selected from pathways concordant in RRRM-2 and OSD-513 and then tested back in those animals; its later q-values are not independent validation. Correlations with constituent mechanism scores are partly part-whole correlations. |
| **v5** | “Terminal-flight and live-return…diverge…”; promotes young-LAR reversal and three mechanism programs. | Low-dimensional state/mechanism/module vectors, cosines, and per-mouse component scores. | The young-LAR cosine near \(-0.993\) is unstable because the LAR effect magnitude is near zero, and many hand-defined axes expand analytic flexibility. This is the clearest example of a directional statistic being mistaken for evidence of a resolved biological response. |
| **v6** | “Cross-cohort contrast vectors identify…”; revises reversal to attenuation/divergence and removes a redundant derived component from vector geometry. | Same vector and mouse-score units, with a cleaner estimand. | This is a healthy correction: pooled LAR is near zero; young-LAR \(p=0.361,\ q=0.542\), and its vector interval crosses zero. Mechanism divergence remains exploratory. The OSD-513 “recurrence” and outcome-trained state score remain statistically weak. |
| **v7** | “Cross-cohort transcriptomics and OSD-462 multi-omics refine…”; recurrent RNA, discordant/flat protein, and decreased NCC/SPAK phosphosite features. | Cohort-level RNA pathway vector; gene/set-level protein summaries; phosphosite-row OLS with plex covariate. | This introduces the multi-omic architecture, not a new biological endpoint: the NCC phenotype was already reported from RR-10. The version treats integer-position features as regulatory sites and calls OSD-462 independent even though it is the same biological experiment. Stage 0 later invalidates the isolated canonical-site interpretation. |
| **v8** | “A matrix-high/DCT-low direction…aligns with the published Cosmic Kidney Disease NCC phenotype”; explicitly presents a reproducibility rather than discovery paper. | Same RNA, protein, and phosphosite units, organized around four internally declared hypotheses. | The four decisions are a valuable audit record: ECM RNA-to-protein concordance falsified; DCT RNA-to-protein concordance falsified/total NCC flat; phospho-axis supported under the then-used feature mapping; network-candidate translation falsified. “Orthogonal” or “independent reproduction” is nevertheless wrong because the same OSD-462 measurements and same RR-10 animals underlie the analysis. The declaration is manuscript prose, not independently verified preregistration. |
| **v9** | “A recurrent transcriptomic context for distal tubule transporter suppression…”; treats NCC as a positive-control anchor. | Same multi-omic units, with emphasis on context mapping and null boundaries. | This is the best-calibrated pre-subtype framing: the contribution is RNA context, not rediscovery of NCC. It is still undermined retrospectively by Stage 0 residue/provenance findings and cannot serve as a fallback biological paper. |
| **v10** | “Cross-omic decoupling…”; adds matched-animal correlations, composition scores, KSEA, and regulator activity. | Animal-level correlations (\(n=20\)); phosphosite/substrate rows; bulk-RNA compartment scores. | Near-zero RNA/protein agreement is evidence of little detected concordance, not biological “decoupling.” The striking endothelial-phospho correlation is mainly flight/control separation; within-group correlations are weak. The intended non-regulatory phosphosite control correlates at least as strongly in some analyses. KSEA reuses the same phosphosite effects and is neither independent nor orthogonal; kinase-specific causal language is unsupported. |
| **v11** | “Layer-resolved…implicate distal-nephron phosphoregulatory suppression”; first asks whether suppressed sites map to DCT subtype extremes. | Primary Fisher test treats nominally suppressed phosphosite rows as observations; parent-gene Fisher/logistic/bootstrap/matched permutation are sensitivities. | This is the first genuinely new question, but the primary unit is wrong for the headline. “DCT2-leaning” means low DCT1-minus-DCT2 mean expression, not positive DCT2 specificity or cell of origin. The DCT2 matched permutation is already present (\(p\approx0.017\) under the abundance score), while the joint adjusted logistic result is not significant (\(q\approx0.104\)). |
| **v12** | “Spaceflight suppresses distal-nephron phosphoregulation beyond the canonical NCC/DCT1 axis”; the v11 subtype result becomes the title, abstract, model, and conclusion. | Same nominal-\(p<0.05\) site-row Fisher endpoint remains visually primary; gene-level and threshold-free methods remain secondary. | This is mainly a claim-level revision, not a new analysis stage. The added score ladder weakens the claim: DCT2-leaning OR 1.77 by abundance difference, 1.85 detection-aware, 1.33 specificity, and 1.00 under rank averaging; specificity-matched permutation \(p=0.062\); adjusted parent-gene logistic models are null for every score. The title asserts robustness that the Results refute. |

### What is scientifically useful but missing or demoted in v12?

There is no hidden direct DCT2/CNT evidence. There are, however, useful results and audit boundaries:

1. **Grey60 is the strongest earlier positive result.** It is a compact, preserved ECM/cell-migration RNA module with an ISS-T-associated eigengene shift and coherent hubs. It is absent from the v11-v12 main story. It could support a separate, narrowly framed transcriptomic paper, provided “ISS-T-associated” replaces “flight-activated” and the collection/recovery confounding and limited external recurrence are central.
2. **The network-negative result is unusually clean.** LIONESS/node2vec and direct differential-correlation features did not consistently outperform expression or translate into protein/phosphoprotein hits. This is useful methodological evidence, but not a kidney mechanism.
3. **The rejected age and LAR claims are valuable falsifications.** Age-rewiring vectors were unstable, and the live-return reversal dissolved when effect magnitude and uncertainty were examined. These should remain in provenance or a supplement, not be revived.
4. **The matrix/ECM RNA direction is more reproducible than the DCT RNA direction.** V12 itself ultimately reports five-cohort matrix recurrence \(p=7.0\times10^{-4}\), whereas DCT/NCC-WNK is heterogeneous and non-significant (\(p=0.19,\ I^2\approx73\%\)). It can motivate the tissue context, but it cannot validate phosphorylation or DCT2/CNT attribution.
5. **The v8 four-hypothesis record is worth preserving.** Its three falsifications prevent the story from silently drifting back toward protein abundance, network candidates, or universal cross-omic propagation. The historical “phospho-axis supported” decision must now be annotated as superseded by Stage 0 rather than presented as validated.

### Current v13 boundary

Stage 0 resolves several ambiguities that v7-v12 did not:

- the detailed protocol supports **TMTpro** labeling, while a legacy repository field says iTRAQ; the correct wording is “TMTpro isobaric-tag proteomics/phosphoproteomics, with a disclosed legacy metadata inconsistency”;
- the workbooks contain 30 wild-type samples across two plexes (baseline, flight, and ground), while the primary comparison uses 10 flight versus 10 ground samples; the p21-null arm is not part of this workbook contrast;
- reporter-tag blocks and flight status are perfectly aliased in both plexes, with no label swap, so label permutation cannot separate a biological flight effect from a tag-block effect;
- the NCC T53-indexed feature is a T53/Y65 co-modified peptide, and the SPAK S383-indexed feature is an S382/S383 co-modified peptide;
- no isolated canonical NCC T53/T58/S71 or SPAK T243/S383 feature passed the frozen assay-qualification rule.

The exact v13 run replaces nominal-site selection with 8,021 label-blind phosphosite features, 3,524 fixed-null-eligible parent genes, one continuous score per gene, and all 63,504 within-plex label assignments. Its decision is:

| Frozen primary set | Exact outcome | Interpretation |
|---|---|---|
| DCT2/CNT transition | 5 observable genes; minimum is 8; gate `non_evaluable`. | The dataset cannot adjudicate the declared DCT2/CNT hypothesis. This is not evidence for a null and cannot support a subtype title. |
| ASDN | 16 observable genes; positive competitive statistic 0.718; maxT \(p=0.0291\); leave-one-gene-out and declared direction sensitivities pass. | There is an ASDN-associated shift, but it fails the prespecified selectivity criterion. The podocyte comparator has a larger statistic (1.112; empirical \(p=2.36\times10^{-4}\), comparator BH \(q=0.00213\)); fibroblast is also enriched (statistic 0.707; \(p=0.00375,\ q=0.0169\)). No direct ASDN-versus-podocyte contrast was tested. The ASDN claim gate therefore fails. These are parent-protein annotations in whole kidney, not cell localization. |
| Overall tier | `neither`; DCT2 component `non_evaluable`; ASDN component `fail`; DCT2 title false; ASDN-beyond-axis claim false. | A biological late-distal subtype paper is a no-go under the frozen decision rule. The valid output is a provenance/methods/null-boundary report, or no manuscript from this endpoint. |

### Branch disposition for the v13 outcome

Here, **Keep** means main text of a provenance/methods or null-boundary report—not permission to write a DCT2/CNT biological paper.

| Branch | Disposition | Reason |
|---|---|---|
| Exact sample/plex/tag map, TMTpro/legacy-iTRAQ reconciliation, residue and phosphoform audit | **Keep** | This is the most publication-grade new work and defines what the assay can and cannot identify. |
| Continuous one-gene-one-score, exact within-plex permutation framework and frozen claim gates | **Keep** | It fixes the primary statistical-unit and nominal-threshold problems and reports the non-evaluable outcome transparently. |
| Whole-kidney compartment comparison | **Keep** | It makes ASDN fail the prespecified late-distal selectivity criterion; no direct ASDN-versus-comparator contrast was tested. Describe annotations, not cell-of-origin effects. |
| ASDN positive but non-selective shift | **Context** | Numerically real under the declared set test, but it fails the comparator gate and cannot carry title, abstract, or conclusion. |
| Flat total NCC abundance | **Context** | Permits only “no detected whole-kidney abundance decrease”; it does not establish activation state or exclude altered turnover/degradation. |
| Matrix-high/ECM RNA recurrence | **Context** | A short motivation paragraph or separate RNA paper; not validation of phosphosite biology. |
| Grey60 preserved ECM/cell-migration module | **Supplement / separate-paper candidate** | Coherent and distinct, but unrelated to the frozen late-distal endpoint and limited by arm/collection context. |
| Network methods fail to beat expression; network candidates fail multi-omic translation | **Supplement** | Useful negative method result and audit trail, not mechanism. |
| V8 four-hypothesis decision record | **Supplement** | Preserves falsifications; the old H3 decision must be marked superseded by Stage 0. |
| KSEA/WNK motif compatibility | **Supplement at most** | Same underlying phosphosite data, overlapping motif assignments, no kinase-specific in-vivo causality, no independence. |
| Composition M0-M5 ladders and matched-animal correlations | **Supplement at most** | Small \(n\), collinearity, post-treatment covariates, reselected sets, and pooled group separation prevent causal or localization claims. |
| PPAR sex dimorphism; TLR4 dependence; LAR reversal; age mimicry; clock-DCT/S1P subdivisions | **Retire** | Confounded, unstable, post-hoc, or explicitly falsified by later revisions. |
| Canonical NCC/SPAK regulatory dephosphorylation as an OSD-462 MS result | **Retire** | Stage 0 found only co-modified features and no isolated assay-qualified canonical phosphoform. Prior antibody work on the same RR-10 material is context, not independent replication. |
| V11-v12 nominal-\(p<0.05\) low-DCT1 Fisher analysis and “beyond NCC/DCT1” title | **Retire** | Superseded by the continuous exact analysis; wrong primary unit, indirect subtype definition, score dependence, and no passing v13 claim tier. |
| Human urine, low-K, IRI spatial spots, dDAVP, CMap, aging, live return, exhaustive pathway/network branches | **Retire from main; archive as compendium if desired** | None repairs subtype attribution, assay aliasing, or phosphoform identity. Several add pseudoreplication or remote biological analogies. |

### Prose and document-form evolution

The AI-like quality is not merely vocabulary. From v4 onward, the manuscripts increasingly embed an audit memo inside the paper: each result is followed by a qualification, a defense of why the qualification does not erase it, a narrowed restatement, and a future experiment. V7-v12 add executive summaries, claim hierarchies, roadmap figures, extensive “supported claim” language, and repeated epistemic verdicts in the abstract, Results, Discussion, captions, and conclusion. The same few contrasts—RNA as context, phosphorylation as the informative layer, DCT2 as modest but robust—are restated until the caveat-management becomes more visible than the evidence.

V12 is the sharpest example: the abstract attempts to announce the extension, litigate four scoring systems and several null models, and preserve the extension anyway. A journal rewrite should not edit that architecture sentence by sentence. It should be rebuilt from the permitted endpoint outward: one result per Results sentence; interpretation in Discussion; no table of contents or executive summary; no “claim adjudication” slogans; short captions; and only analyses that change the conclusion.

### Final judgment

The strongest genuinely distinct, earlier repository result is grey60, not DCT2/CNT. The latest exact phosphoproteomic result is broader compartment-associated suppression with a suggestive but non-selective ASDN component, not a distal-nephron-specific extension. The established NCC biology remains important literature context, but this MS reanalysis cannot make it the new result or even use it as a secure isolated-site fallback.

Accordingly, the revision history supports one of two honest products:

1. a compact provenance/methods/null-boundary report centered on assay identifiability, reporter-tag aliasing, exact continuous inference, and the failed/non-evaluable subtype gates; or
2. a separate RNA manuscript centered on the ISS-T-associated preserved ECM module and matrix remodeling, with the DCT/NCC RNA direction explicitly treated as heterogeneous context.

It does not currently support a v13 biological paper claiming suppression beyond NCC/DCT1 into DCT2/CNT or the ASDN.

---

# Part: July 2026 decision record (v13, Grey60, publication strategy)

<a id="state-of-play-2026-07-29"></a>

> **Source:** `docs/STATE_OF_PLAY_2026-07-29.md` · **Status:** historical snapshot

## State of play — 2026-07-29

One page. What's established, what's closed, what's still open. No
recommendations, no next steps. This exists so the record isn't only in
someone's head.

---

### Established (defensible with numbers)

**OSD-771 stromal/ECM score.** Pooled ISS-terminal effect 1.369 (young 1.714,
old 1.023), animal-bootstrap 95% CI 0.956–1.760. All 48 gene-wise contrasts
positive, exact sign-test p = 3.55e-15, no gene above 3.05% of the contrast, all
leave-one-gene and leave-one-mouse effects positive. 89.0% retained after
technical and composition adjustment; 82.3% retained after independent
endothelial/fibroblast adjustment. Scope: OSD-771, ISS-terminal arm, entangled
with collection context (baseline-vs-vivarium g = 0.563).

**Cross-cohort asymmetry.** Matrix/ECM signed Stouffer p = 7.03e-4 (median
I² = 63.8%); DCT/NCC-WNK p = 0.187 (median I² = 73.3%, unstable leave-one-out
sign). The matrix program recurs across cohorts; the transport program does not.

**OSD-462 design.** Condition perfectly aliased with reporter-tag block in both
plexes, no cross-plex swap (baseline 126–128C, flight 129N–131N, ground
131C–133C). Verified directly from ISA metadata.

**OSD-462 phosphoform identity.** Positions 65/68 are tyrosines; the T53- and
S383-indexed features come from co-modified peptides; zero isolated,
qualification-passing canonical NCC/SPAK phosphoforms.

**OSD-462 intensity gradient.** Gene-level suppression Z correlates with median
phosphopeptide signal at Spearman −0.633 (official-scaled) versus −0.143
(summed S/N). Lowest signal decile mean Z = +2.36, highest = −1.09.

**OSD-462 preparation dependence.** Same 20 animals: g = −0.09 (UPX), +0.98
(polyA), −1.16 (total RNA).

**OSD-462 reporter-position effect is small.** Within each block the five
channels hold five exchangeable animals, so a within-block trend is free of
biological confounding. Across all six block × plex estimates (~14–15k sites
each) no slope is significant: p = 0.080, 0.085, 0.615, 0.754, 0.654, 0.835.
Pooled slope +0.0072 log2 per channel step. Extrapolated across the five steps
between the flight and ground block centres this predicts −0.036 log2, against
an observed flight-minus-ground difference of −0.179 (plex 1) and −0.157
(plex 2) — roughly 20–23%, and not distinguishable from zero. The observed
contrast is 4–5× larger than a linear positional trend can produce.

Two caveats. A *step-shaped* tag effect at block boundaries would be invisible
to a within-block slope, so the aliasing is bounded, not resolved. And within a
block, position is confounded with animal identity (channels were filled in
animal-ID order), so the estimate is "position plus any animal-ID-ordered
nuisance." It remains the best available bound.
Run: `data/results/run_20260729_osd462_reporter_position/`.

**The flight-block dip is phospho-specific.** The protein workbook measures the
same animals in the same channel layout without Fe-NTA enrichment, so a
handling, loading or reporter-chemistry effect upstream of the phospho/protein
split should appear in both layers.

| Layer | Plex | n | Flight − ground (log2) | Fraction of features negative |
|---|---:|---:|---:|---:|
| Phospho | 1 | 14,959 | −0.179 | 85.6% |
| Phospho | 2 | 14,133 | −0.157 | 81.0% |
| Protein | 1 | 7,427 | −0.021 | 57.3% |
| Protein | 2 | 7,321 | −0.002 | 53.2% |

Paired within parent protein across 3,869 proteins quantified in both layers:
mean phospho-minus-protein difference −0.145 log2, bootstrap 95% CI
[−0.151, −0.140]; 3,356 of 3,869 proteins more negative at the phospho layer
(86.7%), exact sign test p < 1e-300.

The block profile is also non-monotone in both plexes — baseline high, flight
low, ground high — which is not the shape a positional drift produces.

What this excludes: shared upstream handling or loading, and reporter-position
chemistry (isotopic impurity does not care whether a peptide is
phosphorylated). What it does **not** exclude: anything specific to the phospho
arm downstream of the split — Fe-NTA enrichment efficiency, the separate
phospho labelling reaction (tc882-883 versus tc884-885), or phosphopeptide
loading. Condition remains aliased with tag block in both layers, so this is
still a flight-associated contrast, not a causal one.

Also note the effect is highly uniform (>80% of features in one direction),
which is equally consistent with a global technical shift in the phospho arm
and with a genuinely global biological one. The published Cosmic Kidney
observation of several thousand altered phosphosites and a general phosphatase
increase is the biological version of the same pattern.
Run: `data/results/run_20260729_osd462_layer_block_shift/`.

**ccRCC coordination boundary.** Glycolysis coordination transition robust at
patient level (7/7, exact p = 0.008); PT-identity coordination not (1/7,
p = 0.19). PT-identity loss prognostic as a bulk expression module (HR 0.64),
surviving adjustment for FBP1 and HIF/glycolysis. Per-patient network-
coordination score adds no prognostic value over mean expression.

### Closed

- **DCT2/CNT extension.** Non-evaluable at the frozen coverage gate (5 of 27
  observable) and negative in direction in every profile (−1.04 to −1.17).
- **ASDN extension.** Statistic 0.718, exact p = 0.0291 unadjusted, but
  p = 0.263 against an intensity-matched null. Fails selectivity.
- **Canonical NCC/SPAK dephosphorylation as an OSD-462 MS result.** No isolated
  qualified phosphoform. Prior antibody work on the same RR-10 animals is
  context, not replication.
- **Grey60 as a recurrent module.** 0/27 flight-blind reconstructions, Jaccard
  0.022, projected p = 0.831; terminal meta g = 0.163 (−0.658 to 0.984). The
  Zsummary ≈ 20.6 belongs to a 439-gene GC-only module, not compact Grey60
  (Z ≈ 7.8).
- **Spaceflight kidney ECM/TGF-β remodeling as a novel claim.** Published
  March 2025, da Silveira et al., npj Microgravity, doi:10.1038/s41526-025-00465-0.
- **Network features derived from X.** Capped by the DPI argument; empirically
  failed to beat expression under leave-one-cohort-out evaluation.
- **v12 and v13 as biology manuscripts.**

### Prior art that closed off proposed methods work

- Equivalence + differential testing for expanded analyte classification:
  QuEStVar (2024).
- Disattenuation of cross-layer correlation: Franks 2017, Upadhya & Ryan 2022.
- Power versus gene-set purity: pathway power analysis (2012).
- Curated versus data-derived signatures: BMC Bioinformatics (2020).
- Fit-and-test-on-same-data invalidity: the selective-inference and data-thinning
  literature.
- TMT reporter interference and design remedies: Brenes 2019, optTMT 2026.

### Open

- The paired small-n / large-n demonstration across RRRM-2 and TCGA KIRC. Both
  halves exist; nothing joins them.
- The silent-shifter construct — rewiring plus positive expression equivalence —
  which is the one network statistic not covered by Proposition 4.
- The within-block reporter-position diagnostic. Days of work, not done.
- OSDR design/detectability audit. Not started.
- `email_to_casaletto_draft.md`, dated 2026-06-19, unsent and now out of date.

### Provenance gap

`latex_paper/*` is gitignored except manuscript_v11, and the July run
directories are untracked. Freezing claims cannot currently be verified from
repository history.

<a id="v13-independent-review-and-path-forward-2026-07-29"></a>

> **Source:** `docs/V13_INDEPENDENT_REVIEW_AND_PATH_FORWARD_2026-07-29.md` · **Status:** historical

## Independent review of the v13 reanalysis, and what to do with this project

**Date:** 2026-07-29
**Scope:** review of `V13_FINAL_REANALYSIS_AND_MANUSCRIPT_DECISION_2026-07-29.md`,
`V13_MANUSCRIPT_DECISION_MEMO_STAGE0_2026-07-29.md`,
`MANUSCRIPT_V1_V12_CROSS_VERSION_AUDIT_2026-07-29.md`, the Stage 0 provenance
audit, and `run_20260729_v13_continuous_phospho_exact_final/`.
**New analysis produced by this review:**
`scripts/v13/intensity_confound_audit.py` →
`data/results/run_20260729_v13_intensity_confound_audit/`.

---

### 1. Bottom line

The v13 work is correct, and its conclusion holds. I re-derived the load-bearing
numbers from the emitted artefacts and re-read the raw ISA metadata by hand. The
late-distal branch is closed.

One correction, in the direction of *less* support rather than more: the ASDN
result that v13 reports as "positive but non-selective" does not survive a
control that was not run. Gene-level suppression scores are strongly
intensity-dependent (Spearman −0.63 against median phosphopeptide signal). When
gene sets are tested against an intensity-matched competitive null, ASDN's
statistic loses most of its magnitude and its significance
(**p = 0.263** in the primary profile, versus 0.029 unmatched). ASDN should be
reported as *not distinguishable from intensity-matched background*, not as a
positive-but-unselective shift.

Two further points the v13 documents leave implicit:

- The DCT2/CNT set is not merely under-covered; its five observable genes point
  **against** the hypothesis in every quantification profile (statistic −1.04 to
  −1.17). "Non-evaluable" is the right formal verdict against the frozen n ≥ 8
  gate, but the observed direction should be stated so no one revisits it hoping
  for a hidden positive.
- The only annotation that survives both intensity matching and the choice of
  quantification column is **podocyte**. This is not a new finding to chase —
  see §4 — but it is the honest description of what is left in the phospho
  layer.

The project's problem was never statistical technique. It is that the OSD-462
phosphoproteomics cannot yield an identifiable biological claim, for two reasons
that no reanalysis can repair, and the descriptive claim it *can* yield has
already been published on the same animals. §5 covers this. §6 gives three
products that are real.

---

### 2. What I verified

| Claim in the v13 documents | Status | How |
|---|---|---|
| Condition perfectly aliased with reporter-tag block; no cross-plex swap | **Verified independently** | Read `a_OSD-462_phosphoprotein-profiling_mass-spectrometry_Orbitrap Eclipse.txt` directly. All 30 rows: baseline → 126, 127N, 127C, 128N, 128C; flight → 129N, 129C, 130N, 130C, 131N; ground → 131C, 132N, 132C, 133N, 133C. Identical map in plex 1 and plex 2. |
| 30 WT female samples, two 15-plexes, 5/5/5 per plex, primary contrast 10 flight vs 10 ground, no p21-null arm in the MS workbooks | **Verified** | Same file; sample names `RR10_KDN_WT_{BSL,FLT,GC}_*`. |
| NCC positions 65/68 are tyrosines, not canonical regulatory residues; T53 and S383 rows come from co-modified peptides; zero isolated qualified canonical phosphoforms | **Consistent and internally documented** | Stage 0 emits peptide sequence, accession, AScore, redundancy and reporter completeness per row. Mouse NCC T53/T58/S71 and SPAK T243/S383 are the correct canonical references. |
| DCT2/CNT 5 of 27 observable; ASDN 16 observable, statistic 0.718, exact p = 0.0291; podocyte 1.112, BH q = 0.0021; fibroblast 0.707, q = 0.0169 | **Verified** | `reporting/primary_compartment_enrichment.tsv`, `set_level_permutation_inference.tsv`. |
| All 63,504 balanced within-plex assignments enumerated | **Verified** | `n_null_valid = 63504` throughout. |
| No hidden stronger DCT2/CNT result in v1–v12 | **Agreed** | The cross-version audit is accurate and unusually candid; v11 introduced the question and v12 only promoted the same thresholded result. |

The provenance discipline here is good — frozen gene sets are copied into the
run directory, gates are machine-readable, the coverage threshold was not
relaxed when DCT2/CNT came in under it. That last point matters: it is the
single strongest piece of evidence that this run was not steered toward a
desired answer.

---

### 3. The intensity confound (new)

#### What the v13 pipeline controls, and what it does not

Each parent gene is standardised against its own balanced-label null, which
correctly removes gene-specific *variance* differences arising from site count
and missingness. It does not remove a systematic *shift* in the observed
effects that tracks phosphopeptide signal, because the permutation null is
centred at zero for every gene by construction.

That shift is large:

| Signal decile (primary profile) | Mean median log2 signal | Mean gene Z |
|---:|---:|---:|
| 1 (lowest) | 2.504 | **+2.36** |
| 5 | 2.705 | +0.13 |
| 10 (highest) | 2.772 | **−1.09** |

Spearman(gene Z, median signal) = **−0.633** over 3,524 eligible genes. The
gradient spans ~3.4 Z units — roughly three times the largest compartment
statistic in the paper. Any gene set weighted toward low-signal phosphoproteins
will show apparent "suppression" for purely technical reasons.

#### Re-testing every frozen set against an intensity-matched null

Competitive statistic recomputed exactly as in v13, but with the gene-label
null drawn within 20 strata of median phosphopeptide signal (20,000
permutations; primary canonical-axis exclusion applied):

| Gene set | n | Statistic | Intensity-matched p — primary | S/N-sum centred | Scaled uncentred |
|---|---:|---:|---:|---:|---:|
| Podocyte | 44 | +1.11 | **0.0054** | **0.00005** | **0.0148** |
| Fibroblast | 34 | +0.71 | **0.0041** | **0.0032** | 0.277 |
| Immune | 20 | +0.71 | **0.0163** | **0.0193** | 0.591 |
| **ASDN** | 16 | +0.72 | **0.263** | 0.035 | 0.576 |
| Thick ascending limb | 16 | +0.59 | 0.621 | 0.087 | 0.402 |
| DCT1 | 9 | +0.19 | 0.126 | 0.464 | 0.185 |
| Endothelial | 35 | +0.35 | 0.441 | 0.101 | 0.943 |
| Principal cell | 34 | +0.07 | 0.926 | 0.321 | 0.967 |
| Proximal tubule | 60 | −0.32 | 0.995 | 0.718 | 0.995 |
| Intercalated cell | 32 | −0.43 | 0.997 | 0.856 | 0.994 |
| **DCT2/CNT transition** | 5 | **−1.12** | 0.981 | 0.900 | 0.995 |

Three consequences.

1. **ASDN fails a control it should have passed.** 71 % of its statistic in the
   primary profile is attributable to intensity composition, and it is
   significant in only one of three quantification profiles. The v13
   observability-matched test (p = 0.247) was pointing at exactly this but was
   filed as a secondary; it should be primary. The permitted-claim sentence in
   the final memo ("parent proteins in the predefined ASDN set had higher
   standardised phosphosite-suppression scores than the remaining observable
   proteins") is not supportable once intensity is matched, and should be
   struck or explicitly conditioned.
2. **The normalisation profiles do not agree as much as the memo implies.** The
   intensity–Z correlation is −0.633 under official-scaled values but −0.143
   under summed signal-to-noise; the uncentred profile eliminates fibroblast,
   immune and ASDN entirely. Calling this a "provenance/normalization
   sensitivity" understates it: the site-level effect estimates are
   substantially determined by the quantification column chosen.
3. **Podocyte is the only survivor** across all three profiles under intensity
   matching. Note what the podocyte marker set contains — Synpo, Magi2, Iqgap2,
   Myo1e, Parva, Nck2, Pak1, Ablim3, Arhgef18, Tmod3, Mtss1, Plekhh2 — an
   almost purely cytoskeletal/adhesion, phosphorylation-dense set, alongside a
   fibroblast set that is similarly contractile (Acta2, Myl9, Tagln, Cnn1,
   Myh11, Tpm2). The proximal-tubule set, at the opposite end, is metabolic
   enzymes and solute carriers. The compartment axis is plausibly a
   protein-class axis.

#### One methodological note on set construction

The frozen DCT2/CNT-transition set is Anxa11, Cdh16, Cdo1, Gata3, Hif1a, Hoxd4,
Hoxd9, Pax2, Peli2, Phactr1, Tbx2, Tbck, Trpv4, Slc2a9 and several
`Gm`/`Rik` transcripts — developmental transcription factors and low-expression
genes. The biologically canonical late-distal markers (Trpv5, Calb1, S100g,
Scnn1b/g) were partitioned into ASDN. So the DCT2/CNT non-evaluability is partly
a consequence of non-overlapping set design plus n = 3 pseudobulk, not purely of
phosphoproteomic coverage. This does not change the verdict — a better set would
still be sparsely observed — but it should be recorded, because a reviewer or
collaborator will ask whether the set was a fair test of the hypothesis.

---

### 4. Do not chase podocyte

The temptation is obvious: podocyte survives everything, spaceflight glomerular
change is topical, there is a figure already. Resist it, for three reasons.

1. It is still inside the tag-aliased contrast. Nothing about a podocyte
   annotation makes the flight coefficient causally interpretable.
2. It is annotation, not localisation — the same objection that killed DCT2/CNT
   applies verbatim.
3. It is very likely pre-empted and probably not even a compartment effect. The
   Cosmic Kidney Disease study already reported, from this material, "several
   thousand significantly altered phosphosites, suggesting a general increase in
   phosphatase and decrease in kinase activities." A broad downward phospho
   shift concentrated on cytoskeletal/adhesion scaffolds is a refinement of a
   published observation, not a discovery.

Chasing it would be the thirteenth instance of the pattern in §7.

---

### 5. Why there is no v14

Two identifiability failures, neither fixable by analysis:

- **Design.** Flight occupies reporter channels 129N–131N and ground occupies
  131C–133C in both plexes, with no label swap. Isobaric-tag isotope impurity
  and interference are systematically structured by channel position, so the
  flight coefficient and a tag-block effect are the same parameter. Plex
  covariates, median centring, and label permutation all leave it intact —
  permutation preserves the dependence structure but cannot reconstruct a
  randomisation that never happened.
- **Attribution.** Whole-kidney phosphoproteomics identifies a phosphosite's
  parent protein. No annotation, atlas, or specificity score converts that into
  a cell of origin. Every subtype claim from this assay is a claim about gene
  annotations, permanently.

And a third, external:

- **Pre-emption.** NCC dephosphorylation in RR-10 was published with antibody
  validation, and the global phosphosite shift was published too — both from the
  same animals ([Nat Commun 2024](https://www.nature.com/articles/s41467-024-49212-1);
  [Clin Kidney J 2024](https://academic.oup.com/ckj/article/17/12/sfae329/7849774)).
  The fallback position is occupied.

Your "F = ma" objection is correct, and it cuts the way you didn't want it to.
A laborious re-derivation of a known result is a weak paper — which is an
argument against publishing the NCC finding as novelty, not an argument for
inflating the DCT2 finding to fill the gap. The escape from that trap is a
different question, not a bolder claim on the same data.

---

### 6. Three products that are real

#### A. OSD-462 data-quality / reanalysis note — do this first

Highest value per unit effort, lowest risk, ~85 % already written in this
repository. It requires no new data and no new positive result.

Content:

1. The condition-by-reporter-tag map, with the observation that no cross-plex
   swap exists and therefore what is and is not estimable from this dataset.
2. The TMTpro-versus-legacy-iTRAQ metadata inconsistency.
3. The residue-indexing problem: positions 65/68 are tyrosines; the T53 and
   S383 rows are co-modified peptides; zero isolated qualified canonical
   phosphoforms. Include the peptide-level appendix Stage 0 already emits.
4. The intensity-dependent gradient in the processed workbook values and its
   dependence on quantification column (§3) — a direct, quantitative caution
   for anyone doing set enrichment on these tables.
5. A short "what this dataset can and cannot answer" section.

Why it's worth doing: OSD-462 is public and will be reused. These are exactly
the errors a downstream user makes silently. It converts three months of audit
work into something citable, and the honest framing is a strength rather than a
liability. Venue: npj Microgravity, *Life Sciences in Space Research*, or a
preprint paired with a GeneLab curation ticket on the assay-label field. Also
worth emailing GeneLab about the metadata field regardless of publication —
that's a service contribution with no downside.

Effort: 2–4 weeks, mostly writing. The v13 manuscript is already close; it needs
its scope narrowed from "null-boundary report on a biological hypothesis" to
"reanalysis note on a public dataset," which is a shorter and more natural
document.

#### B. The RNA / stromal paper — the one branch with a live biological question

This is the only branch that is free of the isobaric-tag confound (RNA-seq is
not isobarically labelled), has independent cohorts, and has a positive result
that has survived several rounds of adversarial review.

Two components, and the second is the interesting one:

- The preserved 48-gene Grey60 ECM/cell-migration module with an
  ISS-terminal-arm-associated eigengene shift (young q = 6.1 × 10⁻⁵, old
  q = 0.0108; ECM enrichment OR 29.8, q = 0.0138; GC-reference preservation
  Z_summary = 20.6).
- The cross-cohort asymmetry: matrix/ECM RNA recurrence is reproducible across
  five cohorts (p = 7.0 × 10⁻⁴) while the distal-transport RNA response is
  heterogeneous and non-significant (p = 0.19, I² ≈ 73 %).

The second point is a corrective to the field rather than a me-too result: the
spaceflight-kidney story that gets the attention (distal transport) is the less
reproducible one across cohorts, and the unglamorous one (matrix remodelling) is
the reproducible one. That is a defensible, non-obvious claim with a clear
message, and it does not require any phosphoproteomics.

It must pass the adversarial go/no-go before writing:

1. Reconstruct the module and contrast exactly from committed code.
2. Show it is not driven by collection arm, dissection/recovery context, age
   imbalance, or cell composition — ISS-T is entangled with collection context
   and this is the main threat.
3. Random-effects meta-analysis over cohort-level standardised effects, with a
   confidence interval per cohort, replacing the weighted Stouffer p-value.
4. Bootstrap both cohorts, not just the external one — the current interval is
   too narrow because the RRRM-2 reference vector is held fixed.
5. Leave-one-gene and leave-one-cohort sensitivities; check the module is not
   generic injury/ECM activation that would appear in any stressed kidney.
6. Say "eigengene shift," not "activation."

If it fails, retire it and stop. Do not rescue it.

#### C. LayerScore methods paper — already spun off, now has its worked example

The v13 machinery is a genuinely reusable contribution: continuous parent-gene
scores, whole-pipeline label permutation with exact enumeration, per-gene null
standardisation, frozen coverage gates, machine-readable claim tiers, and now
intensity-matched competitive nulls. It has something most methods papers lack —
a fully documented case where the framework correctly refused to certify a
hypothesis its authors wanted. Fold §3 in as a worked demonstration of why
per-gene variance standardisation is insufficient without intensity matching.

---

### 7. What to retire, and the pattern worth naming

Retire from all main texts: PPAR sex dimorphism, LIONESS/node2vec, age rewiring,
LAR reversal, TLR4 and S1P branches, KSEA as independent confirmation, human
urine, CMap, IRI spot-level tests, dDAVP, low-potassium analogy, aging
projection, composition M0–M5 ladders, the cohort-level MR Spearman, and
canonical NCC/SPAK dephosphorylation as an OSD-462 MS result. The v13 documents
already say this; it is right.

The pattern underneath twelve revisions: the dataset stayed fixed and the
hypothesis moved. PPAR → networks → age → live return → multi-omic anchor →
DCT1 → DCT2/CNT → ASDN. Each pivot was locally reasonable and several were
scientifically admirable corrections. But the informative content of
RRRM-2 + OSD-462 was largely extracted by about v8, and everything after has
been re-slicing the same variance — which is why each successive headline is
weaker than the one before, and why the prose had to become more defensive to
carry it.

That is also the answer to your prose complaint. The Codex estimate of ~8.5/10
for conspicuous AI drafting is fair, but the litigating-every-paragraph style is
downstream of the claim, not the writing. When a claim needs five qualifications
to survive, every paragraph has to relitigate it. Products A and B both have
claims that survive a single plain sentence, and their prose will get short
almost automatically. Do not do a line-edit pass on v12 or v13 prose — rewrite
from a blank document once the scope is fixed.

---

### 8. Immediate next actions

1. Add §3 to the v13 record: the intensity gradient, the intensity-matched
   re-test, the struck ASDN permitted-claim sentence, and the observed negative
   direction of the five DCT2/CNT genes. Artefacts are already in
   `data/results/run_20260729_v13_intensity_confound_audit/`.
2. Re-scope v13 from "null-boundary biology report" to "OSD-462 reanalysis and
   data-quality note" (product A). Rewrite from a blank file.
3. Email GeneLab about the assay-label field and the residue indexing.
4. Run the Grey60 go/no-go as a locked, prespecified audit before any writing.
   One decision, one document, no narrative until it passes.
5. Commit the v13 run directories and generators. The `.gitignore` exclusion of
   the July outputs is the one remaining provenance hole, and it undercuts every
   "frozen before testing" statement in the record.
6. Do not open a v14 of the late-distal manuscript.

A defensible DCT2/CNT paper needs: counterbalanced or label-swapped isobaric
allocation, targeted assays that isolate the phosphoforms of interest,
segment-resolved sampling, and matched electrolyte/aldosterone/blood-pressure
physiology. That is a new experiment, not a new analysis. Worth proposing;
not worth simulating.

<a id="v13-final-reanalysis-and-manuscript-decision-2026-07-29"></a>

> **Source:** `docs/V13_FINAL_REANALYSIS_AND_MANUSCRIPT_DECISION_2026-07-29.md` · **Status:** historical; v13 claim tier = neither

## V13 reanalysis outcome and manuscript decision

**Date:** 2026-07-29  
**Frozen question:** After excluding the established NCC/DCT1 axis, is
flight-associated phosphosite suppression disproportionately concentrated in
independently defined DCT2/CNT-transition or aldosterone-sensitive
distal-nephron programs?

### Decision

The reanalysis does **not** support the v12 claim that phosphorylation
suppression extends beyond NCC/DCT1 into DCT2/CNT or the
aldosterone-sensitive distal nephron (ASDN).

- The DCT2/CNT-transition hypothesis is **non-evaluable**, not null: only 5 of
  27 frozen genes are observable after the primary exclusions, below the
  prespecified minimum of 8. The independently derived validation signature is
  similarly under-covered (5 of 17).
- The ASDN set has a positive channel-centered statistic, but it **fails the
  prespecified selectivity criterion**. A podocyte annotation has a larger
  statistic, and the secondary observability-matched gene-annotation test is
  not significant. No direct ASDN-versus-podocyte contrast was tested.
- The machine-readable statistical tier is therefore **`neither`**: the
  DCT2/CNT component is non-evaluable and the ASDN component fails.
- Biological publication promotion is separately blocked by perfect
  condition-to-reporter-tag-block aliasing and by the absence of an isolated,
  assay-qualified canonical NCC/SPAK phosphoform.

The appropriate product from this branch is a compact
provenance/statistical-boundary report. It is not a biology manuscript with a
“beyond NCC/DCT1,” DCT2/CNT, ASDN, canonical-site, or transporter-activity
headline.

### What was repaired

#### 1. Assay and sample provenance

The exact OSD-462 MS design is now documented at the biological-sample and
reporter-channel level.

- The workbooks contain 30 wild-type female B6129SF2/J left-kidney samples in
  two 15-plexes: 5 baseline, 5 flight, and 5 ground-control samples per plex.
- The primary comparison is 10 flight versus 10 ground-control animals.
- The detailed protocol specifies TMTpro labeling, a +304.207-Da tag mass, and
  TMTpro isotope-impurity correction. A legacy repository field instead says
  iTRAQ. The assay is reported as **TMTpro isobaric-tag
  proteomics/phosphoproteomics, with a disclosed legacy metadata
  inconsistency**.
- Each plex assigns baseline to reporter positions 1--5, flight to 6--10, and
  ground control to 11--15. The pattern is repeated without a cross-plex label
  swap. Flight status therefore cannot be separated from a systematic
  reporter-position or tag-block effect.

#### 2. Central phosphoform identity

The NCC/SPAK features were traced to accession, peptide, modified residues,
localization evidence, and reporter completeness.

- The NCC T53-indexed row comes from a peptide carrying both T53 and Y65
  modifications.
- The NCC features indexed at positions 65 and 68 map to Y65 and Y68; they are
  not the canonical NCC N-terminal regulatory sites.
- The SPAK S383-indexed row comes from an S382/S383 co-modified peptide.
- No isolated NCC T53/T58/S71 or SPAK T243/S383 phosphoform satisfies the
  frozen qualification rule.

Consequently, the MS assay does not establish isolated canonical-site
dephosphorylation, NCC inactivation, SPAK activity loss, phosphosite occupancy,
or downstream electrolyte physiology. Prior antibody work on RR-10 is relevant
literature context, but it uses the same biological experiment and is not an
independent replication of this reanalysis.

#### 3. Flight-blind distal-nephron references

Subtype annotations were rebuilt without consulting OSD-462 flight effects or
phosphoproteomic observability.

- GSE228367 raw integer counts were aggregated by the three biological
  replicates and analyzed by paired pseudobulk DCT2-versus-DCT1 modeling.
- GSE150338 supplied an independent fine-subtype direction check and
  microdissected DCT-to-CNT retention check.
- The integrated Mouse Kidney Atlas supplied whole-kidney specificity,
  multi-compartment breadth, and prespecified kidney-compartment comparators.
- Frozen sets contain 27 DCT2/CNT-transition, 17 independently derived
  DCT2/CNT-validation, 29 ASDN, 12 strict-DCT2, and 6 DCT1-core genes.
- The minimum phosphoproteomic coverage of 8 genes was frozen before the new
  flight-label-permutation results were interpreted and was not relaxed when
  DCT2/CNT yielded only 5 observable genes.

#### 4. Correct inferential unit and null

The primary analysis no longer selects phosphosites by nominal \(p<0.05\) and
does not treat correlated phosphosite rows as independent biological
observations.

- The label-blind primary universe contains 8,021 qualified phosphosite
  features mapping to 3,524 fixed-null-eligible parent genes.
- A site effect is the equal-weight mean of within-plex flight-minus-ground
  log2 reporter-signal differences.
- The primary parent-gene score is
  \(\operatorname{median}(-\widehat{\beta}_{site})\); positive values indicate
  lower relative phosphopeptide signal in the flight-labeled channels.
- Every gene is standardized against its own balanced-label null.
- A set statistic is the difference between mean gene-specific \(Z\) in the
  set and the eligible non-set background.
- The complete pipeline is recalculated for all
  \(\binom{10}{5}^2=63{,}504\) balanced within-plex label assignments.
- DCT2/CNT and ASDN form one maxT family. Major kidney compartments form a
  prespecified Benjamini--Hochberg family.
- The primary canonical exclusion removes `Slc12a3`, `Stk39`, `Oxsr1`, and
  `Wnk4`; the strict exclusion additionally removes `Wnk1`.

The label permutation is a conditional exchangeability calibration. It does
not remove or identify a systematic tag-position effect because the observed
biological condition is aliased with tag position.

### Exact primary outcome

After the primary canonical-axis exclusion:

| Program | Observable genes | Competitive statistic | Conditional exact \(p\) | Adjustment | Interpretation |
|---|---:|---:|---:|---:|---|
| DCT2/CNT transition | 5 | -- | -- | -- | Non-evaluable; frozen minimum is 8 |
| ASDN | 16 | 0.718 | 0.0291 | maxT 0.0291 | Positive conditional shift, but fails selectivity |
| Podocyte | 44 | 1.112 | 0.000236 | BH \(q=0.00213\) | Largest prespecified compartment statistic |
| Fibroblast | 34 | 0.707 | 0.00375 | BH \(q=0.0169\) | Positive comparator enrichment |
| Thick ascending limb | 16 | 0.588 | 0.0462 | BH \(q=0.134\) | Not significant after comparator-family correction |

Because DCT2/CNT did not meet its coverage threshold, ASDN was the only
evaluable member of the two-set primary family. Its maxT value therefore equals
its marginal exact permutation value; it should not be presented as adjustment
across two successfully evaluated hypotheses.

The comparator analysis does not prove a podocyte or fibroblast mechanism.
The larger podocyte statistic makes ASDN fail the prespecified operational
selectivity criterion; it is not a direct statistical ASDN-versus-podocyte
contrast. All annotations attach to parent proteins measured in whole-kidney
tissue and do not determine cell of origin.

### Robustness interpretation

The robustness ladder separates directional persistence from inferential
stability.

- ASDN remains directionally positive when individual observable genes are
  removed, so the sign is not carried by a single gene.
- Alternative aggregation is material: the signed-mean parent-gene statistic
  is 0.729 (\(p=0.0323\)), whereas the one-sided maxmean statistic is 0.613
  (\(p=0.0615\)).
- Adding `Wnk1` to the canonical exclusion attenuates the ASDN statistic to
  0.632 (\(p=0.0575\)).
- Using uncentered official signal attenuates the ASDN statistic to 0.202
  (\(p=0.216\)).
- The secondary observability-matched annotation test is not significant
  (\(p=0.247\)); it does not distinguish ASDN from genes with similar site
  count, intensity, and missingness.
- Parent-protein subtraction yields a larger standardized ASDN statistic in a
  reduced universe, but loses 930 parent genes and leaves the podocyte
  statistic slightly larger. It does not establish phosphosite occupancy or
  ASDN selectivity.
- Official-scaled and summed-signal estimates are algebraically related in the
  source workbook. Agreement between them is a provenance/normalization
  sensitivity, not independent validation.
- The deduplicated multi-modified/composite profile remains positive after the
  primary exclusion (statistic 0.649, \(p=0.0478\)). The true
  multi-compartment broad-expression exclusion remains positive but is no
  longer conventionally significant (12 genes; statistic 0.538,
  \(p=0.0696\)).
- Multi-modified/composite, localization, de-duplication, and broad-expression
  profiles test measurement and annotation choices. None can repair failed
  compartment selectivity, tag-block aliasing, or missing isolated canonical
  phosphoforms.

### Claims permitted and prohibited

#### Permitted

> Within the channel-centered analysis, parent proteins in the predefined ASDN
> set had higher standardized phosphosite-suppression scores than the remaining
> observable proteins after canonical-axis exclusion. The shift was not
> ASDN-selective, DCT2/CNT coverage was insufficient for the frozen test, and
> the contrast is inseparable from reporter-tag block.

> Only five genes from the frozen DCT2/CNT-transition signature were
> phosphoproteomically observable. The DCT2/CNT hypothesis was therefore
> non-evaluable; this neither supports the proposed extension nor establishes
> absence of a DCT2/CNT response.

#### Prohibited

- “Spaceflight suppresses NCC/SPAK regulatory phosphorylation.”
- “Suppression extends beyond NCC/DCT1.”
- “DCT2/CNT phosphoregulation was suppressed.”
- “ASDN pathway activity decreased.”
- “The result is robust across normalization.”
- “Parent-protein adjustment proves phosphorylation-specific regulation.”
- “Podocyte phosphorylation was suppressed.”
- “DCT2/CNT showed no effect.”
- Any individual nominal ASDN phosphosite presented as a discovery without
  residue-function evidence and appropriate multiplicity control.

### Disposition of the twelve-revision history

There is no stronger hidden DCT2/CNT result in an earlier draft. V11 introduced
the subtype question; v12 promoted the same thresholded result into a stronger
headline while its own score and adjusted-model sensitivities weakened the
claim.

The strongest genuinely distinct positive result elsewhere in the repository
is the 48-gene Grey60 ECM/cell-migration RNA module: it shows an
ISS-terminal-arm-associated eigengene shift in young and old RRRM-2 mice and is
strongly preserved in the ground-control reference network. It should be
developed, if desired, as a separate RNA paper with collection/recovery context
and limited external recurrence stated plainly. It should not be appended to
the late-distal report.

Retire from the main late-distal manuscript: PPAR sex differences,
LIONESS/node2vec, age rewiring, live-return reversal, TLR4 and S1P mechanism
branches, KSEA as “independent confirmation,” human urine, CMap, IRI spot-level
tests, dDAVP, low-potassium analogy, aging, and exhaustive composition/network
dashboards. These analyses do not repair the assay or subtype-identifiability
problems.

### Recommended next experiment

A biology-forward follow-up requires all three:

1. counterbalanced or cross-plex label-swapped isobaric-tag allocation;
2. targeted measurements that isolate the canonical phosphoforms of interest;
3. DCT1/DCT2/CNT-resolved sampling, paired with transporter function,
   electrolytes, renin/aldosterone, and blood-pressure physiology.

Without those data, further narrative expansion or additional external
reference mining cannot make the DCT2/CNT claim identifiable.

### Authoritative artifacts

- Stage 0 design/provenance:
  `data/results/run_20260728_osd462_stage0/reporting/`
- Frozen subtype reference:
  `data/processed/v13_dct_reference/`
- Definitive exact inference:
  `data/results/run_20260729_v13_continuous_phospho_exact_final/`
- Read-only figures and claim report:
  `data/results/run_20260729_v13_continuous_phospho_exact_final/reporting/`

<a id="v13-manuscript-decision-memo-stage0-2026-07-29"></a>

> **Source:** `docs/V13_MANUSCRIPT_DECISION_MEMO_STAGE0_2026-07-29.md` · **Status:** historical

## V13 manuscript decision memo after the OSD-462 Stage 0 audit

**Decision:** v13 must not inherit v12's claim that OSD-462 independently shows
canonical NCC/SPAK regulatory dephosphorylation. Stage 0 found **zero isolated,
assay-qualified canonical NCC/SPAK phosphoforms**. The observable central
features are co-modified peptides indexed to NCC T53 and SPAK S383, and flight
status is perfectly aliased with reporter-tag blocks in both plexes. The only
plausible main-paper novelty is therefore the frozen continuous parent-gene
test of independently defined DCT2/CNT-transition and ASDN programs. Its
machine-readable claim tier must control the title, abstract, Results, figures,
and conclusion.

This memo is anchored to
[`OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md`](OSD462_STAGE0_PROVENANCE_AUDIT_2026-07-28.md)
and the claim gates in
[`v13_continuous_phospho_inference.md`](v13_continuous_phospho_inference.md).

### Final exact-run resolution

The definitive run
`data/results/run_20260729_v13_continuous_phospho_exact_final/` completed all
63,504 balanced within-plex assignments and resolved the provisional decision:

- DCT2/CNT transition: 5 observable genes, below the frozen minimum of 8;
  component status `non_evaluable`.
- ASDN: 16 observable genes, competitive statistic 0.718 and conditional exact
  maxT \(p=0.0291\), but component status `fail` because the prespecified
  podocyte comparator is stronger.
- Overall statistical tier: **`neither`**.
- Publication promotion: **blocked by design/provenance** because condition is
  aliased with reporter-tag blocks and Stage 0 found zero isolated qualified
  canonical anchors.

The compact v13 document must therefore be a technical/null-boundary report.
The title boundaries shown below for passing biological tiers are retained as
the prospective decision rule, not as options permitted by the completed run.

### Required disposition of v12

| V12 item | Action for v13 | Required change |
|---|---|---|
| Title and Abstract | **Delete and rewrite after the claim tier is final** | Remove “dephosphorylates NCC,” “regulatory phosphorylation resolves,” “independent WNK recovery,” and any unconditional DCT2/CNT extension. State that the data are whole-kidney and that condition is aliased with reporter-tag blocks. |
| Figure 1 (`fig:model`) | **Delete in its current form; rebuild last** | It presents the canonical NCC/SPAK result as an assay-validated anchor and the DCT2/CNT extension as settled. A replacement may show only the tested parent-gene sets, exclusions, whole-pipeline permutation, compartment comparators, and the final claim tier. |
| Figure 2 (`fig:axis`) | **Delete as a data figure** | The WNK–SPAK/OSR1–NCC pathway may appear as a small literature-background schematic, but OSD-462 must not be placed on an “active-to-inactive NCC” diagram. The present data do not isolate regulatory-site occupancy or NCC activity. |
| Table 1 (`tab:datasets`) | **Rewrite and promote** | Give exact sample ID, WT genotype, female sex, kidney side, condition, plex, reporter tag, raw-file identifier, and inclusion reason. State that the MS workbooks contain 30 WT samples (5 baseline, 5 flight, and 5 ground per plex) and that the primary contrast is 10 flight versus 10 ground; the p21-null arm is absent. Use the assay nomenclature below. |
| Table 2 (`tab:phospho`) | **Replace with a provenance table** | Report peptide sequence, accession/isoform, modified residues, AScore/localization evidence, reporter completeness, and effect for the T53- and S383-indexed co-modified features. Correct NCC 65/68 to Y65/Y68. Do not divide rows into “regulatory” and “non-regulatory” evidence classes unless a row meets the frozen isolated-site qualification rule. |
| Figures 3–6 (`fig:rnarecurrence`, `fig:pathwayscoresmethods`, `fig:crosslayer`, `fig:propagation`) | **Demote to Supplement or a separate RNA paper** | They are context, not validation of the phosphosite endpoint. Delete “phospho-carry,” “does not propagate,” and other categorical cross-layer claims; use “little evidence of concordant protein-abundance change.” |
| Figure 7 (`fig:osd462`) | **Rebuild or demote** | Total NCC abundance may be shown as having no detected whole-kidney decrease. Remove Panel C's regulatory/non-regulatory cluster and the abundance-versus-activation contrast. If retained, display the co-modified features individually and label them as non-isolating context. |
| Figure 8 (`fig:kinomerecurrence`) | **Demote to Supplement and rewrite** | KSEA uses the same phosphosite effects and is not independent or orthogonal confirmation. Describe only motif-compatible WNK-family substrate enrichment, report WNK1/WNK3 substrate overlap and shared-substrate removal, and do not infer kinase activity or use it as a positive control. |
| Figure 9 and Table 3 (`fig:endoscatter`, `tab:matched`) | **Delete in their current form** | “NCC regulatory phosphorylation” is not an assay-qualified variable, and the pooled correlation is largely condition separation under tag aliasing. A recomputed co-modified-feature correlation, if scientifically useful, belongs in the Supplement as exploratory and condition-stratified. |
| Table 4 and Figure 10 (`tab:dct2compare`, `fig:dctladder`) | **Supersede with the v13 continuous analysis** | The nominal-\(p<0.05\), phosphosite-row Fisher analysis and low-DCT1 decile must not remain the visible primary result. Replace them with one-gene-one-score competitive enrichment, whole-pipeline animal-label permutation, maxT adjustment, independent signatures, compartment comparators, and leave-one-gene-out results. |
| Figure 11 (`fig:composition`) | **Demote and replace** | The M0–M5 reselected-set ladder does not resolve composition or reporter-tag confounding. Retain only prespecified v13 parent-protein, broad-expression, centered/uncentered, and observability sensitivities; do not call mediators “resolved confounders.” |
| Figure 12 (`fig:perturbation`) and Figure 13 (`fig:aldo`) | **Delete from the main paper** | Low-K, IRI spots, and cohort-level MR correlation are hypothesis context, not subtype or phosphosite validation. At most retain compact Supplementary summaries without inferential language. |
| Table 5 (`tab:physpred`) | **Delete from the main paper** | Sodium, potassium, calcium, magnesium, blood pressure, transporter flux, and NCC activation were not measured. Convert any retained content into a short “measurements required next” paragraph. |
| Figure S1 (`fig:tmtqc`) | **Rewrite and promote its design finding** | Centering is a normalization sensitivity, not a solution to tag confounding. Explicitly show the condition-by-tag map and the absence of a cross-plex label swap. |
| Tables S3–S4 (`tab:dct2validation`, `tab:leadingedge`) | **Replace** | Replace the low-DCT1 bin with frozen DCT1, strict DCT2, DCT2/CNT-transition, ASDN, broad-expression, and whole-kidney compartment annotations. Rank leading genes by the continuous permutation-calibrated statistic, not “strongest nominally significant site.” |
| Table S6 (`tab:dct1counts`) | **Delete or retain only as historical sensitivity** | It is a thresholded contingency analysis and cannot carry the conclusion. |
| Introduction, Discussion, and Conclusion | **Rewrite to match the final tier** | Prior antibody work may be cited as prior evidence from the same RR-10 material, not as independent validation of these MS features. Do not retreat to a canonical NCC paper if both new sets fail: Stage 0 also prevents that fallback. |

### Four-section main Results skeleton

#### 1. Stage 0 defines the assay, sample contrast, and inferential boundary

Report the exact 30-sample/2-plex map, the 10-flight versus 10-ground primary
contrast, TMTpro provenance, the legacy iTRAQ inconsistency, reporter-tag
aliasing, and peptide-level residue audit. End with the factual result that no
isolated canonical NCC/SPAK feature qualified. The T53- and S383-indexed
co-modified rows are context, not the validation endpoint.

#### 2. Continuous parent-gene analysis maps flight-associated phosphorylation across kidney compartments

Present the label-blind site universe, continuous site effects, one score per
parent gene, gene-specific label-permutation calibration, and the prespecified
whole-kidney compartment comparison. This section establishes whether the
pattern is late-distal-selective or part of broader endothelial, stromal,
proximal, immune, or pan-kidney remodeling. Use “flight-associated” throughout
because condition and tag blocks are aliased.

#### 3. Frozen DCT2/CNT-transition and ASDN tests determine whether signal extends beyond canonical anchors

Test the independently defined DCT2/CNT-transition and ASDN sets as one maxT
family after the primary and strict canonical-axis exclusions. Show competitive
effect sizes, empirical permutation \(p\)-values, broad-expression exclusion,
independent-reference validation, compartment rank, and leave-one-gene-out
results. Do not use the old low-DCT1 decile or nominal-site membership as the
primary evidence.

#### 4. Robustness and the permitted claim tier

Report centered versus uncentered direction, parent-protein subtraction,
alternative gene scores, localization/de-duplication profiles, observability
matching, and tag-bias diagnostics. Close with exactly one tier:

| Tier | Permitted main conclusion | Title boundary |
|---|---|---|
| `DCT2_CNT` | “In whole-kidney tissue, parent proteins assigned independently to a DCT2/CNT-transition program showed disproportionate flight-associated phosphorylation suppression after canonical-axis exclusion.” This does not localize the sites to DCT2/CNT cells. | **Flight-associated whole-kidney phosphosite suppression is enriched among DCT2/CNT-transition parent proteins** |
| `ASDN_only` | “Flight-associated phosphorylation suppression was enriched among ASDN-associated parent proteins, but a distinct DCT2/CNT-transition enrichment was not established.” | **Flight-associated phosphosite suppression is enriched among aldosterone-sensitive distal-nephron parent proteins** |
| `neither` | “Neither predefined late-distal program showed selective enrichment after multiplicity control and robustness gates.” Do not return to “NCC dephosphorylation” as the paper's result. | A null-boundary or methods/resource paper only; no “beyond NCC/DCT1” title. |
| `non_evaluable` | “The available design did not permit a valid tier decision.” State the specific failed gate, including external-reference or reporter-tag/exchangeability failure. | Do not submit a biological subtype-claim paper; frame as a provenance/methods report or stop. |

### Exact language boundaries

#### Co-modified phosphoforms

**Use:**

- “The NCC T53-indexed feature was derived from a peptide carrying both T53
  and Y65 modifications.”
- “The SPAK S383-indexed feature was derived from a peptide carrying both S382
  and S383 modifications.”
- “The flight-associated reporter-signal difference for each co-modified
  peptide cannot identify which residue or phosphoform produced the change.”
- “No isolated canonical NCC T53/T58/S71 or SPAK T243/S383 feature satisfied
  the prespecified assay-qualification criteria.”
- “Prior work reported antibody evidence for NCC dephosphorylation in RR-10;
  because it analyzes the same biological experiment, it is external
  contextual evidence rather than independent replication.”

**Do not use:**

- “pT53-NCC decreased,” “pS383-SPAK decreased,” or “canonical regulatory sites
  were suppressed.”
- “NCC was deactivated,” “SPAK activity fell,” “reduced NCC activation,” or
  downstream electrolyte predictions stated as results.
- “The regulatory cluster was validated,” “orthogonal confirmation,” or
  “independent recovery of the WNK–SPAK axis.”
- “Phosphosite occupancy” or “stoichiometry” for reporter-ion abundance.

#### Assay and design

**Methods sentence:**

> The detailed OSD-462 protocol specifies TMTpro labeling, a +304.207-Da tag
> mass, and TMTpro isotope-impurity correction; a legacy investigation field
> instead describes iTRAQ. We therefore refer to the measurements as TMTpro
> isobaric-tag proteomics and phosphoproteomics and disclose the inconsistent
> legacy field.

**Design-limitation sentence:**

> Flight status and reporter-tag blocks were perfectly aliased in both plexes,
> with no cross-plex label swap. The observed coefficient therefore cannot
> distinguish a biological flight effect from a systematic reporter-tag-block
> effect; we report it as a flight-associated contrast and evaluate tag-related
> sensitivity without claiming that normalization resolves the aliasing.

Use “TMTpro isobaric-tag proteomics/phosphoproteomics” after the first
definition. Do not alternate among “TMT,” “iTRAQ,” and generic “TMT-like”
terminology.

### Go/no-go rule

Freeze the prose only after `claim_tier.tsv` and all exact-run diagnostics are
final. A DCT2/CNT or ASDN manuscript proceeds only if its declared gates pass
and reporter-tag diagnostics do not make the contrast non-evaluable. Otherwise
the scientifically correct outcome is a null-boundary or technical report, not
a narrower canonical NCC/SPAK paper.

<a id="publication-strategy-after-grey60-nogo-2026-07-29"></a>

> **Source:** `docs/PUBLICATION_STRATEGY_AFTER_GREY60_NOGO_2026-07-29.md` · **Status:** superseded by POST_V13 direction

## Publication strategy after the Grey60 NO-GO

**Date:** 2026-07-29
**Trigger:** Grey60 locked go/no-go returned NO-GO. Gates B (flight-blind
recovery, 0/27) and E (terminal recurrence, g = 0.163, CI −0.658 to 0.984) are
independently fatal; Gate D failed narrowly and is cautionary.

---

### 1. The Grey60 audit was the right call, executed well

Worth stating plainly, because it is easy to read a NO-GO as another failure.
The audit froze 48 genes, re-ran WGCNA on BSL+VIV only so that FLT/GC could not
inform the reference network, swept 27 specifications, used modified
Hartung–Knapp for the terminal meta, caught a technical-replicate suffix parsing
bug before issuing a decision, accepted an independent code audit that made the
pooled result *weaker*, and kept it.

It also disposed of a claim the earlier drafts leaned on: the
\(Z_{\text{summary}} \approx 20.6\) preservation statistic belongs to a broad
439-gene GC-only module, not to compact Grey60 (\(Z \approx 7.8\)). WGCNA colour
labels are run-specific and were being treated as module identity. That
correction alone justifies the exercise.

This is a higher standard of evidence than most published spaceflight-omics
reanalysis meets. That fact is load-bearing for §4.

---

### 2. Why OSD datasets behave like this

Not because GeneLab is careless — publishing ISA-formatted, reusable data is
right. The problem is that reuse practice treats these like ordinary omics
cohorts, and structurally they are not.

**a. \(n\) is small and irreducible.** Five per group, set by payload mass, cage
capacity and crew time. No analysis fixes this.

**b. The exposure is a bundle, not a variable.** "Spaceflight" is microgravity +
radiation + elevated CO₂ + housing + light cycle + launch vibration + diet +
handling + carcass timing. Ground control matches some of it. Different missions
bundle it differently, so cross-cohort "replication" is replication of a
*mission*, not of a treatment. Gate D found exactly this: baseline-versus-
vivarium \(g = 0.563\) — the score responds to housing/handling context.

**c. Batch structure *is* the design.** With five per group you cannot randomise
technical layout without splitting groups or wasting capacity, so people do not.
OSD-462's reporter-channel aliasing is this disease in proteomic form; condition
becomes inseparable from batch permanently, and no reanalysis undoes it.

**d. Preservation and collection confounds are unrandomisable.** Terminal versus
live-return, on-orbit versus post-return euthanasia, freezing versus fresh
dissection, hours-to-days between death and preservation. These correlate with
condition rather than varying at random.

**e. Pipeline variance is comparable to the effect.** Panel D of the Grey60
figure is the cleanest demonstration in this repository: the *same 20 animals*
give \(g = -0.09\) (UPX 3′ tag), \(+0.98\) (polyA mRNA, p = 0.024), and
\(-1.16\) (total RNA, p = 0.015).

One nuance worth preserving rather than flattening: those three preparations
measure genuinely different RNA populations — total RNA carries non-polyadenylated
and intronic/nascent signal, 3′ tag has different length bias. So the discordance
is not purely technical noise. It means something sharper and more useful:
**"the flight RNA effect" is not a well-defined quantity until the preparation is
specified.** That is an estimand problem, not a data-quality complaint, and it is
the same lesson as everything else in this project.

**f. Effective multiplicity across the field is uncontrolled.** The same handful
of matrices are reanalysed by many groups looking for the same shape of result.
Apparent consistency in the literature is partly survivorship.

**The honest summary:** OSD data are well suited to description and hypothesis
generation, and structurally poorly suited to effect estimation, replication and
mechanistic attribution. Twelve revisions asked them for the second kind of
thing. That was a category error made in good faith, and it is the reason the
methods direction is not a consolation prize — it is the correct read of what
this material can support.

---

### 3. Do not run LayerScore and the network note as two papers

They look like different projects. They are the same paper.

| | LayerScore | Network bound |
|---|---|---|
| Question | Can an RNA-only effect be called non-propagating? | Can a derived network statistic out-inform \(X\)? |
| Limiting quantity | Reliability / attenuation of cross-layer estimates | Data-processing bound; \(O(1)\) per-edge variance at \(n=5\) |
| Correct output | Abstention (`indeterminate`) | Abstention (no gain unless \(Z \not\to X\)) |
| Worked example | OSD-462 | OSD-771 + 4 cohorts |

Both say: *the binding constraint is not power, it is whether the estimand is
identifiable from the available structure — and the correct output when it is
not is a principled refusal, not a weaker claim.* Two thin notes making the same
argument from one repository compete with each other and neither reaches
critical mass.

#### The merged paper

**Thesis.** In small-\(n\), bundled-exposure, heavily-reused public omics
cohorts, claim classes should be screened for identifiability before testing,
and a framework should be able to abstain.

**Structure:**

1. **Framework.** LayerScore's decision rule and abstention class provide the
   actionable core — this is what a reader can adopt.
2. **Theory.** The information-bound propositions provide rigour: DPI chain,
   \(O(1)\) differential-correlation variance, linear-functional collapse
   (Prop 4), BH permutation floor, rotation non-identifiability, Procrustes
   circularity. Most methods papers in this space have no theorems.
3. **Demonstration I — derivation limits.** Grey60: 0/27 flight-blind
   recoveries, Jaccard 0.022, projected \(p = 0.831\); the \(Z_{\text{summary}}\)
   mislabelling; terminal meta \(g = 0.163\). Theorem 3 predicts it, the audit
   measures it.
4. **Demonstration II — layer limits.** OSD-462 RNA/protein/phospho, plus the
   `run_20260701_sf_classifier` leave-one-cohort-out result where network
   features failed to beat expression under leakage-safe evaluation.
5. **Demonstration III — attribution limits.** The v13 subtype test: frozen
   coverage gate, exact 63,504-assignment permutation, intensity-matched null,
   machine-readable tier `neither`. A framework refusing to certify its authors'
   preferred hypothesis is the paper's strongest single exhibit.
6. **Positive half.** The simulation locating where a fixed external \(w\) beats
   gene-wise testing at \(n = 5\text{–}10\). Without this the paper is only
   negative; with it, it tells people when to use these methods.
7. **Transfer template.** The one design that escapes the bound — structure from
   cohort A evaluated in held-out B against panels matched on size, expression
   and detection. Grey60 is the worked negative instance.

Section 6 is the only part requiring substantial new work, and it is
simulation, not new data.

---

### 4. Sequencing

**First — the OSD-462 data note (weeks, mostly writing).** Different genre and
different audience from the methods paper, so they do not compete, and it gives
the methods paper something to cite for provenance. Contents: TMTpro-versus-
legacy-iTRAQ metadata, the condition-by-reporter-tag map, the intensity gradient
(Spearman −0.63 official-scaled versus −0.14 summed S/N), the Y65/Y68 residue
indexing and co-modified peptide problem — **and now the same-animal RNA
preparation sign flips**, which belong here as a property of the dataset that
reusers will hit silently. Four independent ways OSD-462 misleads a downstream
user is a strong, useful note.

Add the within-block reporter-position diagnostic first; it is the one
measurement that turns the tag section from a design critique into a quantity.

**Second — the merged methods paper (months).** Everything above.

**Not now — anything biological from this material.** No v14, no podocyte, no
Grey60 rescue, no OSD-253 duration follow-up (−0.007 at 25 d versus +1.283 at
75 d is interesting and underpowered; note it, do not chase it).

---

### 5. What LayerScore loses and gains

Loses: standalone identity, and the framing where OSD-462 is a demo appended to
a general method.

Gains: theorems, three worked demonstrations instead of one, and a thesis with a
point of view rather than a proposed metric. A methods paper whose central claim
is "here is when to abstain, here is why, and here are three cases where we did"
is considerably harder to reject than one proposing another score.

The γ_P regression-dilution correction and the
`rna_only_supported` / `indeterminate` distinction survive intact and become the
framework's operational core.

<a id="next-paper-direction-after-grey60-2026-07-29"></a>

> **Source:** `docs/NEXT_PAPER_DIRECTION_AFTER_GREY60_2026-07-29.md` · **Status:** superseded by POST_V13 direction

## Next paper direction after Grey60

**Status:** recommendation; not yet an executed analysis  
**Priority:** OSD-462 matched-library robustness first  
**Fallback:** cross-mission control-choice sensitivity second

Both the DCT2/CNT-ASDN extension and the Grey60 recurrent-module proposition
have now failed their locked claim gates. The next project should exploit a
design feature that makes a question identifiable rather than select another
nominal pathway.

### Priority 1 — OSD-462 matched-library robustness

#### Question

> When the same kidney animals are profiled by UPX 3-prime-tag, polyA mRNA,
> and total-RNA sequencing, how much does library preparation change the
> inferred flight effect?

This is a measurement and inference paper, not a claim that one preparation
reveals the true biological answer.

#### Why it is the strongest current direction

- The same 10 flight and 10 ground-control animals were measured three times.
- Biological differences are therefore held fixed across preparations.
- Grey60 already changes sign across preparations.
- Genome-wide flight-effect correlations were low in the preliminary audit.
- The repository contains raw counts, sample maps, VST matrices, official
  differential-expression tables, and assay metadata for all three
  preparations.

#### Frozen inputs

- `data/external/osdr/OSD-462/GLDS-462_rna_seq_RSEM_Unnormalized_Counts_UPX_GLbulkRNAseq.csv`
- `data/external/osdr/OSD-462/GLDS-462_rna_seq_RSEM_Unnormalized_Counts_mRNA_GLbulkRNAseq.csv`
- `data/external/osdr/OSD-462/GLDS-462_rna_seq_RSEM_Unnormalized_Counts_totRNA_GLbulkRNAseq.csv`
- the corresponding three `SampleTable`, `VST_Counts`,
  `differential_expression`, and metadata assay files.

BL and VIV animals should be QC/sensitivity contexts, not part of the primary
FLT-versus-GC interaction.

#### Primary estimand

Construct a common protein-coding gene universe before calculating contrasts.
After within-preparation normalization, fit a repeated-measures model for each
gene:

```text
expression ~ flight + preparation + flight:preparation + animal
```

The primary object is the preparation-dependent deviation in the flight
effect, not the number of FDR-significant genes.

The global endpoint should summarize the preparation-by-flight interaction
across the common transcriptome and calibrate it by permuting FLT/GC labels at
the **animal** level while rerunning normalization and modeling.

Report:

- pairwise Spearman and cosine concordance of flight-effect vectors;
- bootstrap confidence intervals;
- interaction variance relative to sampling variance;
- same-animal score correlations;
- official-OSDR-versus-harmonized-pipeline concordance.

#### Prespecified secondary programs

Use a small frozen family:

- Grey60/ECM remodeling;
- DCT/NCC transport;
- endothelial;
- stromal/fibroblast;
- immune/injury;
- oxidative stress.

Test continuous program effects and preparation interactions. Correct only
across this locked family. DEG counts and overlap diagrams are descriptive.

#### Required sensitivities

- protein-coding genes only;
- several common CPM thresholds;
- common dynamic-range matching;
- raw-count limma-voom versus VST/rank-based effects;
- leave-one-animal-out;
- robust regression;
- removal of low-count and preparation-specific biotypes;
- sample fingerprint and aliquot-identity verification.

#### Hard go/no gates

All are required:

1. Sample and aliquot identity passes, with a complete 20-animal-by-3-preparation
   block.
2. The global preparation-by-flight endpoint has animal-label-permutation
   p<0.01.
3. At least one frozen biological program has an interaction interval
   excluding zero and genuinely opposite-signed preparation effects.
4. The result survives every leave-one-animal analysis and common-gene
   filtering.
5. Discordance is not restricted to low-expression, noncoding, or one
   normalization-specific gene class.

Retire the paper if harmonization raises pairwise effect concordance to at
least 0.70 and removes coherent interactions, or if the result is caused by
sample mismatch, one animal, low-expression features, or only the official
pipeline.

#### Existing code to reuse

- `scripts/osd462/00_harmonize.py`
- `scripts/osd462/_common.py`
- `scripts/osd462/04_rna_recurrence.py`
- `scripts/osd462/08_stage0_provenance_audit.py`
- `src/multiomics/osd462_stage0.py`
- `src/v11/recurrence_meta.py`

A new repeated-preparation model and whole-profile animal-permutation engine
will be required.

#### Paper only if it passes

A defensible working title would be:

> RNA library preparation alters inferred spaceflight kidney responses in
> matched biological samples

The paper would contain four results:

1. matched-sample and assay identity;
2. genome-wide preparation-by-flight heterogeneity;
3. biological-program consequences;
4. robustness and official-pipeline comparison.

### Priority 2 — cross-mission control-choice sensitivity

Run this only after resolving OSD-462 preparation instability.

#### Question

> How much does the choice of hardware, vivarium, basal, or rerun control alter
> the estimated kidney response attributed to flight?

#### Studies

- OSD-771: ISS-terminal and live-return arms, age retained;
- OSD-253: strain, duration, original blue-light GC, and rerun white-light GC
  kept separate;
- OSD-462: one biological study with nested preparation contexts;
- OSD-513: GC and VIV;
- OSD-163: GC and basal;
- OSD-102 excluded from the primary endpoint because the local design has no
  alternative reference group.

#### Primary estimand

Within each study, estimate the change in a continuous flight effect produced
by changing the reference group:

```text
reference shift = (flight - control A) - (flight - control B)
```

Retain the covariance induced by reusing the same flight animals. Never pool
expression matrices or count OSD-462 preparations and OSD-253 cells as
independent studies.

Use the same six frozen programs as Priority 1. Report continuous effects,
reference shifts, confidence intervals, contrast-vector concordance, and
direction changes. FDR-status flips are secondary.

#### Hard go/no gates

All are required:

1. At least three independent missions contain valid alternative controls.
2. A global control-choice test has empirical p<0.01.
3. Reference choice explains at least 25% of non-sampling pathway-effect
   variance.
4. At least two frozen pathways show a nonzero reference shift in at least two
   independent missions, or a replicated sign reversal with a direct
   interaction.
5. Results survive leave-one-study-out and exclusion of OSD-253 rerun/batch
   contrasts and nonsynchronous basal comparisons.

Retire it if median flight-contrast concordance is at least 0.80, observed
reference shifts match bootstrap noise, or OSD-253 alone drives the result.

#### Existing code to reuse

- `scripts/run_contrast_vector_framework.py`
- `config/contrast_vector_framework.yaml`
- `src/networks/contrast_vectors.py`
- `src/validation/osd_external_validation.py`
- `src/v11/recurrence_meta.py`

### Biological fallback — design-aware heterogeneity map

If the matched-library paper fails, the best biological fallback is a
cross-mission kidney response **heterogeneity and boundary** analysis across
OSD-102, OSD-163, OSD-253, OSD-462, OSD-513, and OSD-771.

It must ask which programs vary with terminal versus live-return collection,
duration, strain, sex, preparation, and control design. It cannot be framed as
a universal signature. Its likely contribution is a map of what does *not*
generalize, which is scientifically useful but less novel than the
matched-library design.

### Directions to retire

- another post-hoc Grey60 subset or replacement module;
- PPAR sex differences;
- LIONESS/node2vec classification;
- TLR4 causality from OSD-253 strain contrasts;
- LAR “reversal”;
- DCT2/CNT or ASDN claims from the current OSD-462 phosphoproteome;
- a recurrent terminal Grey60 biology paper;
- RNA-to-protein propagation until reporter-tag aliasing and missing external
  proteomes are resolved.

### If a strong biology paper is the requirement

The current public-data repository is no longer enough. The clean experiment
would add segment-resolved kidney evidence: validated NCC/SPAK phosphosite
mapping, DCT1/DCT2/CNT-resolved protein or phosphoprotein measurements, and
renal electrolyte/renin-aldosterone physiology. Without new data, the honest
publishable space is measurement robustness, design sensitivity, and
cross-mission heterogeneity.

<a id="prior-art-verdict-2026-07-29"></a>

> **Source:** `docs/PRIOR_ART_VERDICT_2026-07-29.md` · **Status:** historical

## Prior-art verdict: LayerScore, the network bound, and the proposed simulation

**Date:** 2026-07-29
**Scope:** ~12 targeted searches against the claims in
`METHODS_PAPER_ANALYSIS_PLAN_2026-07-29.md` and the LayerScore preregistration.
**Confidence:** moderate-to-high on items marked **covered**; a full systematic
search (Scopus/WoS forward-citation from the anchors below) would take a week and
is unlikely to reverse them.

---

### Headline: I was wrong on three counts

1. Both novelty axes I proposed for the simulation — **prior accuracy** and
   **derivation source** — have substantial prior art.
2. The idea I called "the best new empirical idea in the plan" (S3: use replicate
   measurements to estimate reliability, then bound cross-layer attenuation) is
   **established proteogenomics methodology**, published at least three times.
3. LayerScore's central identity — equivalence testing to separate supported
   absence from insufficient evidence — was **published in proteomics in 2024**.

The honest consequence: **there is no new-methods paper here.** There are still
three publishable products, and one of them does not depend on novelty at all.
Details below.

---

### 1. LayerScore

#### Claim: equivalence testing separates "supported absence" from "insufficient evidence"

**Covered.**

- **QuEStVar** (2024) — "Statistical Testing for Protein Equivalence Identifies
  Core Functional Modules Conserved across 360 Cancer Cell Lines and Presents a
  General Approach to Investigating Biological Systems."
  [PMC11166143](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166143/). Combines
  differential *and* equivalence testing to expand the statistical
  classification of analytes when comparing conditions, in proteomics, at scale.
  This is LayerScore's conceptual core, already executed and published.
- **Equivalence in genomics** — p-values, q-values and posterior probabilities
  for equivalence in genomics studies,
  [arXiv:1202.0048](https://arxiv.org/pdf/1202.0048) (2012).
- **TREAT** — McCarthy & Smyth, thresholded null \(H_0: |\beta| \le \tau\), which
  the paper itself connects to equivalence testing with the hypotheses reversed.
  [Bioinformatics 2009](https://academic.oup.com/bioinformatics/article/25/6/765/251641).
- **DESeq2** already ships an equivalence-direction test
  (`altHypothesis="lessAbs"`), so this is in the standard toolchain, not the
  frontier.

**What is left:** the *target*. QuEStVar classifies analytes as changed or
equivalent within one layer. LayerScore's target is **cross-layer localisation** —
using equivalence at the protein layer to license a claim about *where in the
regulatory hierarchy* a response lives — plus observability-matched nulls for
proteomic detection structure. That is a narrower and more defensible
contribution, and it must be framed as an application of an existing decision
framework rather than a new one, with QuEStVar cited prominently.

#### Claim: correct cross-layer concordance for measurement-error attenuation

**Covered, repeatedly.**

- **Franks, Airoldi & Slavov (2017)** — "Post-transcriptional regulation across
  human tissues,"
  [PLOS Comp Biol](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1005535).
  Applies Spearman's disattenuation to mRNA/protein correlation and estimates the
  true across-tissue correlation at 0.21–0.29. This is exactly the arithmetic in
  proposed S3.
- **Upadhya & Ryan (2022)** — "Experimental reproducibility limits the
  correlation between mRNA and protein abundances in tumour proteomic profiles,"
  [Cell Reports Methods](https://www.cell.com/cell-reports-methods/pdf/S2667-2375(22)00170-9.pdf).
  Uses measurement reproducibility to explain observed mRNA–protein correlation.
  Same logic, same conclusion structure.
- **Antibody reliability influences observed mRNA–protein correlations** (2023),
  [Life Science Alliance](https://www.life-science-alliance.org/content/6/8/e202201885).
- Disattenuation for cross-platform expression comparison goes back to at least
  [2008](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2211756/).
- **RepExplore** exploits technical-replicate variance for more reliable
  differential statistics,
  [PMC4481852](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4481852/).

**The one real distinction:** those papers disattenuate correlations of
*abundances* across genes or tissues. LayerScore would disattenuate a correlation
of *treatment effects*. That is a genuine difference in estimand — effect
estimates have their own sampling variance on top of assay noise — but the
correction is the same algebra, and a reviewer will say so. It is a sentence in a
methods section, not a paper.

The OSD-462 three-preparation structure is still worth using; it is just a
*measurement*, not a method. And note the disclosure below.

---

### 2. The proposed simulation (S1)

#### Axis 1 — power as a function of prior accuracy

**Substantially covered.**

- **"Assessment Method for a Power Analysis to Identify Differentially Expressed
  Pathways"** (2012),
  [PMC3356338](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3356338/). Examines
  the influence of sample size, **detection call — the percentage of genes
  differentially expressed within a pathway** — and pathway size. Detection call
  *is* the set-purity axis.
- **Statistical power of GSEA is a function of gene set correlation structure**,
  [bioRxiv 186288](https://www.biorxiv.org/content/10.1101/186288.full.pdf).
- Noisy/incomplete gene-set simulations exist, including designs that remove
  pathway genes and add controlled noise.
- Gene-set method power comparisons under correlation,
  [PMC3196970](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3196970/); camera
  handles inter-gene correlation explicitly.

#### Axis 2 — derivation source (external vs data-derived vs transfer)

**Covered, and by stronger work than a simulation would be.**

- **Curated gene sets versus transcriptomics-derived signatures** (2020),
  [BMC Bioinformatics](https://link.springer.com/article/10.1186/s12859-020-3366-4).
  Direct head-to-head: data-derived AUC 0.67 versus curated 0.59.
- The **double-dipping / post-selection inference** literature treats
  fit-and-test-on-the-same-data rigorously rather than empirically: selective
  inference for hierarchical clustering
  ([arXiv:2012.02936](https://arxiv.org/abs/2012.02936)), count splitting and
  data thinning (Neufeld et al.), FDR control via data splitting after
  clustering ([arXiv:2410.06451](https://arxiv.org/html/2410.06451)), synthetic
  control for double dipping in single-cell and spatial data
  ([PMC10401959](https://pmc.ncbi.nlm.nih.gov/articles/PMC10401959/)).

Prediction P4 ("a \(w\) fitted on the samples you test is anticonservative") is
just **double dipping**, a named and heavily studied phenomenon. Demonstrating it
by simulation in 2026 adds nothing.

**One important technical correction, in the other direction.** Witten's result
that *sample splitting does not fix the problem* applies to testing for a
difference in means **between estimated clusters** — the estimand is defined by
the clustering. It does **not** apply to the transfer case in the plan, where a
*fixed* linear functional \(Xw\) with \(w\) derived elsewhere is tested in new
data; that test is valid. Worth stating precisely, because a reviewer who knows
this literature will otherwise assume the transfer template is also broken.

#### Verdict on S1

**Do not run it.** Six to ten weeks to reproduce known results under a new
parameterisation. If any of it survives, it is a single small illustrative figure
inside product C below — not a study.

---

### 3. The network information bound

**The most novel thing in the repository, and it is a synthesis, not a theorem.**

No prior art surfaced for the specific composition: the DPI chain
\(Y \to X \to R \to W \to F \to \Delta\) applied end-to-end to a
co-expression → node2vec → Procrustes → cosine-rewiring pipeline, with the
per-edge variance, BH-floor, rotation non-identifiability and anchor-circularity
costs assembled in one place.

But every *component* is published: the DPI is textbook (Cover & Thomas),
skip-gram = shifted PMI is Levy–Goldberg, the adjacency-polynomial identity is
NetMF, orthogonal Procrustes is classical, Fisher-\(z\) variance is standard.

So the contribution is **pedagogical and diagnostic**, not novel mathematics.
That is a legitimate genre — tutorial, perspective, or "cautionary note" — but it
is not a methods paper, and the title must stop implying a new result. Something
closer to *"Why co-expression rewiring pipelines fail at n = 5: a worked
decomposition"* is honest and still useful, because people keep running these
pipelines.

---

### 4. The OSD-462 data note

#### Reporter-tag interference: phenomenon covered, dataset instance not

- **Brenes et al. (2019)** — "Multibatch TMT Reveals False Positives, Batch
  Effects and Missing Values,"
  [PMC6773557](https://pmc.ncbi.nlm.nih.gov/articles/PMC6773557/). Detected
  Y-chromosome peptides in female channels, demonstrating reporter interference
  empirically. This is the canonical demonstration.
- **optTMT** (2026) — "optimizing any experimental design to minimize false
  positives caused by TMT reporter ion interference,"
  [Bioinformatics Advances](https://academic.oup.com/bioinformaticsadvances/article/6/1/vbaf243/8270647).
  A tool exists for designing against exactly this.

So do not present tag interference as a discovery. **Present OSD-462 as an
instance of the failure mode Brenes documented and optTMT was built to prevent** —
condition perfectly aliased with channel block, no cross-plex swap. Citing
established methodology as the standard the dataset fails is stronger than
claiming a finding.

#### Library-preparation discordance: covered

Protocol comparisons on the same samples report as little as **17–20 % overlap in
differentially expressed genes** between preparations
([PMC3747248](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3747248/)); total-RNA
versus poly(A) capture differences are well characterised
([PMC4620295](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4620295/)).

The OSD-462 sign flips (−0.09 / +0.98 / −1.16 on the same 20 animals) are
therefore an *expected* magnitude of discordance, not an anomaly. Report them as
a dataset-specific caution with the prior literature cited, and drop the framing
that this is a novel observation about estimand definition. The estimand point is
still correct — it is just a known correct point.

#### What is genuinely unaddressed

- **No papers surfaced** documenting metadata errors or reuse limitations in
  GeneLab/OSDR specifically. ISSOP exists as the standardisation consortium
  ([NAR 2025](https://academic.oup.com/nar/article/53/D1/D1697/7903386)) and is
  the natural audience.
- **The Y65/Y68 residue misindexing and the co-modified peptide problem are
  specific factual corrections**, not methodological claims. Nothing in the
  literature covers them because they are properties of one workbook.

**This is the strongest surviving item in the entire portfolio, precisely because
its value does not depend on novelty.** A factual correction to how a reused
public dataset is being interpreted is worth publishing even if every statistical
technique in it is thirty years old.

---

### 5. Revised portfolio

| Product | Genre | Novelty required | Status |
|---|---|---|---|
| **A. OSD-462 data note / matters arising** | Data note, comment, or preprint + OSDR curation ticket | **None** — factual corrections | Recommended. Mostly written. |
| **B. Reanalysis case study** | Reproducibility / reanalysis case study | Low — the contribution is the completeness of the audit trail | Recommended. Assets exist. |
| **C. Rewiring-pipeline cautionary note** | Tutorial / perspective | Low — synthesis of known results | Optional, cheap, genuinely useful. |
| **~~D. New methods paper~~** | — | High, and absent | **Drop.** |
| **~~S1 simulation~~** | — | High, and absent | **Drop**, or reduce to one figure in C. |

**Product B is the one worth thinking hardest about.** Its pitch is not "here is
a new method" but: *here is what happens when every recommended control is
applied to one heavily reused public dataset — the headline claim fails four
independent ways, and here is the complete decision record, including the twelve
prior versions and their dated falsifications.* There is an audience for this;
the small-cohort replicability literature
([PLOS Comp Biol 2023](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1011630))
exists because people want it. And almost nobody can supply what you can: a
versioned trail of claims that were made, tested and retracted by the same
author.

LayerScore survives inside B as the layer-localisation component, citing QuEStVar
as the framework it applies.

### 6. What this saves

Dropping S1 removes 6–10 weeks of simulation whose two headline results were
already published in 2012 and 2020. The surviving portfolio needs writing, not
computation, and the one analysis still worth running is the within-block
reporter-position diagnostic — days, not weeks.

### 7. Caveat on this verdict

Roughly twelve searches, not a systematic review. Items marked **covered** rest
on named papers that clearly do the thing; I would not expect those to reverse.
Before submitting anything, run forward-citation searches from QuEStVar,
Franks 2017, Upadhya 2022, the 2012 pathway-power paper, the 2020
curated-vs-derived comparison, Brenes 2019 and optTMT. If a systematic search
turns up a paper that already does the OSD-462 residue audit, the portfolio
collapses to product C — but that is unlikely, since it requires someone to have
opened that specific workbook with that specific question.

<a id="analysis-triage-and-network-reframe-2026-07-29"></a>

> **Source:** `docs/ANALYSIS_TRIAGE_AND_NETWORK_REFRAME_2026-07-29.md` · **Status:** historical

## Analysis triage, and what network methodology can legitimately ask

**Date:** 2026-07-29
**Companion to:** `V13_INDEPENDENT_REVIEW_AND_PATH_FORWARD_2026-07-29.md`

Two questions: (1) is the proposed Tier 1–4 compartment battery worth running,
and (2) given the information bound, how does one form real questions with
network methodology?

---

### Part 1 — Triage of the proposed battery

#### Tier 1: do not run

Every Tier 1 item — podocyte, fibroblast, endothelial, TAL, principal,
intercalated, and the full frozen compartment comparison — terminates at the
same sentence: *annotation enrichment inside a tag-aliased contrast*. The
battery is well designed. That is the problem: you could execute all of it
cleanly, get an unambiguous winner, and still not be able to write a biological
claim, because the controls address selection and observability while the
blocking failure is design (flight ≡ channels 129N–131N in both plexes) and
attribution (parent protein ≠ cell of origin).

The complete frozen compartment comparison has in any case already been run
(`primary_compartment_enrichment.tsv`) and re-run under intensity matching
(`run_20260729_v13_intensity_confound_audit/`). Repeating it with more
sensitivities does not change what it is.

#### One item is degenerate — check before spending a day on it

**Direction-reversal control.** For the primary gene statistic
\(G_g=\operatorname{median}_s(-\hat\beta_s)\), the flight-increased score is
\(\operatorname{median}_s(\hat\beta_s)=-G_g\) exactly. The balanced within-plex
permutation set is closed under global label flip, so the null is symmetric
about zero and \(Z'_g=-Z_g\) exactly. The competitive set statistic is linear in
\(Z\), so the reversed statistic is exactly the negative of the forward one:
podocyte would be −1.11, fibroblast −0.71. The control cannot fail and tests
nothing.

It *is* informative for `one_sided_maxmean`, which treats the two tails
asymmetrically. If you run a direction-reversal control, run it there only.

#### Four items worth running — but as evidence for the data-quality note

These do not license a biological claim. They characterise the artefact, which
is what product A needs.

**1. Reporter-position diagnostics — highest-value analysis remaining.**

There is a clean, unconfounded version of this that the plan does not state.
Within each treatment block, the five reporter channels hold five *biologically
exchangeable* animals of the same group. So a systematic trend across channel
position **within a block** is a pure tag-position effect with no biological
confound at all.

Concretely:

- For each of the three blocks (baseline 126–128C, flight 129N–131N, ground
  131C–133C), regress per-site log signal on within-block channel index.
- Do this separately for both plexes and both modalities (protein and
  phosphosite), so you have six independent estimates of the same nuisance
  slope.
- Test whether the within-block slopes agree in sign and magnitude.
- If they do, extrapolate the fitted positional trend across the block boundary
  and compute how much of the observed flight-minus-ground difference the
  positional effect alone would produce.

That last number is what makes the note citable rather than a complaint: it
converts "condition is aliased with tag position" from a design observation into
a measured effect with a magnitude and an uncertainty. Either outcome is worth
publishing — a detectable slope bounds the flight effect; a null slope is an
honest statement that the aliasing has no measurable magnitude at this depth,
which is genuinely useful to anyone reusing OSD-462.

Pair it with the intensity gradient already measured
(Spearman −0.63 official-scaled vs −0.14 summed S/N): both are properties of the
processed workbook that downstream users will hit silently.

**2. Protein-class control.** Build a cytoskeleton/adhesion/contractile set and
run it through the identical pipeline alongside the compartment sets. The
podocyte set (Synpo, Magi2, Iqgap2, Myo1e, Parva, Nck2, Pak1, Ablim3, Tmod3,
Mtss1) and the fibroblast set (Acta2, Myl9, Tagln, Cnn1, Myh11, Tpm2) are
cytoskeleton-dominated; the proximal-tubule set, at the opposite end of the
ranking, is metabolic enzymes and solute carriers. If a protein-class set beats
every compartment set, the compartment axis is a protein-class axis and every
compartment framing dies in one line. Cheap, and decisive either way.

**3. Restricted versus broad marker stratification.** One pass over the existing
sets. Feeds the note directly.

**4. Leading-edge coherence.** Already largely visible in
`leading_parent_gene_matrix.tsv`. Write it down rather than re-derive it.

#### Skip

- NCC regulatory versus non-regulatory features — moot; the residue identities
  were wrong and no isolated canonical phosphoform qualified.
- Phosphoform-quality ladder, alternative parent-gene statistics,
  leave-one-gene-out, centred versus uncentred — all already in the exact run.
- Baseline as a biological validation group — already correctly rejected. Its
  only use is as a third channel block in diagnostic (1).

---

### Part 2 — Network methodology after the information bound

#### The bound is right; its own §10 is undersold

The note is correct and I would not change the theory. Theorem 3 is exactly
right, Proposition 2 is a sharp and useful observation, and Proposition 3 is a
practical calculation that most people never do.

But it files the important thing under "caveat." Theorem 3 is a statement about
*information about \(Y\)*. Almost no analysis is limited by information — it is
limited by **power at fixed \(n\)**, which is a bias–variance question, not an
information question. §10 is where all the legitimate action is, not a footnote
to §9.

#### Proposition 4 is the reframe

Proposition 4 says that a contrast on a linear network summary *is* a
differential-expression test on the composite feature \(Xw\). Read positively
rather than negatively, this means:

> The entire content of "network methodology" is the choice of \(w\).

So the well-posed question is never "does the network know something \(X\)
doesn't." It is:

> Is there a weight vector \(w\) that I could not have written down without the
> network, and does it concentrate power on a class of alternatives I actually
> care about at \(n=5\)–\(10\)?

That is answerable, falsifiable, and it is a methods question rather than a
biology question.

#### Three regimes for \(w\)

| Regime | Capped by Thm 3? | Examples | Verdict |
|---|---|---|---|
| \(w=f(X)\) — network estimated from the same matrix | **Yes**, and worse in practice | LIONESS, node2vec on the co-expression graph, direct differential correlation, rewiring cosines | Dead. Prop 1, Lemma 1 and the §5 circularity explain precisely why v1–v2 failed. Do not revisit. |
| \(w=f(Z)\), \(Z\) external | **No** | Pathway/regulon graphs, kinase–substrate priors, cell-type atlases, interactome propagation | Legitimate. This is what v11–v13 have actually been doing without calling it network methodology. |
| \(w=f(X_{\text{other}})\) — structure from a *different* matrix | **No**, w.r.t. the \(X\) being tested | Grey60 defined in ground-control animals and tested in flight; module defined in cohort A, tested in cohort B | Legitimate, and the one positive result in this repository has exactly this shape. |

The third row is the sleeper. A module estimated in one cohort is not a function
of the cohort you evaluate it in, so the bound does not apply to the transfer
test. `run_20260701_sf_classifier/` already contains leave-one-cohort-out AUC by
panel, random-panel nulls, and a negative control — the machinery for this exists
and was built for a different purpose.

#### Four question templates that survive the theorem

1. **Transfer.** Is structure estimated in condition/cohort A predictive in
   held-out B, beating random panels matched on size, expression and detection?
   Non-circular by construction; the estimand is stated cleanly; a negative
   answer is a result. Grey60 preservation (\(Z_{\text{summary}}=20.6\)) is a
   weak version of this — the strong version asks whether a GC-defined module
   *predicts the direction* of the flight response in a cohort it was never
   fitted on.

2. **Power / estimand (simulation).** For which classes of alternative does a
   fixed external \(w\) beat gene-wise testing at \(n=5\)–\(10\)? Sparse
   large-effect alternatives favour DE; dense weak low-rank alternatives favour
   a good \(w\); a wrong \(w\) is worse than DE everywhere. Proposition 1 is the
   negative half of this analysis. The positive half — where the crossover
   actually is — is unwritten and is a real contribution.

3. **Organisation / constraint.** Given an external graph \(G\), is the observed
   DE vector *smoother on \(G\)* than a degree- and expression-matched null?
   This does not ask the network to discover anything; it asks whether the
   response is localised in the interactome or diffuse. It uses external \(Z\),
   so the bound does not bite, and a diffuse answer is publishable and
   interesting.

4. **Design.** Which nodes or segments would most reduce uncertainty about a
   module state if measured? Honest because it makes no claim about existing
   data, and it is the correct foundation for the "next experiment" section of
   any of these manuscripts.

#### The concrete recommendation

`network_information_bound.pdf` is about 90 % of a publishable methods note, and
this repository already contains its empirical companion: a real dataset in
which the network features were run properly, evaluated leakage-safely, and
failed to beat an expression baseline. Theorem 3 predicts that failure; the
classifier run measures it.

A note consisting of (i) the bound and its chain of propositions, (ii) the
measured failure with leave-one-cohort-out evaluation and matched random-panel
nulls, and (iii) a small simulation locating the crossover point from template 2,
is a genuine contribution. Negative methods results accompanied by a theorem
explaining them are rare, and this one closes the loop back to the question the
repository was started to answer.

It is arguably a stronger standalone than the LayerScore note, and the two
merge naturally: both are about what a derived statistic can and cannot carry.

#### Have these already been tried?

Partly, and it is worth being precise about which part. The \(w=f(X)\) versions
were tried in the original draft and v2 and failed. What has *not* been done is
the reframing: treating that failure as the result, rather than as a setback on
the way to a biology paper. The theory that explains the failure was written in
June 2026, after the fact, and has never been connected back to the empirical
run that demonstrates it.

---

# Part: Correspondence

<a id="email-to-casaletto-draft"></a>

> **Source:** `docs/email_to_casaletto_draft.md` · **Status:** draft correspondence

## email to casaletto draft

**Subject:** A kidney spaceflight manuscript I've been developing — would value your read

Hi Dr. Casaletto,

I hope you're doing well. Separate from the RR9/SANS work, I've spent the past year developing a project of my own — a multi-omics reanalysis of the spaceflight mouse kidney that started from the public RRRM-2/OSD-771 dataset and has since grown into a full manuscript. I wanted to ask whether you think it's worth pursuing toward publication, and to get your read on it.

The short version: using the public mouse-kidney spaceflight datasets — including the matched RR-10/OSD-462 multi-omics from the Cosmic Kidney Disease study (Siew et al. 2024) — I find that the spaceflight kidney transporter signal isn't carried by transcript or total-protein abundance but at the regulatory phosphorylation of NCC and its WNK–SPAK/OSR1 kinases. The bulk-RNA response (matrix/endothelial remodeling, lower DCT/NCC-WNK transport) recurs across cohorts but doesn't propagate to protein. When I rank the parent genes of flight-suppressed phosphosites against an external DCT1/DCT2 single-nucleus prior, the suppression concentrates at distal-nephron subtype extremes — most robustly a DCT2/CNT-leaning bin, which would broaden the phenotype beyond the canonical NCC/DCT1 axis. An unbiased kinome-wide screen independently recovers the WNK arm.

Given our back-and-forth on the SANS notebooks, you'll appreciate that I tried to keep it tight on the methods: the analysis tiers are fixed before the flight contrasts, there's no outcome-based selection feeding the enrichment, and the whole thing is reproducible — figures and headline numbers regenerate from versioned run artifacts. I've also tried to be careful about what the data can't say: it's all public-data reanalysis, the phosphoproteomics is whole-kidney (so this is parent-gene prioritization, not cell-resolved localization), and I treat the result as hypothesis-generating, with segment-resolved phosphoproteomics as the proposed next experiment.

I'd really value your judgment on a few things:

- Whether the central result — the phosphorylation-layer transporter signal and the broadened DCT2/CNT reading — is novel and solid enough to take toward publication.
- What you'd prioritize to make it publisher-ready, and whether a venue like *npj Microgravity* or *Life Sciences in Space Research* seems like the right fit.
- Whether you'd be willing to look at the draft (and the repo) when you have a chance.

I've attached the manuscript, and I'm glad to share the repository. No rush at all — I really appreciate any time you can give it.

Best,
Ibrahim
