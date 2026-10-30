# Clinical renal axes and the podocyte layer (Workflow D, current)

Everything about the current headline analysis: the frozen design, primary results, adversarial audits, the K0 structural-specificity outcome as recorded in those reports, and the preregistered G1/G2 follow-ups. The manuscript built from these is `latex_paper/manuscript_v14.tex`.

Consolidated on 2026-10-30: each section reproduces one original document verbatim (headings demoted one level). Originals are recoverable from git at commit `a550d39`; the full old-to-new map is in `docs/01_PROJECT_STATUS_AND_DECISIONS.md`.

## Contents

- **Frozen design and primary decision (2026-08-11)**
  - [Cross-mission clinically anchored renal tissue programs](#clinical-renal-axes-cross-mission-plan-2026-08-11) — `CLINICAL_RENAL_AXES_CROSS_MISSION_PLAN_2026-08-11.md` (frozen plan (retrospective lock))
  - [Cross-mission clinical renal-axis analysis: final decision report](#clinical-renal-axes-decision-report-2026-08-11) — `CLINICAL_RENAL_AXES_DECISION_REPORT_2026-08-11.md` (primary results)
- **Adversarial audits (2026-08-11)**
  - [Podocyte paper K1–K4 adversarial audit](#podocyte-k1-k4-adversarial-audit-2026-08-11) — `PODOCYTE_K1_K4_ADVERSARIAL_AUDIT_2026-08-11.md` (current)
  - [Strict atlas-selection matching audit of the podocyte RNA result](#podocyte-strict-matching-audit-2026-08-11) — `PODOCYTE_STRICT_MATCHING_AUDIT_2026-08-11.md` (current)
  - [Strongest current-data paper: cross-mission podocyte-associated kidney RNA](#podocyte-cross-mission-paper-blueprint-2026-08-11) — `PODOCYTE_CROSS_MISSION_PAPER_BLUEPRINT_2026-08-11.md` (headline superseded by K0 (see its addendum))
- **Preregistered follow-ups G1/G2 (2026-10-06)**
  - [Preregistration: podocyte-set sensitivities (G1) and recovery persistence (G2)](#clinical-axes-g1-g2-preregistration-2026-10-06) — `CLINICAL_AXES_G1_G2_PREREGISTRATION_2026-10-06.md` (preregistration, locked by commit e574feb (the YAMLs govern))
  - [Podocyte-set sensitivities (G1) and recovery persistence (G2): results](#clinical-axes-podocyte-sensitivities-and-recovery-persistence-2026-10-06) — `CLINICAL_AXES_PODOCYTE_SENSITIVITIES_AND_RECOVERY_PERSISTENCE_2026-10-06.md` (current results)
  - [Deferred: second independent atlas validation of the podocyte marker set (G1 item 9)](#deferred-second-atlas-validation-2026-10-06) — `DEFERRED_SECOND_ATLAS_VALIDATION_2026-10-06.md` (deferred plan (G1 item 9))

---

# Part: Frozen design and primary decision (2026-08-11)

<a id="clinical-renal-axes-cross-mission-plan-2026-08-11"></a>

> **Source:** `docs/CLINICAL_RENAL_AXES_CROSS_MISSION_PLAN_2026-08-11.md` · **Status:** frozen plan (retrospective lock)

## Cross-mission clinically anchored renal tissue programs

**Status:** frozen retrospective targeted analysis  
**Lock date:** 2026-08-11  
**Machine-readable specification:** `config/clinical_renal_axes_cross_mission.yaml`

### Decision

This analysis is worth running. It asks a narrower and more translational
question than “do kidneys rewire,” while retaining a biological rather than a
methods-paper endpoint:

> Which clinically anchored renal tissue programs show directional engagement
> during terminal spaceflight, and which recur across independent mouse
> missions?

The study measures kidney-tissue RNA. It does **not** measure urine or blood
biomarkers, GFR, albuminuria, histologic fibrosis, morphology, or renal cancer.
Accordingly, a positive result can nominate prospective assays; it cannot claim
that urinary KIM-1, NGAL, DKK3, MMP-7, collagen fragments, or albumin actually
changed.

### Why the earlier recurrence numbers are not the answer

Two existing analyses overlap this question but are not valid confirmation.
The v11 recurrence code meta-analyzed genes and then Stouffer-combined gene
statistics, treating correlated genes as inferential replication. The Stage-0
effect-size analysis used animal-level scores but omitted OSD-462 and OSD-771,
included a live-return cohort with terminal cohorts, used small-sample-poor
meta-analysis, and pooled an invalid OSD-253 control comparison during its QC
gate. The often-quoted matrix `p=7e-4` and fibrosis `g=0.80` are therefore prior
design signals, not confirmatory results.

### Frozen four-axis family

All scores are oriented so positive values indicate the declared adverse tissue
program direction.

1. **Glomerular barrier identity loss.** Lower `Nphs1`, `Nphs2`, `Synpo`,
   `Ptpro`, `Magi2`, and `Wt1`. `Podxl` and `Cd2ap` enter only an expanded
   sensitivity because they are less podocyte-restricted.
2. **Tubular epithelial injury induction.** Higher `Havcr1` and `Lcn2`. Both
   genes must be observable and both are reported individually. `Il18` is
   secondary because epithelial and inflammatory sources vary.
3. **Fibrosis/maladaptive remodeling.** An equal-weight composite of (a)
   higher `Dkk3`, `Mmp7`, `Timp1`, and `Ccl2` plus lower `Egf`, and (b) higher
   collagen/ECM deposition genes. Both subdomains must retain the pooled
   direction.
4. **Distal transport identity loss.** An equal-weight DCT and ASDN transcript
   identity reference. This is transcript abundance, not transport flux or
   WNK-SPAK activity. It is multiplicity-corrected with the biological axes,
   but a distal-only result cannot make the paper a go.

The panels are external to the flight expression contrasts, but the analysis is
not preregistered: prior repository work had already revealed an ECM-like signal
and a heterogeneous distal program. This fact must remain visible in the paper.

### Primary mission family

The terminal synthesis comprises OSD-102, OSD-163, OSD-253, OSD-462, and the
ISS-terminal arm of OSD-771. OSD-253 uses only C57BL/6J animals and estimates
the approximately 25- and 75-day contrasts separately before combining them
within mission. OSD-462 uses wild-type total-RNA data; mRNA and UPX are paired
technical sensitivities. OSD-771 estimates young and old effects separately and
combines them within mission.

OSD-513 and the OSD-771 live-animal-return arm are recovery moderators, not
independent terminal replications. Age, duration, RNA preparation, and control
scenario never count as extra missions.

OSD-253 has an irreducible design caveat: its original ground controls differ
from flight in light-treatment annotation, while the white-light rerun controls
were sequenced in a different run/read-length context. The original same-run
ground control is primary and the white-light rerun is sensitivity. The exact
matched sample cells must pass the coverage diagnostic before inclusion.

### Primary estimator

For each mission, eligible genes are z-scored across the complete frozen
analysis sample set, assigned the frozen biological sign, and averaged within
subdomain. Composite axes average subdomains equally. Flight-versus-ground
effects are Hedges `g`. Age and duration strata are combined inside their
mission before cross-mission analysis.

Mission effects are synthesized using REML random effects, modified
Hartung-Knapp uncertainty, a prediction interval, and explicit heterogeneity.
The primary p-values come from at least 100,000 joint blocked label
permutations. Each permutation preserves OSD-253 duration and OSD-771 age,
recomputes all mission and meta statistics, and records the maximum absolute
statistic over exactly four axes. This creates one family-wise error-controlled
test without pretending that genes are independent cohorts.

#### Label-blind lock amendment

Before calculating any new axis effect, the gene-observability audit showed
that the initially written `CPM >= 1` rule made HAVCR1/LCN2 unavailable in two
missions and removed most low-abundance repair sentinels despite finite OSDR
processed measurements. The rule was changed once, before examining group
directions, to `CPM >= 0.1 in at least half of either arm`. At these library
sizes that still requires roughly 5–15 expected counts. Features remaining near
zero, most notably `Mmp7` in several missions, are excluded mission by mission
and cannot be replaced. This amendment is machine-recorded in the YAML lock.

### Required adversarial checks

- exact contrast-level gene-body coverage and technical-balance audit;
- leave-one-mission and leave-one-gene analyses;
- mean versus median scores and a common-gene-intersection score;
- separate repair and ECM subdomain estimates;
- OSD-462 total-RNA versus mRNA and UPX;
- OSD-253 original versus rerun ground control;
- OSD-771 terminal versus live-return and young versus old;
- flight-versus-vivarium and basal-versus-ground context checks where valid;
- cell-composition adjustment as a different-estimand sensitivity;
- exploratory OSD-462 podocyte phosphoproteomics only if barrier RNA recurs
  without OSD-462.

### Interpretation and stop rule

An axis earns “recurrent tissue engagement” only if it clears the predeclared
family-wise test, small-sample interval, direction, heterogeneity, influence,
and score-definition gates in the YAML specification. The project is a paper
go only if the barrier, tubular-injury, or fibrosis/remodeling axis passes.

If no biological axis passes, this branch is retired. We will not promote an
individual gene, a recovery-only contrast, an uncorrected p-value, or whichever
alternative score looks best.

<a id="clinical-renal-axes-decision-report-2026-08-11"></a>

> **Source:** `docs/CLINICAL_RENAL_AXES_DECISION_REPORT_2026-08-11.md` · **Status:** primary results

## Cross-mission clinical renal-axis analysis: final decision report

Date: 2026-08-11  
Status: completed targeted retrospective analysis  
Primary lock: `config/clinical_renal_axes_cross_mission.yaml`

### Executive decision

The proposed paper—“which clinically anchored renal injury axes recur after
spaceflight?”—is a **no-go as an injury-biomarker paper**. Neither the
HAVCR1/LCN2 tissue-injury panel, fibrosis/maladaptive-repair panel, nor distal
transport panel passed the complete cross-mission evidence standard.

The analysis did reveal one genuinely distinct lead: **bulk-kidney abundance
of highly podocyte-specific transcripts was higher after terminal spaceflight
in four of five mouse missions**. This result survived the frozen
kidney-compartment family, observability-matched random panels, alternative RNA
preparations, mission removal, gene removal, and the flagged OSD-163 mapping-rate
sensitivity.

That lead is not evidence of podocyte injury, improved glomerular filtration,
albuminuria, or barrier failure. Adjustment for a disjoint podocyte-marker
program absorbed the six-gene barrier-core effect. The observable result is
therefore a **broader podocyte-associated tissue-expression shift**, which bulk
RNA cannot separate into altered cell representation, sampling composition,
or coordinated within-podocyte transcription.

The practical decision is:

- Do not convert the current results into a KIM-1/NGAL, fibrosis, DCT, or
  glomerular-disease biomarker manuscript.
- Proceed with a concise cross-mission biological paper centered on the
  podocyte-associated bulk-kidney transcript program.
- Treat direct glomerular histology, cell-resolved expression, ultrastructure,
  and urinary albumin/protein normalized to creatinine as the decisive next
  validation, not as measurements that the present repository contains.

### Question and analysis unit

The frozen question was:

> Which clinically anchored renal tissue programs show directional engagement
> during terminal spaceflight, and which recur across independent mouse
> missions?

The primary terminal-flight synthesis used one mission-level estimate from
each of OSD-102, OSD-163, OSD-253, OSD-462, and OSD-771. Duration strata in
OSD-253 and age strata in OSD-771 were combined within mission and were not
counted as independent studies. OSD-513 and the OSD-771 LAR arm were retained
only as recovery moderators.

Animal-level signed gene scores were calculated before group comparison.
Mission-level Hedges g values were synthesized with REML and modified
Hartung–Knapp uncertainty. The primary family used 100,000 label permutations
within each mission's age/duration exchangeability blocks and maximum-|T|
family-wise error control over the four frozen axes.

The lock is retrospective, not a preregistration. It was created after earlier
repository work had shown ECM-like and distal-transport patterns. The
glomerular and HAVCR1/LCN2 panel results had not been inspected before the lock.
During a label-blind observability audit, the CPM eligibility threshold was
amended from 1.0 to 0.1 before any new group effect was calculated; the reason
is recorded in the configuration.

### Primary results

All scores were oriented so positive values represented the prespecified
adverse direction. Thus, the negative glomerular estimate means **higher**, not
lower, barrier/podocyte-marker expression in flight.

| Frozen program | Pooled Hedges g (mHK 95% CI) | maxT FWER | I² | Decision |
|---|---:|---:|---:|---|
| Glomerular barrier identity loss | -0.716 (-1.361, -0.072) | 0.00180 | 0.0% | Reject “identity loss”; investigate the opposite-direction podocyte-associated shift |
| Tubular epithelial injury (Havcr1/Lcn2) | 0.570 (-0.095, 1.234) | 0.0263 | 8.0% | No-go: permutation signal, but the small-mission mHK interval crosses zero |
| Fibrosis/maladaptive remodelling | 0.311 (-0.732, 1.355) | 0.785 | 62.5% | No-go: null and heterogeneous |
| Distal transport identity loss | -0.153 (-1.319, 1.012) | 0.986 | 68.8% | No-go: null, heterogeneous, and directionally inconsistent |

The prediction interval also crossed zero for the glomerular panel (-1.455,
0.023). This matters: the average effect was coherent in the observed mission
set, but the analysis does not guarantee the same direction in a new mission.

#### Mission-level pattern

- Glomerular adverse-orientation effects were approximately 0.001, -0.981,
  -1.288, -0.913, and -0.413 in OSD-102, OSD-163, OSD-253, OSD-462, and
  OSD-771, respectively. Four missions therefore showed higher podocyte/barrier
  marker abundance; OSD-102 was essentially null.
- Tubular injury was positive in four missions but negative in OSD-163. Neither
  Havcr1 nor Lcn2 had a pooled gene-level interval excluding zero, and Lcn2
  contributed 60.9% of the absolute two-gene signal.
- Fibrosis ranged from -0.715 in OSD-462 to +1.500 in OSD-771. The repair and
  ECM subdomains were each null.
- Distal transport ranged from -1.498 in OSD-462 to +0.719 in OSD-102. Its DCT
  and ASDN subdomains were each null.

These results retire the older gene-wise Stouffer matrix/ECM p=0.0007 as
primary evidence. That analysis treated correlated genes as inferential units;
the animal- and mission-level analysis does not reproduce a general recurrent
fibrosis program.

### Adversarial audit of the podocyte lead

#### Evidence that the signal is real at the annotation level

1. The signed-median result was similar: g=-0.739, mHK CI -1.386 to -0.092,
   maxT FWER=0.00130.
2. The common-observable-gene analysis was identical to the primary result.
3. Adding Podxl and Cd2ap retained the direction and interval exclusion:
   g=-0.704, CI -1.345 to -0.063.
4. Every leave-one-mission estimate retained the direction (-0.579 to -0.855).
5. Every leave-one-core-gene estimate retained the direction and at least 73%
   of the full magnitude. Nphs2 supplied 34.2% of the absolute signed gene
   effect, but removing Nphs2 still gave g=-0.524.
6. Replacing the OSD-462 total-RNA preparation with mRNA or UPX retained the
   result: g=-0.673 and -0.686, with both mHK intervals excluding zero.
7. Using the OSD-253 white-light rerun control retained the direction
   (g=-0.785), although its interval crossed zero (-1.591, 0.021).
8. Residualizing the flagged OSD-163 uniquely mapped-read percentage retained
   the meta-effect: g=-0.684, CI -1.327 to -0.042.
9. Against 10,000 six-gene panels matched on RNA observability, expression,
   variability, and kidney-cell-type breadth, the barrier-core expression
   increase was unusual (two-sided matched-panel p=0.0062). Results were stable
   to matching pools of 20, 50, 100, and 200 candidates per target.
10. In a separately frozen 49-set compartment family, only the
    high-specificity podocyte program passed: g=0.689, mHK CI 0.042 to 1.336,
    maxT FWER=0.0189, I²=0%. Four of five missions were positive.
11. The result survived removal of Nphs1, Nphs2, Synpo, Ptpro, Magi2, and Wt1
    while rerunning a 51-set, 100,000-permutation family: g=0.675, CI 0.027 to
    1.322, maxT FWER=0.0233, I²=0%. Removing Podxl as well produced essentially
    the same result (g=0.676, CI 0.029 to 1.323, FWER=0.0229).
12. Replacing the C57BL/6J OSD-253 arm with its C3H/HeJ arm retained the
    core-disjoint result (g=0.893, CI 0.005 to 1.782, FWER=0.0330), although
    heterogeneity increased to 42.7%. This is a within-mission sensitivity,
    not an additional independent mission.

#### Evidence that limits the biological claim

The six core genes were highly correlated with a disjoint high-specificity
podocyte score within missions (Pearson r=0.77–0.90). In a blocked regression:

| Model | Flight coefficient (mHK 95% CI) | I² |
|---|---:|---:|
| Unadjusted, HC3 | 0.507 (0.131, 0.883) | 0.0% |
| Adjusted for disjoint podocyte proxy, HC3 | 0.070 (-0.440, 0.581) | 76.0% |

This does not prove a compositional artifact: the proxy could represent
podocyte abundance, coordinated podocyte state, or both. It does show that the
six barrier genes do not change specifically beyond the broader podocyte
program. Accordingly:

- allowed: “higher bulk-kidney abundance of a podocyte-associated transcript
  program”;
- not allowed: “podocyte activation,” “podocyte protection,” “barrier
  improvement,” “glomerular injury,” “albuminuria,” or “filtration change.”

An exact-label atlas audit could not supply a strong neighboring-glomerular
negative control. Podocytes occurred in several atlas source studies, whereas
exact glomerular-endothelial, mesangial, and parietal-epithelial labels each
occurred in only one; the high-specificity glomerular-endothelial definition
also fell below the eight-gene evaluability rule. A negative flight comparison
would therefore be weak evidence. General cortical/glomerular sampling remains
an unresolved explanation and is stated as such rather than assigned a p-value.

The result is also secondary in the larger project history. The broad
compartment scan followed the targeted barrier result, and the all-enriched,
broad-enriched, scaffold-excluded, and within-kidney-not-broad podocyte tiers
did not pass the full 49-set family. The high-specificity tier did. That makes
this a strong hypothesis, not a clean confirmatory endpoint.

The matched-panel null is supportive rather than exact. The barrier genes sit
near the extreme of the atlas abundance/specificity distribution, so even their
nearest candidate pools generally had lower atlas expression. Pool-size
stability reduces concern about an arbitrary nearest-neighbour choice, but the
matched p-value should not be described as eliminating all marker-selection
effects.

### Human urine context

OSD-656 cannot validate the mouse result. Its inflammatory urine panel measured
only 4 of the 34 frozen tissue-axis genes: LCN2, CCL2, EGF, and TIMP1. It did not
measure HAVCR1, any of the six barrier-core markers, any ECM gene, or any distal
transport gene.

Relative to each subject's averaged preflight baseline, at R+1:

- LCN2 was higher in all three subjects with an available sample (mean paired
  NPQ delta +1.124).
- CCL2 was higher in all three (mean +1.011).
- EGF and TIMP1 were mixed.

R+45 was mixed. By R+82, CCL2, EGF, and TIMP1 were lower in all four subjects;
LCN2 was lower in three and essentially flat in the fourth.

No p-values were calculated. This is, at most, transient postflight LCN2/CCL2
urine context. It has four crew members, no nonflight control, no inflight
sample, relative NPQ rather than a clinical concentration, and no urine
creatinine correction. Urinary protein and kidney-tissue RNA are not equivalent
measurements.

### Relationship to OSD-462 phosphoproteomics

The earlier podocyte-annotated phosphosite result is not a second validation:

- OSD-462 contributes animals to both the RNA and phosphoproteomic results.
- Whole-kidney parent-protein annotations do not localize a phosphosite to a
  podocyte.
- Condition is aliased with reporter-tag position in the OSD-462 MS design.
- The frozen all-enriched podocyte phosphoproteomic test did not pass its full
  family; selected high-specificity and observability-matched variants did.

It may be reported as exploratory assay-layer context only. P-values should not
be combined, and “independent” or “orthogonal confirmation” is not defensible.

### Direct-measurement availability audit

No available spaceflight cohort currently supplies a direct matched test of the
podocyte/barrier interpretation.

- RR-10/OSD-462 has the same bulk omics used here. Its published morphometry is
  NCC-positive DCT morphometry, not quantitative glomerular or podocyte
  morphometry. Qualitative cleared-kidney imaging reported no obvious gross
  lesion, but that cannot resolve podocyte foot processes or the glomerular
  basement membrane.
- OSD-457 provides bulk kidney RNA and selected systemic measurements, but no
  public albumin/protein urine endpoint, podocyte stain, permeability test, or
  quantitative glomerular morphometry was identified.
- OSD-771 used a right-kidney coronal section for RNA. The public study records
  blood collection but no urine renal chemistry, kidney histology, or imaging
  endpoint.
- OSD-656 lacks albumin, total protein, urine creatinine, cystatin C, nephrin,
  podocin, synaptopodin, and WT1.
- OSD-575 contains human serum chemistry from four Inspiration4 crew and can
  provide filtration context, but eGFR is neither a podocyte measurement nor a
  permeability endpoint.

The Cosmic Kidney study's increased urine Protein:Cr and glomerular capillary
microthrombi came from the separate NSRL22A ground-GCR experiment approximately
six months after radiation exposure. That is useful radiation-model context,
not a spaceflight replication, and it contains no podocyte-specific stain or
ultrastructure.

### What the repository establishes and does not establish

The current evidence supports:

> Across five terminal mouse missions, spaceflight was associated with higher
> bulk-kidney expression of a high-specificity podocyte-associated program; the
> canonical barrier-gene signal was not separable from that broader program,
> and neither podocyte injury nor filtration-barrier dysfunction was measured.

The repository does not establish:

- a recurrent fibrosis/maladaptive-repair response;
- recurrent distal-transport transcript loss;
- a definitive tissue HAVCR1/LCN2 injury response;
- urinary KIM-1, NGAL, albumin, or fibrosis-biomarker changes;
- altered GFR, creatinine, cystatin C, or urine output;
- podocyte number, foot-process architecture, or glomerular permeability;
- AKI, CKD, renal cancer, or a kidney morphological lesion.

### Go/no-go by manuscript concept

| Manuscript concept | Decision | Reason |
|---|---|---|
| Cross-mission clinical kidney-injury axes | **No-go** | No adverse biological axis passed the complete evidence standard |
| Recurrent renal fibrosis/remodelling | **No-go** | Null average, I²=62.5%, and opposite mission effects |
| Tissue NGAL/KIM-1 response | **No-go** | Suggestive direction only; mHK interval crosses zero; two-gene endpoint is Lcn2-heavy |
| Distal nephron transcript adaptation | **No-go** | Null and heterogeneous; does not rescue the NCC paper |
| Podocyte/barrier disease biomarker | **No-go** | No barrier function or injury measurement; core effect is absorbed by broader podocyte identity |
| Recurrent podocyte-associated tissue program | **Go, with a narrow bulk-tissue claim** | Strongest distinct cross-mission result; bulk RNA cannot resolve its cellular meaning |

### Recommended biological paper

The strongest current-data manuscript is:

> **A recurrent podocyte-associated kidney transcript program across five mouse
> spaceflight missions**

Its central claim is higher bulk-kidney abundance of a podocyte-associated
program, not podocyte injury or barrier dysfunction. The full manuscript
architecture and claim boundaries are in
`docs/PODOCYTE_CROSS_MISSION_PAPER_BLUEPRINT_2026-08-11.md`.

The next prospective biological validation should be one direct test of the
podocyte interpretation:

1. **Archived-tissue validation:** quantify WT1-positive podocyte nuclei per
   glomerulus and per tuft area; stain NPHS1/nephrin, NPHS2/podocin, and
   synaptopodin; measure glomerular tuft area and cortical sampling fraction.
2. **Functional barrier assay:** urinary albumin-to-creatinine or
   protein-to-creatinine, ideally during flight and at terminal collection.
3. **Ultrastructure:** electron-microscopy foot-process width/effacement and
   glomerular-basement-membrane measurements.
4. **Cell resolution:** a correctly labelled kidney single-nucleus or spatial
   dataset that distinguishes more podocytes from higher expression per
   podocyte. The currently corrected RRRM-1 single-cell sample labels are
   unknown and cannot be used for this purpose.

The current data are sufficient for the narrow biological paper above. A direct
assay would determine whether the program reflects podocyte number, sampling,
or cell-intrinsic state and would permit a stronger mechanistic or disease claim.

### Reproducible outputs

- Primary results: `data/results/run_20260811_clinical_renal_axes_cross_mission/primary_meta_results.tsv`
- Mission effects: `data/results/run_20260811_clinical_renal_axes_cross_mission/primary_mission_effects.tsv`
- Age/duration strata: `data/results/run_20260811_clinical_renal_axes_cross_mission/primary_stratum_effects.tsv`
- Complete compartment family: `data/results/run_20260811_clinical_renal_axes_cross_mission/compartment_context_meta_results.tsv`
- Matched-panel audit: `data/results/run_20260811_clinical_renal_axes_cross_mission/barrier_matched_panel_summary.tsv`
- Podocyte-proxy adjustment: `data/results/run_20260811_clinical_renal_axes_cross_mission/barrier_proxy_adjustment_meta.tsv`
- Canonical-core exclusion: `data/results/run_20260811_clinical_renal_axes_cross_mission/disjoint_podocyte_family/compartment_context_meta_results.tsv`
- C3H/HeJ sensitivity: `data/results/run_20260811_clinical_renal_axes_cross_mission/disjoint_podocyte_family_c3h/compartment_context_meta_results.tsv`
- Gene-level coherence: `data/results/run_20260811_clinical_renal_axes_cross_mission/podocyte_gene_coherence_summary.tsv`
- OSD-163 QC adjustment: `data/results/run_20260811_clinical_renal_axes_cross_mission/technical_qc_covariate_sensitivity.tsv`
- OSD-656 context: `data/results/run_20260811_clinical_renal_axes_cross_mission/osd656_urine_context_summary.tsv`
- Figures: `figures/clinical_renal_axes_cross_mission/`
- Provenance manifest: `data/results/run_20260811_clinical_renal_axes_cross_mission/manifest.json`

Main commands:

```bash
venv/bin/python scripts/clinical_axes/run_cross_mission.py
venv/bin/python scripts/clinical_axes/run_sensitivities.py
venv/bin/python scripts/clinical_axes/run_compartment_context.py --permutations 100000
venv/bin/python scripts/clinical_axes/run_compartment_context.py --permutations 100000 --add-podocyte-disjoint-variants
venv/bin/python scripts/clinical_axes/run_podocyte_gene_coherence.py
venv/bin/python scripts/clinical_axes/run_matched_panel_null.py
venv/bin/python scripts/clinical_axes/run_barrier_specificity_adjustment.py
venv/bin/python scripts/clinical_axes/run_osd656_urine_context.py
venv/bin/python scripts/clinical_axes/plot_results.py
```

---

# Part: Adversarial audits (2026-08-11)

<a id="podocyte-k1-k4-adversarial-audit-2026-08-11"></a>

> **Source:** `docs/PODOCYTE_K1_K4_ADVERSARIAL_AUDIT_2026-08-11.md` · **Status:** current

## Podocyte paper K1–K4 adversarial audit

**Date:** 2026-08-11  
**Status:** completed; post-hoc biological and statistical audit  
**Decision:** K1 changes the literature framing, while K2–K4 support retaining
the cross-mission podocyte-associated program as the repository's strongest
current biological paper.

### Executive verdict

| Check | Verdict | Consequence |
|---|---|---|
| K1: what Siew's PODXL/NID1 statement measures | **Mixed, and not urine-only.** The sentence juxtaposes Roscosmos urine proteomics with a separate cross-mission, cross-omic kidney consensus that includes mouse kidney RNA. | Do not claim that Siew saw only urine proteins. Present the new result as a program-level extension and a different mission-level estimand, with gene-level directional discordance noted. |
| K2: later competing claim | **No recurrent spaceflight podocyte-transcript program found** among forward citations screened through 2026-08-11. | The exact cross-mission program claim remains novel, although glomerular observations and individual markers are not novel. |
| K3: force `Podxl` and `Nid1` into the program | **Pass.** The set estimate is essentially unchanged; neither gene is individually negative overall. | The positive program is not concealing a two-gene contradiction. Do not present either gene as an individual discovery. |
| K4: same-tier strict matching | **Pass for the five observed missions.** The result survives common-support trimming and exact blocked-label testing. | The atlas abundance/specificity extreme does not explain the result. Generalization of the target-minus-matched contrast to future missions remains uncertain. |

### K1. Direct read of Siew Fig. 5 and Supplementary Data 3

#### What the prose actually does

The PODXL/NID1 sentence appears inside a paragraph about proteins enriched in
human Roscosmos urine after flight. It then makes a second statement: NID1 and
PODXL were among the most frequently downregulated gene products **across
kidney datasets**, citing Fig. 5 and Supplementary Data 3. These are two
different measurements placed next to one another:

1. postflight human urine-protein abundance; and
2. a pan-mission kidney-tissue gene-product consensus.

The Fig. 5 caption confirms that the ranking score counts nominal Wald
`p < 0.05` direction calls and uses only kidney-specific transcriptome and
proteome datasets in the score. Epiproteomic, epigenomic, plasma, and exosome
datasets are shown only for visual comparison. Therefore the downregulation
statement is neither a Roscosmos-urine result nor a cross-species visualization
artifact.

#### Direct categorical calls

Reading the Fig. 5 heatmap directly:

| Gene | Kidney-tissue calls contributing to the reported pattern | Supplementary Data 3 score |
|---|---|---:|
| `NID1` | Down in the BNL-3 kidney proteome and in mouse kidney RNA from RR-10, RR-23, RR-7 C3H at 75 days, and RR-7 C57 at 75 days | -25: five down, zero up |
| `PODXL` | Down in mouse kidney RNA from RR-7 C3H at 25 days, RR-10, MHU-3, RR-7 C3H at 75 days, and RR-7 C57 at 75 days; up in two mouse kidney proteomic columns | -21: five down, two up |

Supplementary Data 3 does not contain the per-dataset matrix; it contains the
gene-product consensus and score. Its Notes sheet defines the score as the
direction sum multiplied by the number of observed sets. `NID1` is row 3 of
the Downregulated sheet and `PODXL` is row 7.

#### Correct interpretation against the present analysis

There is a real gene-level directional discrepancy with some of the same
missions, particularly RR-7/OSD-253. It is not, however, a contradiction
between like-for-like endpoints:

- Siew's display is a vote-count of nominally significant categorical calls
  across proteomic and transcriptomic datasets;
- the present primary endpoint is a continuous, 158-gene, animal-level
  expression score, followed by one effect per mission and blocked-label
  permutation; and
- the present gene-specific confidence intervals for `Podxl` and `Nid1` both
  include zero.

The manuscript should therefore say that prior work reported categorical
downregulation of individual PODXL/NID1 gene products, whereas the current
analysis identifies a broader recurrent podocyte-associated RNA program. It
should not advertise a correction of Siew, and it should not describe Siew's
observation as urine-only.

Primary source: [Siew et al. 2024](https://www.nature.com/articles/s41467-024-49212-1).

### K2. Forward-citation search

Forward citations to Siew 2024 and Finch/da Silveira 2025 were enumerated with
Crossref, OpenAlex, and Semantic Scholar on 2026-08-11. After version-pair
deduplication, 51 distinct Siew-citing publications were screened by title and
abstract; available full text was searched for `podocyt*`, `glomerul*`,
`PODXL`, `NID1`, `NPHS1`, `NPHS2`, and `SYNPO`. The three forward citations to
Finch/da Silveira were also screened.

No publication was found that reports recurrent elevation of a
high-specificity podocyte-associated bulk-kidney transcript program across
independent mouse spaceflight missions. Relevant neighboring findings remain:

- Siew's individual PODXL/NID1 and GCR glomerular observations;
- Finch/da Silveira's flight-downregulated `Wnt11` and discussion of
  glomerular development, without a podocyte-cell program claim;
- GCR-associated endothelial injury/thrombotic microangiopathy; and
- hindlimb-unloading glomerular morphology, which is simulated microgravity
  rather than flight and does not report a podocyte transcript program.

This is a targeted forward-citation audit, not proof that no uncited or
unindexed work exists. The precise novelty claim remains defensible as of the
search date.

Key sources: [Siew et al. 2024](https://www.nature.com/articles/s41467-024-49212-1),
[Finch/da Silveira et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11937539/),
and [Hoorn and Gameiro 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11630797/).

### K3. PODXL/NID1 forced-gene sensitivity

`Podxl` was already a member of the 157-gene high-specificity podocyte set;
`Nid1` was added. Both genes passed the frozen `0.1 CPM` eligibility rule in
every flight and control sample set across all five missions.

| Set | Pooled Hedges g | mKH 95% CI | mKH p | Blocked empirical p | Two-set maxT p | I2 |
|---|---:|---:|---:|---:|---:|---:|
| Original 157 genes | 0.6890 | 0.0416 to 1.3364 | 0.0418 | 0.00088 | 0.00091 | 0% |
| Forced 158 genes | 0.6859 | 0.0383 to 1.3335 | 0.0424 | 0.00097 | 0.00100 | 0% |

The two-set maxT value is a sensitivity-family calibration; it does not replace
the original 49-set compartment-family FWER of 0.0189.

#### Individual genes

| Gene | OSD-102 | OSD-163 | OSD-253 | OSD-462 | OSD-771 | Pooled g (mKH 95% CI) | Direction count |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Podxl` | -0.466 | 0.872 | 0.739 | 0.098 | 1.302 | 0.511 (-0.335 to 1.357) | 4 positive / 1 negative |
| `Nid1` | -0.378 | 0.086 | 0.857 | -0.529 | 1.975 | 0.389 (-0.887 to 1.666) | 3 positive / 2 negative |

Neither gene is an individually supported discovery; `Nid1` is notably
heterogeneous (`I2 = 72.7%`). The hypothesized failure mode—both genes negative
while the program is positive—did not occur.

Artifacts:

- `scripts/clinical_axes/run_podocyte_podxl_nid1_sensitivity.py`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/podxl_nid1_forced_sensitivity/`

### K4. Strict same-atlas-tier matched audit

The stricter audit used 142 podocyte markers observable in every mission and
543 non-podocyte genes selected by the identical frozen high-specificity atlas
rule. Matching used seven flight-label-blind variables spanning bulk
abundance/variance, atlas abundance, specificity, source-study detection, and
kidney-compartment breadth.

#### Balanced random panels

For both 10-nearest and 25-nearest candidate pools, 10,000 unique 142-gene
panels were retained only when every aggregate covariate imbalance was at most
0.25 robust SD. The target estimate was `g = 0.6926` (mKH 95% CI 0.0443 to
1.3409). No random panel was as extreme by estimate or absolute t statistic;
the finite-simulation p was `(0 + 1) / (10,000 + 1) = 0.000100`.

#### Optimal one-to-one contrast and common support

| Target definition | Genes | Target-minus-matched g | mKH 95% CI | mKH p | Blocked empirical p | Two-scheme maxT |
|---|---:|---:|---:|---:|---:|---:|
| Full common-observable | 142 | 0.5420 | -0.1654 to 1.2495 | 0.1005 | 0.01480 | 0.01665 |
| q95 common-support trim | 133 | 0.5003 | -0.2225 to 1.2232 | 0.1270 | 0.02641 | 0.02956 |

The q95 trim removed `Asic2`, `Ceacam2`, `Magi2`, `Nphs2`, `Opcml`, `Srgap1`,
`Tdrd5`, `Thsd7a`, and `Wt1`. Mean imbalance after trimming was at most 0.142
robust SD across all seven variables.

Thus K4 passes for the observed missions. The mKH interval on the
target-minus-matched contrast still crosses zero, so the contrast is not shown
to generalize across a wider population of future mission designs. The control
pool is also endothelium-heavy: endothelial genes supplied 81 of 133 trimmed
matches. This arose from the frozen tier sizes and covariate proximity rather
than flight outcomes, but it remains a limitation.

Detailed report: `docs/PODOCYTE_STRICT_MATCHING_AUDIT_2026-08-11.md`.

### Manuscript consequence

The strongest defensible paper remains:

> **A recurrent podocyte-associated kidney transcript program across five
> mouse spaceflight missions**

The lead claim should be limited to higher bulk-kidney abundance of an
atlas-defined podocyte-associated RNA program across the five analyzed terminal
missions. The paper must not infer podocyte injury, protection, number,
filtration-barrier failure, albuminuria, or a urinary biomarker.

The Siew relationship should be written as follows:

> Prior pan-omic work placed PODXL and NID1 among recurrently downregulated
> kidney gene products and also detected postflight urinary changes in their
> proteins. Here, a continuous animal-level synthesis across five mouse
> missions identified a broader podocyte-associated tissue-RNA program whose
> average abundance was higher after flight; neither PODXL nor NID1 alone was
> a significant cross-mission effect.

That sentence acknowledges the direct overlap without manufacturing either an
agreement or a clean contradiction.

### Verification

```bash
venv/bin/python -m pytest -q \
  tests/test_clinical_axes_statistics.py \
  tests/test_clinical_axes_integration.py \
  tests/test_clinical_axes_matching.py
```

Result: **15 passed**.

<a id="podocyte-strict-matching-audit-2026-08-11"></a>

> **Source:** `docs/PODOCYTE_STRICT_MATCHING_AUDIT_2026-08-11.md` · **Status:** current

## Strict atlas-selection matching audit of the podocyte RNA result

**Date:** 2026-08-11  
**Status:** post-hoc adversarial sensitivity  
**Question:** does the five-mission high-specificity podocyte result disappear
when the comparison genes are required to occupy the same atlas
abundance/specificity stratum?

### Verdict

**K4 passes. The support does not collapse under the stricter reference.**

The stricter audit is stronger than the earlier six-gene all-gene matched
panel null in two ways:

1. every comparator gene was selected by the same frozen
   `high_specificity` atlas rule as the podocyte markers; and
2. matching directly included the atlas variables used to create that tier,
   as well as flight-label-blind bulk-expression abundance and variance.

The result remains a bulk-kidney podocyte-*associated* expression result. This
audit does not distinguish cell representation, tissue sampling, or
within-podocyte regulation.

### Frozen target and candidate pool

- Target: the 142 `podocyte__high_specificity` genes observable in all five
  primary terminal missions.
- Candidates: 543 genes from the other frozen high-specificity kidney
  compartments that were also observable in all five missions.
- No flight label or flight-effect estimate entered target filtering,
  candidate filtering, matching, or common-support trimming.
- Matching variables:
  - median VST abundance across missions;
  - median log VST variance across missions;
  - log podocyte/target-compartment atlas CPM;
  - log maximum non-target-compartment CPM;
  - log2 target-to-maximum-other specificity;
  - target-compartment source-study detection fraction; and
  - number of non-target compartments in which the gene was detected.

### Analysis 1: balanced same-tier random panels

For every podocyte target gene, candidate pools were restricted to its 10 or
25 closest other-compartment high-specificity markers. Every random panel had
142 unique genes. A panel was retained only when its mean differed from the
target by no more than 0.25 robust standard deviations on **every** matching
variable.

| Candidate pool | Accepted panels | Acceptance | Target g | Target mKH 95% CI | One-sided p | Two-sided p | t-based p |
|---|---:|---:|---:|---:|---:|---:|---:|
| 10 nearest | 10,000 | 52.8% | 0.6926 | 0.0443 to 1.3409 | 0.000100 | 0.000100 | 0.000100 |
| 25 nearest | 10,000 | 9.79% | 0.6926 | 0.0443 to 1.3409 | 0.000100 | 0.000100 | 0.000100 |

No sampled same-tier panel reached the observed target estimate or absolute
t statistic. The reported Monte Carlo value is therefore
\((0+1)/(10{,}000+1)\), not zero.

For the 10-neighbour audit, mean target-to-panel imbalances ranged from 0.011
to 0.213 robust SD in absolute value, and the enforced maximum was 0.250. The
largest residual mean differences were lower specificity (-0.213), lower
atlas target-compartment abundance (-0.181), higher bulk variance (0.168), and
higher bulk abundance (0.161) among matched panels.

### Analysis 2: one-to-one optimal same-tier contrast

A separate analysis selected a single minimum-total-distance comparator for
each target, without replacement. It then tested the within-animal difference
between the podocyte panel score and its matched comparator by 100,000
flight-label permutations within the declared mission strata.

| Target definition | Genes | Target-minus-matched g | mKH 95% CI | mKH p | Blocked empirical p | maxT across two schemes |
|---|---:|---:|---:|---:|---:|---:|
| Full common-observable tier | 142 | 0.5420 | -0.1654 to 1.2495 | 0.1005 | 0.01480 | 0.01665 |
| q95 common-support trim | 133 | 0.5003 | -0.2225 to 1.2232 | 0.1270 | 0.02641 | 0.02956 |

For the stricter common-support analysis, a target was retained only if its
nearest non-podocyte candidate distance was no greater than the 95th
percentile of cross-compartment nearest-neighbour distances among candidate
markers. This removed nine unusually difficult-to-match targets:
`Asic2`, `Ceacam2`, `Magi2`, `Nphs2`, `Opcml`, `Srgap1`, `Tdrd5`, `Thsd7a`,
and `Wt1`.

After trimming, absolute panel-mean differences were at most 0.142 robust SD
across all seven variables. The largest assigned pair distance was 1.625. The
q95 rule is a target-overlap rule rather than a hard pairwise caliper; the
one-to-one constraint can assign an individual pair slightly beyond the
1.567 target-overlap threshold.

The q95 target-minus-comparator contrast was positive in OSD-102, OSD-163,
OSD-253, and OSD-462 and negative in OSD-771. Thus the observed-mission label
test supports selectivity, whereas the mKH interval does not establish that
the target-minus-comparator contrast generalizes to a wider population of
future missions.

### Remaining limitations

- This was designed after the podocyte result was known and is a sensitivity
  analysis, not prospective confirmation.
- The available same-tier pool is itself unbalanced: endothelial markers are
  the largest category and supplied 81 of 133 q95 optimal matches. That is a
  consequence of covariate proximity and frozen tier sizes, but it means the
  comparator is not a uniformly balanced mixture of kidney compartments.
- Nine podocyte targets, including `Nphs2`, `Magi2`, and `Wt1`, lacked q95
  common support. The positive result after removing them is reassuring, but
  no matching procedure can invent overlap where the reference contains
  none.
- Random-panel p values are annotation-null sensitivities. The blocked
  animal-label test of the target-minus-matched score is the stronger
  inferential result.

### Reproduction

```bash
PYTHONPATH=. venv/bin/python scripts/clinical_axes/run_strict_podocyte_matching_audit.py
PYTHONPATH=. venv/bin/pytest -q tests/test_clinical_axes_matching.py tests/test_clinical_axes_statistics.py tests/test_clinical_axes_integration.py
```

Machine-readable outputs are under
`data/results/run_20260811_clinical_renal_axes_cross_mission/strict_podocyte_matching/`.

<a id="podocyte-cross-mission-paper-blueprint-2026-08-11"></a>

> **Source:** `docs/PODOCYTE_CROSS_MISSION_PAPER_BLUEPRINT_2026-08-11.md` · **Status:** headline superseded by K0 (see its addendum)

## Strongest current-data paper: cross-mission podocyte-associated kidney RNA

> **Addendum 2026-10-06.** Superseded on the headline by K0 (shared structural drift with a podocyte-leaning
> tail; bounded observation). The sensitivities this blueprint listed as complete had been run on the 4 axes and
> the 6-gene barrier core; they have now been run on the 157-gene set. See
> `docs/CLINICAL_AXES_PODOCYTE_SENSITIVITIES_AND_RECOVERY_PERSISTENCE_2026-10-06.md`.

Date: 2026-08-11  
Decision: **proceed as the strongest current-data biological manuscript**  
Scope: five terminal mouse spaceflight missions; bulk kidney RNA  
Not in scope: a methods paper, clinical biomarker prediction, AKI/CKD diagnosis,
or a mechanistic claim about podocyte injury

### Recommended title

> **A recurrent podocyte-associated kidney transcript program across five mouse spaceflight missions**

Acceptable more conservative alternative:

> **Cross-mission mouse kidney transcriptomics identifies a podocyte-associated expression shift after terminal spaceflight**

### One-sentence paper

Across five terminal mouse missions, flight kidneys showed higher abundance of
a high-specificity podocyte-associated transcript program, while prespecified
tubular-injury, fibrosis/maladaptive-repair, and distal-transport programs did
not recur; bulk tissue cannot determine whether the podocyte-associated shift
reflects cellular representation, kidney sampling, or coordinated
within-podocyte transcription.

### Why this is the strongest surviving paper

This result is stronger than the repository's other candidate stories because
it combines:

1. five distinct terminal-flight studies rather than one assay or one mission;
2. one biological animal as the analysis unit and one estimate per mission;
3. blocked whole-pipeline label permutations with family-wise correction;
4. comparison against a complete frozen kidney-compartment family rather than
   promotion of a hand-picked winning cell type;
5. a moderate pooled effect with a small-mission confidence interval excluding
   zero and no estimated between-mission heterogeneity;
6. recognizable podocyte biology in the gene-level leading edge; and
7. explicit negative results for the tubular-injury, fibrosis, distal-transport,
   Grey60, NCC-novelty, and DCT2-extension alternatives.

The manuscript's novelty is biological: a compartment-associated renal response
that recurs across mouse missions and differs from the tubule-centered story
that motivated the repository. The statistical machinery is support, not the
subject of the paper.

### Prior-art position

Do not claim that podocyte-associated molecules have never been mentioned in
spaceflight kidney work. Direct inspection of the 2024 Cosmic Kidney Fig. 5
shows that its PODXL/NID1 consensus includes nominal direction calls from mouse
kidney RNA as well as kidney proteomics; the accompanying prose separately
notes postflight human urine proteins. That study also reported glomerular
disease-ontology enrichment, while centering its direct spaceflight
interpretation on transport dephosphorylation and nephron/DCT remodeling. A
later RR-1/RR-3 transcriptomic comparison emphasized strain, lipid metabolism,
ECM, and TGF-beta signaling.

A forward-citation audit through 2026-08-11 found no published recurrent
podocyte-transcript program across independent mouse spaceflight missions. The
defensible novelty is therefore the mission-level, compartment-referenced
result: a distributed podocyte-associated RNA program is higher on average
across five terminal mouse missions even though generic fibrosis and
distal-transport transcript programs do not recur. This should be written as a
program-level extension and a different estimand, not as a correction of Siew
or a claim that prior work never examined glomerular biology.

### Exact evidence

#### Primary clinically anchored family

All four scores were oriented so positive values represented the prespecified
adverse direction. The negative barrier-identity estimate therefore means
higher podocyte/barrier-marker abundance in flight.

| Program | Pooled Hedges g (mKH 95% CI) | maxT FWER | I2 | Result |
|---|---:|---:|---:|---|
| Glomerular barrier identity loss | -0.716 (-1.361, -0.072) | 0.00180 | 0.0% | Opposite-direction podocyte-associated lead |
| HAVCR1/LCN2 tubular injury | 0.570 (-0.095, 1.234) | 0.0263 | 8.0% | Suggestive but fails the small-mission interval criterion |
| Fibrosis/maladaptive repair | 0.311 (-0.732, 1.355) | 0.785 | 62.5% | No recurrent response |
| Distal transport identity loss | -0.153 (-1.319, 1.012) | 0.986 | 68.8% | No recurrent response |

#### Complete kidney-compartment family

Among 49 evaluable compartment-by-specificity sets, only the
high-specificity podocyte program passed the 100,000-permutation max-|T|
family:

- pooled g = 0.689;
- mKH 95% CI = 0.042 to 1.336;
- maxT FWER = 0.0189;
- I2 = 0%;
- four of five mission estimates were positive.

Mission effects were -0.117 (OSD-102), 1.166 (OSD-163), 0.676 (OSD-253),
0.541 (OSD-462), and 1.174 (OSD-771). The prediction interval crossed zero,
so recurrence in a future mission is not guaranteed.

#### Distributed biological coherence

The high-specificity atlas set contained 157 genes; 142 were observable in all
five missions. Of those 142:

- 105 had a positive pooled estimate;
- 69 were positive in at least four missions; and
- 23 were positive in all five missions.

Recognizable podocyte/glomerular machinery near the positive leading edge
included Nphs2, Col4a3, Myo1e, Wt1, Nphs1, Podxl, Crb2, Lmx1b, Mafb, Synpo,
Ptpro, and Plce1. Individual gene p-values are descriptive and must not be
presented as separately corrected discoveries.

#### Essential claim-separation result

The six canonical barrier genes were strongly correlated with a disjoint
high-specificity podocyte score within missions (r = 0.77-0.90). The pooled
flight coefficient attenuated from 0.507 (0.131, 0.883) to 0.070 (-0.440,
0.581) after conditioning on that disjoint score. The result is therefore a
broader podocyte-associated program, not selective regulation of six barrier
genes.

The complete family-wise result remained after removing all canonical barrier
genes. With Nphs1, Nphs2, Synpo, Ptpro, Magi2, and Wt1 removed, pooled g was
0.675 (mKH 95% CI 0.027 to 1.322; max-|T| FWER = 0.0233; I2 = 0%). Removing
Podxl as well gave g = 0.676 (0.029 to 1.323; max-|T| FWER = 0.0229). Cd2ap
was requested for the expanded exclusion but was not a member of the source
high-specificity set. This gate therefore passes: the result is not generated
by the canonical barrier core.

Replacing the C57BL/6J OSD-253 arm with its C3H/HeJ arm also retained the
core-disjoint result (g = 0.893, 95% CI 0.005 to 1.782; family-wise p = 0.033),
although heterogeneity rose to 42.7%. This is a within-mission, post-hoc
cross-strain sensitivity, not a sixth independent mission.

### Manuscript architecture

#### Introduction

Use three short moves:

1. Spaceflight kidney work has emphasized tubular transport, radiation, and
   broad remodeling, but whole-kidney studies span several missions and renal
   compartments.
2. Clinically grounded renal programs provide a finite external biological
   frame: glomerular barrier identity, tubular epithelial injury,
   fibrosis/maladaptive repair, and distal transport.
3. Ask which tissue programs recur across terminal mouse missions, then test
   the lead against a complete kidney-compartment reference.

Do not introduce NCC phosphorylation, DCT2 scoring, Grey60, KSEA, CMap, human
urine, or the twelve-draft project history.

#### Results 1: Expected kidney-injury programs do not recur uniformly

Report all four frozen axes together. This is not a generic negative-results
section; it establishes that the signal is not simply "every kidney injury
program rises after flight." State that tubular injury is suggestive but does
not pass the complete evidence rule, while fibrosis and distal transport are
heterogeneous and null.

#### Results 2: A high-specificity podocyte-associated program recurs

Report the 49-set family, the five mission effects, the pooled estimate,
family-wise p-value, heterogeneity, and prediction interval. Show all renal
compartments so the reader can see that podocytes were not promoted after
hiding a stronger endothelial, fibroblast, immune, proximal-tubule, TAL, DCT,
or collecting-duct result.

#### Results 3: The result is distributed across podocyte machinery

Show gene-direction coherence and a compact leading-edge heat map. Emphasize
the set-level result. Include leave-one-mission, leave-one-gene, median-score,
RNA-preparation, OSD-163 mapping-rate, and matched-random-panel sensitivities.
Make removal of the six- and eight-gene canonical barrier cores the central
adversarial test. Add the PODXL/NID1 forced-gene result and the strict
same-atlas-tier matching audit. State that neither named gene is an individual
cross-mission discovery and that the common-support target-minus-matched
interval crosses zero despite its blocked-label support.

#### Results 4: Bulk RNA leaves cellular representation unresolved

Show the canonical barrier score versus the disjoint podocyte proxy and the
attenuated adjusted estimate. Do not add an inferential comparison with exact
neighboring glomerular compartments using the current atlas. The exact-label
audit found podocytes in several source studies, but glomerular endothelial,
mesangial, and parietal epithelial labels each occurred in only one source
study; the high-specificity glomerular-endothelial set also contained fewer
than eight genes. A negative result for those controls would therefore use
inadequately replicated marker definitions. End with the three unresolved
explanations:

- a larger podocyte RNA fraction or altered podocyte representation;
- cortical/glomerular sampling differences; or
- coordinated cell-intrinsic transcription within podocytes.

Do not select one explanation without direct evidence.

#### Discussion

Lead with the observation, not its caveats: a recurrent, podocyte-associated
bulk-kidney RNA shift was the only compartment result to pass the frozen family.
Then explain why this redirects attention beyond the tubule-centered literature.
State plainly that higher marker abundance is not synonymous with protection,
activation, injury, or increased podocyte number. Finish with one decisive
validation experiment: quantitative podocyte/glomerular histology plus urinary
albumin-to-creatinine or protein-to-creatinine in a future flight cohort.

### Main figures

1. **Five missions and four renal programs.** Cohort schematic plus forest plot
   of the four frozen axes.
2. **Kidney-compartment specificity.** Full compartment-family forest plot plus
   mission-level podocyte estimates.
3. **Distributed podocyte-program coherence.** Leading-edge heat map, gene sign
   counts, and canonical-core exclusion.
4. **Robustness and biological ambiguity.** Leave-one-out/technical sensitivity
   dashboard, disjoint-proxy adjustment, and a minimal interpretation schematic.

### Keep out of the main paper

- OSD-462 phosphoproteomics and NCC/SPAK;
- DCT2/CNT and ASDN phosphosite enrichment;
- Grey60/WGCNA/network topology;
- CMap, IRI spatial projection, dDAVP, aging, and low-potassium analyses;
- OSD-656 human urine proteins;
- live-return/recovery cohorts as if they were an independent time course; and
- the invalid gene-wise Stouffer fibrosis p = 0.0007.

OSD-253 C3H/HeJ and recovery-arm projections may appear as explicitly post-hoc
supplementary context. They must not be counted as additional independent
missions.

### Claim boundaries

#### Supported

> Flight kidneys had higher bulk-tissue abundance of a high-specificity
> podocyte-associated transcript program across five terminal mouse missions.

> The average shift was compartment-selective within the executed frozen
> kidney-atlas family and distributed across many podocyte-associated genes.

#### Not supported

- podocyte injury, protection, activation, hypertrophy, or increased number;
- albuminuria, filtration-barrier dysfunction, altered GFR, AKI, or CKD;
- prediction of a urinary biomarker;
- a selective change in canonical barrier genes independent of the broader
  podocyte-associated program; or
- a mechanism involving microgravity, radiation, hemodynamics, or hormonal
  regulation.

### Submission decision

This is the strongest manuscript available from the current repository and is
worth writing as a concise biological cross-mission paper. The decisive
canonical-core exclusion gate passed. The neighboring-glomerular-cell control
could not be tested credibly with the current reference and therefore remains
a limitation rather than a submission gate:

1. **Passed:** the high-specificity podocyte result retained family-wise support
   after removal of canonical barrier genes.
2. **Passed:** forcing `Podxl` and `Nid1` into the program left the estimate
   essentially unchanged; neither gene was individually significant.
3. **Passed for the observed missions:** strict same-atlas-tier matching and
   q95 common-support trimming retained blocked-label support; the
   target-minus-matched mKH interval crossed zero, limiting future-mission
   generalization.
4. **Not evaluable with the current atlas:** exact glomerular endothelial,
   mesangial, and parietal epithelial identities lack cross-study marker
   replication, so cortical/glomerular sampling remains unresolved.

The title and text must therefore retain "podocyte-associated" and must not
claim a cell-intrinsic or podocyte-specific change.

### Reproducible source outputs

- `data/results/run_20260811_clinical_renal_axes_cross_mission/primary_meta_results.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/compartment_context_meta_results.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/podocyte_gene_coherence_summary.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/podocyte_gene_coherence_meta.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/barrier_proxy_adjustment_meta.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/disjoint_podocyte_family/compartment_context_meta_results.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/disjoint_podocyte_family_c3h/compartment_context_meta_results.tsv`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/podxl_nid1_forced_sensitivity/`
- `data/results/run_20260811_clinical_renal_axes_cross_mission/strict_podocyte_matching/`
- `docs/PODOCYTE_K1_K4_ADVERSARIAL_AUDIT_2026-08-11.md`
- `docs/PODOCYTE_STRICT_MATCHING_AUDIT_2026-08-11.md`
- `figures/clinical_renal_axes_cross_mission/`

---

# Part: Preregistered follow-ups G1/G2 (2026-10-06)

<a id="clinical-axes-g1-g2-preregistration-2026-10-06"></a>

> **Source:** `docs/CLINICAL_AXES_G1_G2_PREREGISTRATION_2026-10-06.md` · **Status:** preregistration, locked by commit e574feb (the YAMLs govern)

## Preregistration: podocyte-set sensitivities (G1) and recovery persistence (G2)

**Locked:** 2026-10-06, by the commit that adds this file together with the two machine-readable
preregistrations below. Every new G1/G2 script refuses to run on real data unless its YAML is committed
and unchanged, and records the YAML's sha256 and the git commit in its manifest.

| File | Governs |
|---|---|
| `config/clinical_axes_podocyte_sensitivities.yaml` | G1 items 1–8 (item 9 deferred) |
| `config/clinical_axes_recovery_persistence.yaml` | G2 recovery/persistence and its margin sweep |
| `config/gene_map_reconstruction.yaml` | the reconstructed gene-ID baseline both depend on |

This document restates the rules for readers. If it and the YAML disagree, the YAML governs.

### Why these analyses, and their status

The 157-gene podocyte high-specificity (HS) result (pooled g = 0.689, mHK 95% CI 0.042–1.336, max-T
FWER 0.0189, 5 terminal missions, 83 animals) was the only one of 49 compartment sets to clear the
family. K0 then showed it is not separable from broad structural drift: the podocyte coefficient
attenuates 0.198 → 0.112 score units (HC3 CI −0.031 to 0.255) after adjusting for the disjoint structural
score. The project's working description is therefore "shared structural drift with a podocyte-leaning
tail", reported as a bounded observation.

- **G1** asks whether that number is robust. The sensitivities the paper blueprint listed as complete
  had actually been run on the 4 clinical axes and the 6-gene barrier core, not on the 157-gene set.
- **G2** asks whether the terminal shift survives live-animal return and Earth recovery.

Both are post hoc relative to the original 2026-08-11 lock and are preregistered here, before any of
their new quantities was computed.

### Gene-ID map baseline (decided before any new computation)

The ~14k id_map behind the 2026-08-11 numbers was not tracked and is lost. A replacement was chosen by a
rule fixed in advance: smallest maximum absolute deviation D from 27 already-published target values,
requiring the published 49-set family.

| Map | D | Evaluable sets | Role |
|---|---|---|---|
| Ensembl 116 minus 9 non-coding symbols (`id_map_reconstructed.tsv`) | 0.00044 | 49 | **baseline** |
| raw Ensembl 116 (`id_map.tsv`) | 0.05238 | 49 | runner-up: reconstruction sensitivity |
| protein-coding only | 0.00243 | 48 | disqualified (family changes) |
| OSDR annotation only | 0.01329 | 48 | disqualified (family changes) |

The nine exclusions were reverse-engineered from two published rows, so agreement on those rows is
partly by construction. Values not used in the fit still reproduce: K0, structural, the disjoint variants,
barrier adjustment and the gene-coherence counts. **Every verdict is computed under both the baseline and
the runner-up map. A verdict that differs between them is reported as "not robust to gene-ID
reconstruction", and the more conservative verdict governs.**

### G1 — sensitivities of the 157-gene podocyte HS set

Default gate: the estimate has the reference's sign AND estimate / reference ≥ 0.50. Reference values are
read from the Phase-0 reproduction run, never typed in.

| Item | Analysis | Gate |
|---|---|---|
| 1 | signed-median scoring across the 49-set family | median pooled estimate > 0 |
| 2 | genes eligible in all five missions | pooled estimate > 0 (equals the K4 strict-matching target, already known: 0.6926) |
| 3 | leave one mission out | all 5 estimates > 0 |
| 4 | gene influence | every leave-one-gene estimate keeps direction with ≥ 50% retention; no gene > 25% of the signed effect |
| 5 | OSD-462 mRNA and UPX preparations | default gate |
| 6 | OSD-253 white-light rerun control | default gate |
| 7 | OSD-163 mapping-rate adjustment (label-blind residualization) | default gate |
| 8 | leave one atlas source study out (8 rebuilds) | default gate for every QC-passing rebuild with ≥ 8 podocyte HS genes; < 8 is NOT_EVALUABLE |
| 9 | second independent atlas | **deferred**; see `docs/DEFERRED_SECOND_ATLAS_VALIDATION_2026-10-06.md` |

The overall label is ROBUST_DIRECTION if items 1–7 all pass, FRAGILE (naming the failing items) if any
fails, and INCOMPLETE if none fails but one is not evaluable. Item 8 decides DEFINITION_ROBUST. The
structural sets and the K0 models are reported as descriptive comparators.

**K0 rule.** Nothing in G1 can upgrade K0. Its verdict rests on the HC3 interval for P1, which crosses 0.
The corrected Freedman–Lane joint permutation is the K0 primary scheme from now on, and the legacy 0.061 is
kept for audit. A corrected family-wise p below 0.05 may be reported only as "P1 is unusual within {P1, S1,
D} under a corrected null, but its interval crosses zero; still a bounded observation."

### G2 — persistence through live return and recovery

**Design.** The primary estimand is within OSD-771 (RRRM-2):

- 40 animals: the ISS-terminal and live-animal-return (LAR) arms, each with its own ground controls, 5
  per arm × age × condition cell.
- Model: `score ~ 0 + arm×age blocks + flight_ISS-T + flight_LAR`, OLS with HC3 errors.
- Inference: Freedman–Lane residual permutation within blocks, 100,000 permutations, the same
  permutation for every set.
- Primary target: podocyte HS. Key secondary: the disjoint structural set and the podocyte − structural
  difference.

The two recovery cohorts are not pooled (k = 2 gives df = 1). OSD-513 is descriptive only.

**Classification, on the margin M = θ_LAR − 0.5·θ_ISS-T:**

| Label | Rule |
|---|---|
| NOT_EVALUABLE_TECHNICAL | the LAR coverage metric is flagged by the frozen QC rule |
| NOT_EVALUABLE_NO_TERMINAL_EFFECT | the HC3 95% CI of θ_ISS-T includes 0, or its sign differs from the pooled terminal estimate |
| PERSISTS | Freedman–Lane one-sided p(M > 0) ≤ 0.05 AND the HC3 90% CI lower bound of M > 0 |
| DECAYS | Freedman–Lane one-sided p(M < 0) ≤ 0.05 AND the HC3 90% CI upper bound of M < 0 (sublabel REVERSED if the θ_LAR 95% CI upper bound < 0) |
| INCONCLUSIVE | otherwise, including any disagreement between Freedman–Lane and HC3 |

**Margin sweep (owner request).** κ ∈ {0, 0.25, 0.5, 0.75, 1} is computed and reported for every run,
whatever the primary label. Only κ = 0.5 sets the classification. κ = 0 asks whether any shift is
retained (θ_LAR > 0). κ = 1 asks whether nothing decayed, which is the same as the interaction test. The
Fieller 90% lower bound on the ratio θ_LAR/θ_ISS-T is reported as the largest margin compatible with
persistence at one-sided 5%.

**Confounds stated in every output.** Recovery is aliased with:

- shorter flight (32 versus 53–56 days);
- euthanasia on Earth versus on the ISS, and the handling that goes with it;
- re-entry and landing.

There is also winner's curse: the podocyte set was selected using OSD-771 among other missions, which
inflates θ_ISS-T and biases the ratio downward. OSD-513 animals were sampled about 1 day after landing,
with a 3-day offset for the ground controls.

**Power** (simulated with the full decision rule, 4,000 simulations × 999 permutations; SD units):

| True θ_ISS-T | True ratio ρ | P(PERSISTS) | P(DECAYS) | P(INCONCLUSIVE) | P(NOT_EVALUABLE) |
|---|---|---|---|---|---|
| 0.689 | 1 | 0.009 | 0.006 | 0.229 | 0.756 |
| 0.689 | 0 | 0.001 | 0.069 | 0.180 | 0.750 |
| 1.174 | 1 | 0.117 | 0.001 | 0.512 | 0.369 |
| 1.174 | 0.5 | 0.009 | 0.032 | 0.586 | 0.372 |
| 1.174 | 0 | 0.001 | 0.213 | 0.421 | 0.366 |
| 1.174 | −0.5 | 0.000 | 0.495 | 0.135 | 0.370 |

The minimum detectable interaction at 80% power is about 1.8 SD. **The expected outcome is
INCONCLUSIVE or NOT_EVALUABLE. Either label reflects an underpowered design and is not evidence for or
against persistence.** A non-significant interaction is never reported as "persisted".

### Known before lock (provenance disclosure)

- **Already published:** the 4-axis results and their sensitivities; the 49-set primary result and
  its mission effects; the disjoint, C3H and Podxl/Nid1 variants; K0 under the legacy permutation; the
  K4 target 0.6926 (= item 2).
- **Under the runner-up map only:** the corrected K0 joint and Freedman–Lane FWERs (P1 0.0536 / 0.0563).
- **Already known recovery effects:** the LAR and OSD-513 4-axis recovery effects, and the ISS-T
  podocyte mission effect (1.174).
- **Flight-blind only:** the atlas leave-one-study-out tier rebuilds (gene membership only; all 8 pass
  QC, Jaccard 0.79–0.97 versus the full set).
- **Not computed by anyone before lock:** any G1 item 1 or 3–8 flight effect on the 157-gene set, and any
  LAR or OSD-513 effect for a compartment set, the podocyte set, the structural sets or the K0 contrast.

<a id="clinical-axes-podocyte-sensitivities-and-recovery-persistence-2026-10-06"></a>

> **Source:** `docs/CLINICAL_AXES_PODOCYTE_SENSITIVITIES_AND_RECOVERY_PERSISTENCE_2026-10-06.md` · **Status:** current results

## Podocyte-set sensitivities (G1) and recovery persistence (G2): results

**Date:** 2026-10-06
**Run:** `data/results/clinical-axes/20261006T004825Z_g1g2` (gitignored; regenerate with the CLI commands in §7)
**Preregistration:** `docs/CLINICAL_AXES_G1_G2_PREREGISTRATION_2026-10-06.md`, locked by commit `e574feb`

### Summary

1. **The podocyte high-specificity (HS) result is directionally robust (G1: ROBUST_DIRECTION).**
   - All seven preregistered sensitivities pass: median scoring, common genes, leave-one-mission,
     gene influence, OSD-462 preparation, OSD-253 control choice and OSD-163 mapping rate.
   - All eight leave-one-atlas-study-out marker rebuilds pass (item 8, DEFINITION_ROBUST).
   - No verdict changes between the reconstructed and raw Ensembl-116 gene maps.
   - Robustness is of *direction and magnitude*, not of family-wise significance. Several variants have
     intervals that cross zero. Removing the 5 largest positive contributors (of 145 contributing genes)
     moves the lower CI bound below zero.
2. **K0 stands: a shared structural drift with a podocyte-leaning tail.**
   - The corrected permutation lowers P1's family-wise p from 0.061 to 0.042, but only on the baseline
     map; it is 0.056 on the runner-up.
   - P1's HC3 interval still crosses zero, in the primary analysis and in every sensitivity variant.
   - By preregistered rule the verdict is not upgraded.
3. **Recovery persistence is INCONCLUSIVE for the podocyte set (G2, primary).**
   - Within RRRM-2 (OSD-771), the podocyte shift is clear in ISS-terminal mice (arm g = 1.17) and small
     in live-return mice after 24 days on Earth (arm g = 0.14).
   - The design cannot separate persistence from decay. The point estimate retains about 10% of the
     terminal shift, with a Fieller 90% interval for the ratio of −0.66 to 1.08.
   - This was the preregistered expected outcome, and no margin in the sweep gives a decision for the
     podocyte set.
4. **The structural scaffold shift is smaller after live return (key secondary).**
   - For the disjoint structural set the flight × arm interaction is −0.35 score units (95% CI −0.63 to
     −0.07), Freedman–Lane p = 0.009, preregistered max-T over {podocyte, structural, difference} = 0.024.
   - Its 0.5-margin label stays INCONCLUSIVE because the Holm-adjusted permutation p is 0.053.
   - Recovery is aliased with shorter flight (32 vs 53–56 d) and on-Earth euthanasia, so this is *not*
     evidence of recovery as such.

### 1. Provenance and reproduction

- **Code.** Lock commit `e574feb` (2026-10-06 00:48:10 UTC); the stages ran at `f04f84d`, which changed
  only manifest date serialization after the first attempt failed on writing its manifest.
- **Integrity.** Every new stage recorded the committed preregistration sha256s
  (G1 `71eac97c…`, G2 `93f5bdb9…`), `prereg_last_commit = e574feb`, and a clean working tree.
- **Push timing.** A GitHub access outage delayed the push of the lock commit to about 00:55 UTC. By
  then two G1 stages had run (00:50–00:53): the median and common-gene compartment families. The local
  commit order and the manifests establish that the lock came first; the public timestamp is a few
  minutes later for those two stages.
- **Inputs.**
  - OSDR data from the NASA public S3 mirror (94 files, sizes verified against the OSDR file API).
  - Mouse Kidney Atlas `mka.h5ad` from Zenodo 10.5281/zenodo.17395591, MD5 `6a2e5308…` (matches the
    project fingerprint).
  - Rebuilt tiers `frozen_compartment_tiers.tsv` sha256 `f080a0d9…`: 157 podocyte HS genes, 49
    evaluable sets.
  - Gene map: reconstructed baseline `id_map_reconstructed.tsv` (`d36462df…`); runner-up raw Ensembl
    116 (`98e622bc…`). See `config/gene_map_reconstruction.yaml`.

**Reproduction in this run (baseline map):**

| Quantity | Published | This run |
|---|---|---|
| podocyte HS g (mHK 95% CI), max-T FWER | 0.689 (0.042, 1.336), 0.0189 | 0.689 (0.042, 1.336), 0.0192 |
| podocyte mission effects | −0.117 / 1.166 / 0.676 / 0.541 / 1.174 | identical |
| structural control g, FWER | 0.549 (−0.095, 1.193), 0.128 | 0.549 (−0.095, 1.193), 0.129 |
| K0 P0 / P1 / S1 (score units, HC3) | 0.198 / 0.112 (−0.031, 0.255) / 0.031 | 0.198 / 0.112 (−0.031, 0.255) / 0.031 |
| K0 P1 max-T (legacy scheme) | 0.061 | 0.0605 |
| 4 axes | −0.716 / 0.570 / 0.311 / −0.154 | identical |
| 49-set family vs Phase-0 reference run | — | max abs difference 0 |

**Correction to earlier wording.** Under the reconstructed map the structural control ranks **2nd** by
|t|, not 4th. Ranks 2–5 lie within 0.02 of each other (structural 0.549, podocyte broad_enriched 0.545,
podocyte all_enriched 0.545, principal broad_enriched 0.530). The published order depended on two
non-target podocyte tiers (0.567 / 0.554) that no reconstructed map reproduces exactly. The substantive
point, that structural genes track the podocyte signal closely, is unchanged.

### 2. G1: sensitivities of the 157-gene podocyte HS set

Reference: g = 0.689 (0.042, 1.336). Default gate: same sign AND retention ≥ 0.50.

| Item | Variant | g (mHK 95% CI) | Missions + | Retention | Gate |
|---|---|---|---|---|---|
| 1 | signed-median scoring | 0.631 (−0.014, 1.276) | 4/5 | 0.92 | PASS |
| 2 | genes eligible in all 5 missions | 0.693 (0.044, 1.341) | 4/5 | 1.01 | PASS |
| 3 | omit OSD-102 | 0.846 (0.035, 1.657) | 4/4 | 1.23 | PASS (all 5) |
| 3 | omit OSD-163 | 0.614 (−0.184, 1.412) | 3/4 | 0.89 | |
| 3 | omit OSD-253 | 0.692 (−0.232, 1.616) | 3/4 | 1.00 | |
| 3 | omit OSD-462 | 0.739 (−0.189, 1.668) | 3/4 | 1.07 | |
| 3 | omit OSD-771 | 0.550 (−0.292, 1.392) | 3/4 | 0.80 | |
| 4 | leave-one-gene (min over 145 contributing genes) | 0.666 (0.020, 1.312) | — | 0.97 | PASS |
| 5 | OSD-462 mRNA preparation | 0.751 (0.100, 1.402) | 4/5 | 1.09 | PASS |
| 5 | OSD-462 UPX preparation | 0.703 (0.055, 1.351) | 4/5 | 1.02 | PASS |
| 6 | OSD-253 white-light rerun control | 0.802 (0.095, 1.509) | 4/5 | 1.16 | PASS |
| 7 | OSD-163 mapping-rate residualization | 0.669 (0.023, 1.314) | 4/5 | 0.97 | PASS |
| 7 | OSD-163 ANCOVA (descriptive) | 0.732 (0.013, 1.450) | 4/5 | 1.06 | — |

**Overall: ROBUST_DIRECTION.** It is the same under the runner-up gene map (`idmap_sensitivity.tsv`:
no flips).

**Family-level variants** (49 sets, 100,000 blocked permutations each):

| Variant | podocyte HS | Rank | max-T FWER |
|---|---|---|---|
| mean (primary) | 0.689 | 1 | 0.019 |
| signed median | 0.631 | 1 | 0.045 |
| common genes | 0.693 | 1 | 0.018 |

**Gene influence (item 4, plus descriptive diagnostics).**

- No gene carries more than 3.6% of the signed effect; the largest is Mgat5. The top 10 genes together
  carry 24%, and the effective number of positive contributors is 67.
- Canonical podocyte genes are among the top 37 contributors (Nphs2 and Col4a3 rank 6th and 7th; Myo1e,
  Wt1, Nphs1, Crb2 and Podxl follow), alongside Mgat5, Arhgef16, Aplp1, Dcdc2a and Mapt.
- **The leave-top-k curve shows the marginal margin:**

| Top-k positive contributors removed | g | Lower CI bound |
|---|---|---|
| 2 | 0.646 | 0.002 |
| 5 | 0.598 | −0.044 |
| 15 | 0.451 | −0.193 |
| 37 | 0.196 | −0.428 |

  Removing ranked contributors always lowers the estimate, so this is an influence diagnostic, not a
  test. It shows a signal spread across many genes whose interval clears zero only narrowly.

**Comparators (descriptive, not gated).**

- The structural sets behave like the podocyte set under every variant: full structural set 0.549, and
  0.680–0.341 across leave-one-mission.
- Omitting OSD-771 hurts the structural set most (0.33–0.34) and the podocyte set least (0.55).
- The structural set is slightly *stronger* under the OSD-462 mRNA/UPX preparations (0.72–0.74, intervals
  just above zero).

**K0 under the variants.** P1 stays positive in every variant: 0.083 for OSD-462 UPX up to 0.149 for the
OSD-253 rerun control. Its HC3 interval crosses zero in every variant. The direct difference D is
positive in every variant, and its interval also crosses zero in every variant.

#### Item 8: leave-one-atlas-source-study-out marker rebuild

All 8 rebuilds pass QC and are evaluable. Thresholds are unchanged.

| Omitted study | Contributes podocytes | HS genes | Jaccard vs full | g (95% CI) | max-T | Rank | Retention |
|---|---|---|---|---|---|---|---|
| Conway20 | no | 151 | 0.93 | 0.718 (0.068, 1.368) | 0.012 | 1 | 1.04 |
| Dumas20 | no | 153 | 0.97 | 0.700 (0.053, 1.348) | 0.017 | 1 | 1.02 |
| Janosevic21 | no | 151 | 0.89 | 0.752 (0.101, 1.404) | 0.007 | 1 | 1.09 |
| Park18 | no | 140 | 0.89 | 0.728 (0.080, 1.377) | 0.010 | 1 | 1.06 |
| Hinze20 | yes | 155 | 0.79 | 0.669 (0.026, 1.313) | 0.025 | 2 | 0.97 |
| Kirita20 | yes | 162 | 0.83 | 0.697 (0.049, 1.346) | 0.017 | 1 | 1.01 |
| Miao21 | yes | 159 | 0.82 | 0.588 (−0.052, 1.229) | 0.077 | 1 | 0.85 |
| Wu19 | yes | 162 | 0.85 | 0.695 (0.028, 1.362) | 0.024 | 1 | 1.01 |

**DEFINITION_ROBUST: 8/8 pass.** The result is identical under the runner-up map (retention 0.85–1.09).

- Dropping a podocyte-contributing study makes the "≥75% of studies" rule effectively 3-of-3 and changes
  membership most (Jaccard 0.79–0.85), but the flight shift is retained.
- K0 P1 on the rebuilt sets ranges from 0.088 to 0.134. Every interval crosses zero.
- The atlas labels the Hinze study "Hinze20"; its README cites it as Hinze 2021.

Item 9 (a second independent atlas) is deferred; see `docs/DEFERRED_SECOND_ATLAS_VALIDATION_2026-10-06.md`.

### 3. K0 permutation correction

The original max-|T| null drew independent label permutations per model, so the family maximum was taken
over mismatched shuffles. It also held the structural covariate fixed while permuting flight. The script
now reports three schemes; Freedman–Lane joint is the primary going forward.

| P1 family-wise p | Baseline map | Runner-up map |
|---|---|---|
| legacy independent streams | 0.0605 | 0.0827 |
| joint label permutation | 0.0388 | 0.0536 |
| **Freedman–Lane joint** | **0.0415** | **0.0563** |

The verdict follows the preregistered rule.

- P1's HC3 interval (−0.031, 0.255) crosses zero.
- The corrected p is below 0.05 only on the baseline map, so it is not robust to gene-ID reconstruction.
- **Permitted statement:** "P1 is unusual within {P1, S1, D} under a corrected null, but its interval
  crosses zero; still a bounded observation."
- Leave-one-mission estimates of the direct difference D range from 0.058 to 0.100, and every interval
  crosses zero.
- **Side observation from the K0 calibration simulations:** the parametric REML/mHK p is strongly
  conservative at k = 5 (0.8% rejection at nominal 5%). The permutation p-values are the calibrated ones.

### 4. G2: recovery persistence

**Design (preregistered).**

- Within OSD-771: 40 animals, ISS-terminal (ISS-T) and live-animal-return (LAR) arms, each arm with its
  own ground controls, blocked by arm × age.
- LAR mice flew 32 days and then spent 24 days on Earth. ISS-T mice flew 53–56 days and were euthanized
  on orbit.
- Model: OLS with HC3 errors; Freedman–Lane permutation within blocks, 100,000 permutations; per-arm
  exact enumeration (63,504 allocations).
- **Technical gate passed:** the LAR primary coverage metric is balanced. LAR flight animals do have
  higher RIN (g = 0.93, p = 0.045), a secondary metric that does not gate but should be kept in mind.

**Primary and key-secondary results (baseline map; identical labels under the runner-up):**

| Target | ISS-T arm g | LAR arm g | Interaction θ_L − θ_T, score units (95% CI) | FL p | Margin θ_L − 0.5θ_T (90% CI) | ρ̂ (Fieller 90%) | Label |
|---|---|---|---|---|---|---|---|
| **podocyte HS (primary)** | 1.17 (exact p 0.009) | 0.14 (p 0.73) | −0.281 (−0.622, 0.061) | 0.078 | −0.125 (−0.336, 0.087) | 0.10 (−0.66, 1.08) | **INCONCLUSIVE** |
| structural disjoint | 1.36 (p 0.004) | −0.43 (p 0.30) | −0.350 (−0.626, −0.073) | 0.009; max-T 0.024 | −0.213 (−0.407, −0.020) | −0.28 (−1.24, 0.42) | INCONCLUSIVE* |
| podocyte − structural | 0.16 (p 0.69) | 0.60 (p 0.16) | 0.069 (−0.265, 0.403) | 0.65 | — | — | NOT_EVALUABLE_NO_TERMINAL_EFFECT |
| P1-type adjusted podocyte (secondary) | θ_T 0.219 (−0.170, 0.607) | θ_L 0.083 | −0.135 | 0.50 (HC3) | — | — | NOT_EVALUABLE_NO_TERMINAL_EFFECT |

\* Structural disjoint would be DECAYS without the preregistered Holm adjustment across the two
key-secondary margins: unadjusted FL p = 0.026, Holm 0.053; HC3 90% upper bound −0.020. The flat-prior
summary gives P(ρ ≥ 0.5) = 0.03.

**Margin sweep (secondary, descriptive; requested by the owner):**

| κ | podocyte HS margin (90% CI) | Label | structural disjoint margin (90% CI) | Label |
|---|---|---|---|---|
| 0 (any retention) | 0.031 (−0.153, 0.215) | INCONCLUSIVE | −0.077 (−0.258, 0.104) | INCONCLUSIVE |
| 0.25 | −0.047 (−0.238, 0.144) | INCONCLUSIVE | −0.145 (−0.330, 0.039) | INCONCLUSIVE |
| **0.5 (primary)** | −0.125 (−0.336, 0.087) | INCONCLUSIVE | −0.213 (−0.407, −0.020) | INCONCLUSIVE* |
| 0.75 | −0.203 (−0.446, 0.041) | INCONCLUSIVE | −0.281 (−0.491, −0.072) | DECAYS |
| 1 (no decay) | −0.281 (−0.565, 0.003) | INCONCLUSIVE | −0.350 (−0.580, −0.119) | DECAYS |

Your hypothesis held: the 0.5 margin was INCONCLUSIVE, as predicted. The sweep shows that **no** margin
decides the podocyte set. The data are compatible both with substantial retention and with full decay;
at κ = 1 the 90% upper bound misses zero by 0.003. For the structural set, the sweep rules out retention
of ≥ 75% of the terminal shift.

**Context and exploratory analyses (descriptive; no label is a finding):**

- **49-set family.**
  - 37 of 48 exploratory sets have a negative interaction (smaller shift in LAR).
  - 13 sets pass BH q < 0.05 and 6 pass max-T < 0.05: four of the five endothelial tiers, TAL
    high-specificity and mesenchymal/stromal broad.
  - 31 sets have no established ISS-T effect.
- **Pattern concordance.** Per-arm effects across the 49 sets are *anti-correlated* between ISS-T and LAR
  (Pearson r = −0.65). The preregistered one-sided test for positive concordance gives p = 0.92. The
  negative correlation suggests a rebound pattern rather than simple fading. It is an unplanned
  direction and is descriptive only.
- **4 clinical axes.** The fibrosis axis has a negative interaction (FL p = 0.003). The other three have no
  ISS-T effect within OSD-771.
- **OSD-513** (live return: 37 days in flight, euthanized about 1 day after landing, ground controls 3
  days later; separate study; descriptive only):
  - podocyte HS g = 1.56 (exact p 0.003, max-T 0.057);
  - structural disjoint g = −0.18;
  - podocyte − structural g = 1.53 (max-T 0.009);
  - concordance with the pooled terminal pattern r = 0.37 (p 0.18).

  OSD-513 therefore shows a podocyte-specific shift that the terminal missions do not (K0). With k = 1
  and a different study design, this cannot be pooled or interpreted as recovery.
- **Exposure length (OSD-253, descriptive).**
  - Podocyte HS: day-25 g = 0.04, day-75 g = 1.73.
  - Structural: day-25 g = −0.19, day-75 g = 1.62.

  This dose-like pattern makes the LAR interpretation harder: LAR's shorter flight alone could explain a
  smaller shift.

**Power context.** Before the lock, the simulated probability of a PERSISTS label under full persistence
was 0.12 at the observed ISS-T effect size. INCONCLUSIVE was the expected outcome.

### 5. What may and may not be claimed

**May be claimed:**

- "Across five terminal missions, a podocyte-associated program shifts upward in bulk kidney (g = 0.69),
  and the direction and magnitude survive median scoring, gene influence, leave-one-mission, RNA
  preparation, control choice, mapping-rate adjustment and atlas leave-one-study-out marker rebuilds."
- "The shift is not separable from broad structural drift (K0): a shared structural drift with a
  podocyte-leaning tail."
- "Within RRRM-2, the terminal podocyte shift was not clearly present after 32 d flight + 24 d Earth
  recovery (LAR g = 0.14 vs ISS-T 1.17), but the design could not distinguish persistence from decay
  (interaction −0.28 [−0.62, 0.06]; MDE ≈ 1.8 SD)."
- "The structural scaffold shift was smaller in the LAR arm than the ISS-T arm (interaction p = 0.009;
  family-wise 0.024). Recovery, shorter exposure and on-orbit versus on-Earth euthanasia are aliased."

**May not be claimed:**

- that the podocyte program is separable, specific, or "the headline";
- that the signal "persisted" or "recovered";
- that the interval-crossing variants are "significant";
- anything about OSD-513 as recovery evidence;
- that the 0.5-margin label for the structural set is DECAYS.

### 6. Open items

- Item 9 (second atlas) is deferred; it should be un-deferred if "podocyte" stays in the title.
- A design that separates recovery from exposure length would need a terminal arm matched to LAR's
  32-day flight.
- The LAR flight-group RIN imbalance could be checked with a RIN-adjusted sensitivity. This was not
  preregistered.

### 7. Reproduce

```bash
python scripts/clinical_axes/build_reconstructed_id_map.py          # baseline gene map
RUN=data/results/clinical-axes/<UTC>_g1g2
for s in cross-mission compartment-context compartment-context-median compartment-context-common \
         podocyte-disjoint podocyte-scaffold-specificity podocyte-sensitivities atlas-loso-markers \
         atlas-loso-markers-idmap recovery-persistence recovery-persistence-idmap recovery-persistence-power; do
  python -m rrrm2 run clinical-axes --run-dir $RUN --stage $s --only
done
```

Key output hashes (sha256 prefix):

| File | sha256 prefix |
|---|---|
| `compartment_context_meta_results.tsv` | `a5a4e2d5` |
| `podocyte_scaffold_permutation.tsv` | `d0b93a83` |
| `podocyte_sensitivities/podocyte_sensitivity_summary.tsv` | `dfdc23f1` |
| `podocyte_sensitivity_gates.json` | `538e88be` |
| `atlas_loso/atlas_loso_summary.tsv` | `354a9ce0` |
| `recovery_persistence/persistence_contrasts.tsv` | `b80aa621` |
| `persistence_margin_sweep.tsv` | `5bdc59c1` |

<a id="deferred-second-atlas-validation-2026-10-06"></a>

> **Source:** `docs/DEFERRED_SECOND_ATLAS_VALIDATION_2026-10-06.md` · **Status:** deferred plan (G1 item 9)

## Deferred: second independent atlas validation of the podocyte marker set (G1 item 9)

**Status:** DEFERRED by owner decision, 2026-10-06. Not started; nothing below has been computed.
**Recorded in:** `config/clinical_axes_podocyte_sensitivities.yaml` (`items.9_second_atlas.status: DEFERRED`).
**Plan source:** work package WP-A9 of the 2026-10-05 implementation plan, with facts verified on
2026-10-06 during the Mouse Kidney Atlas rebuild.

### 1. What this item would establish

The 157-gene `podocyte__high_specificity` set was defined from one reference, the integrated Mouse
Kidney Atlas (MKA). "Independently defined" currently means flight-label-blind, not reference-robust.
Item 8 (leave-one-atlas-source-study-out) probes robustness *within* MKA. Item 9 asks whether a
podocyte set built the same way from a **different atlas, made by a different lab with different
animals**, reproduces both the gene membership and the cross-mission flight shift.

### 2. Why it was deferred

- K0 (`docs/` revision conclusion, `config/revisions/clinical-axes.yaml`) already demoted the podocyte
  program from headline: the podocyte flight coefficient attenuates 0.198 → 0.112 (score units; HC3 CI
  crosses zero) after adjusting for structural drift. The story is now "shared structural drift with a
  podocyte-leaning tail", so reference robustness of the podocyte *label* is lower-stakes.
- Effort: about 2–3 days of coding plus label curation; the candidate atlas's podocyte labels need
  remapping (section 4).

**Un-defer if any of these becomes true:** "podocyte" stays in the paper's title or main claims; a
reviewer questions single-reference marker definition; item 8 shows the set is fragile to dropping a
source study.

### 3. Reference choice: Tabula Muris Senis (TMS) kidney

Independence from MKA was checked against MKA's eight `Origin` source studies (github.com/nrclaudio/MKA):
Wu19 GSE119531, Miao21 GSE157079, Park18 GSE107585, Kirita20 GSE139107, Dumas20 E-MTAB-8145,
Conway20 GSE140023, Hinze21 GSE145690, Janosevic21 GSE151658. Neither Tabula Muris nor TMS is among them.
TMS is a different lab, 10x v2 plus Smart-seq2, C57BL/6JN, both sexes, 1–30 months, with mouse-level
donors, so replication can use the animal as the unit (MKA only supports study-level units).

#### Files already downloaded (gitignored, `data/external/single_cell_atlases/tms_kidney_cellxgene/`)

Source: CELLxGENE collection `0b9d8a04-bb9d-44da-aa27-705bb65b54eb` (TMS, Nature 2020,
doi:10.1038/s41586-020-2496-1).

| File | Size | SHA-256 | Content |
|---|---|---|---|
| `cfd31d35-ceb2-4990-b0b5-3434ecbb7967.h5ad` | 343,537,513 B | `02d37b0cc51c2aaaf2cc27c3a2ddadd4d97bafebe247c37d64a363226ef5c6b4` | 10x 3′ v2; 21,647 cells × 17,943 genes (Ensembl IDs, `feature_name` in var); `raw.X` integer counts; 16 donors (11 M / 5 F) aged 1/3/18/21/24/30 m |
| `7769f88b-96e2-46e8-a2b2-2b7282804da7.h5ad` | 33,234,927 B | `01317ea79bc33dfb927bca35930f4aec8d4138ce4aa0a60f19609a1c2158cc3e` | Smart-seq2; 1,833 cells × 21,025 genes; 14 donors; 10 cell types; **no podocytes** |

obs columns (10x): `cell_type` (23 ontology labels), `free_annotation` (19), `donor_id`, `sex`, `age`,
`subtissue`, `method`.

Alternative sources (equivalent content, different packaging) on public S3:
`https://czb-tabula-muris-senis.s3.amazonaws.com/Data-objects/tabula-muris-senis-droplet-processed-official-annotations-Kidney.h5ad`
(776,671,418 B); FACS kidney (63,459,198 B); all-tissue raw droplet object (4,056,529,818 B).

#### Known pitfall: podocyte labelling

In the CELLxGENE 10x object the ontology `cell_type` labels **447 of 486** podocytes as
`plasmatocyte`. The usable label is `free_annotation == "Epcam    podocyte"` (486 cells; 124 from
female donors). The compartment mapping must therefore use `free_annotation` for podocytes, never
`cell_type`, and the alias audit must show this explicitly.

The repo's config already anticipates a female-only TMS fallback,
`tms_kidney_female_ALLDATASETS_counts_innerGenes.h5ad`
(`config/dct_subtype_reference_freeze_v1.yaml:61-64`, `required: false`). That file is not a published
object: it is the female cells of both TMS kidney datasets, inner-joined on genes. Restricting to
females leaves only 124 podocytes across at most 5 donors, so item 9 should use **both sexes** with sex
recorded, not the female-only object.

### 4. Implementation plan (preserved)

**New files:**
- `scripts/subtype_reference/05_tms_kidney_pseudobulk.py`
- `scripts/clinical_axes/run_second_atlas_validation.py`
- `tests/test_second_atlas_validation.py`
- registry stage `second-atlas-validation` (`optional: true`, stage-level `requires` on the TMS file and the frozen tiers)

**Steps:**
1. **Counts.** Use `raw.X` and assert the counts are integer-like. If they are not, fall back to the
   all-tissue raw droplet object subset to `tissue == Kidney`.
2. **Compartments.** Map labels to compartments with the frozen alias regexes
   (`dct_subtype_reference_freeze_v1.yaml`, `whole_kidney_compartment_aliases`), using
   `free_annotation` for podocytes (section 3). Write an audit table of every source label →
   compartment and every unmapped label.
3. **Pseudobulk.** The replication unit is `donor_id`; a pseudobulk needs at least 25 cells. Reuse the
   CPM, detection and mean/median logic of `03_atlas_pseudobulk.py`; detection fraction is computed over
   donors instead of source studies.
4. **Evaluability gate (preregistered; fixed before any scoring).** The podocyte compartment needs
   at least 3 donors with at least 25 podocytes each. If not, pool by age group and require at least 3
   units of at least 25 cells. If that also fails, item 9 is NOT_EVALUABLE.
   Compartments absent from TMS (expected: DCT2/CNT) are dropped from the max-other denominator, and
   this is disclosed.
5. **Tiers.** Call `build_marker_tiers` with a copied v13 config whose `set_test.primary_family` is
   restricted to the TMS-available sets (the function raises unless the config lists exactly its set
   names). Thresholds are unchanged: mean CPM ≥ 1, detection ≥ 0.75, ≥ 4-fold above every other
   modeled compartment.

**Validation metrics:**
- **(a) Definitional overlap.** Jaccard and hypergeometric overlap between the MKA and TMS podocyte HS
  sets over the gene universe shared by both atlases. Replication rate: the fraction of the 157 MKA
  genes that are at least 2-fold podocyte-enriched in TMS.
- **(b) Flight scoring.** Score the five terminal missions with three sets: TMS podocyte HS, the
  consensus set (MKA ∩ TMS), and the TMS-only set. Report the pooled g (REML/mHK) and K0 P1 for each.
- **(c) Family rank.** Rank of the podocyte set within the TMS-defined family; descriptive, seed
  offset +900.

**Gates (already in the preregistration YAML):**
- The TMS podocyte HS estimate has the sign of the reference with retention ≥ 0.50.
- The consensus set estimate is > 0.

Run under the baseline and runner-up gene maps (reconstruction sensitivity), as for every G1 item.

**Fallback references** if the TMS podocyte compartment is NOT_EVALUABLE: Ransick 2019 (GSE129798) or
Denisenko 2020 (GSE141115) from GEO. The MKA-extended atlas (303,791 cells) is not suitable: it adds
injury and PKD populations, and its labels were transferred from the baseline atlas.

**Estimated cost:** 2–3 days of coding; about 15 minutes of compute; downloads already done (377 MB).

### 5. Risks to carry forward

- Podocyte capture in droplet data is low (486 cells), so the evaluability gate may fail.
- TMS has no DCT2/CNT compartment, which makes the max-other denominators differ from MKA's.
- TMS animals are older on average (up to 30 months); age-related podocyte loss could shift detection.
- Platform differences (10x v2 versus the MKA studies' chemistries) affect detection rates; thresholds
  are deliberately not re-tuned.
