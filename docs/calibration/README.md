# Public calibration and applicability

The [bank master plan](../BANK_MASTER_PLAN.md) links the scope of each clinical job to its scientific acceptance criteria. The [task inventory](bank_inventory.csv) and [current reference replay receipt](v3_final_reference_replays.csv) identify the published 200-task baseline.

The release uses broad comparisons by route, formulation, mechanism, dose
basis, and sampling window. All subject records and study doses are synthetic.
The purpose of these checks is to catch implausible scales and design or
mechanism contradictions in an agent benchmark. The files do not represent
clinical exposure targets or a replication of a marketed product.

## Evidence and changes

- [Current effort comparison](local_pi/README.md) with original submissions, replay receipts and separate historical evidence. [Local Qwen and Pi instructions](../../RUN_LOCAL_QWEN.md).

- **Small molecules.** The [anchor table](small_molecule_anchors.csv) records
  public warning ranges and limitations in source-specific units. Examples
  include 100 mg fasted oral sildenafil (mean Cmax 514 ng/mL, Tmax 0.95 h),
  40 mg delayed-release pantoprazole (Cmax 2,500 ng/mL, Tmax 2.5 h), and
  90 mg modified-release nifedipine (Cmax about 115 ng/mL and Tmax 2.5–5 h).
  They illustrate how route/formulation and dose can span more than an order of
  magnitude. The 0.10–300 ng/mL/mg Cmax and 1–1,500 h·ng/mL/mg observed
  AUC smoke bands are broad unit checks for the synthetic small-molecule
  families. They are not parameter estimates or individual exclusion criteria.
  AUCinf and fixed-window AUC are separately labeled. The IV engine uses an
  analytic finite infusion, the lag is applied before absorption, and the
  biliary recycling pulse reuses previously cleared mass.
- **Nonlinear and delayed PK.** Primary papers and product labels in the
  anchor table inform mechanism direction and scale, such as supra-proportional
  exposure versus saturation-limited absorption and an MPA secondary peak.
  Steady-state ratios are not numerically fit to synthetic single-dose data.
  Oral terminal slopes alone cannot distinguish flip-flop. The structural
  diagnostic includes this limitation. The PK/PD generator uses timed
  biomarker observations and a turn-over response for the indirect-response
  mechanism, so a static output cannot masquerade as a time course.
- **Biologics.** The [biologic table](biologic_anchors.csv) groups pharmacology,
  quantitative route-specific observations, and comparative biosimilar
  evidence. Biosimilars provide a within-family comparison, not independent
  clinical mechanisms. AUC units are converted on the stated dosing interval.
  The synthetic 0–336 h observed AUC guards are 5,000–130,000 h·ng/mL/mg
  for IV and 3,500–95,000 h·ng/mL/mg for SC. Cmax guards are 130–600 and
  45–200 ng/mL/mg, respectively. Shared ranges intentionally span public
  clinical comparators. Continuous IV/SC dose events, separate central and
  peripheral amounts, predose carryover, and delayed immunogenicity improve
  the structure. A saturable sink approximates nonlinear clearance without
  identifying a full target-binding system. ADA settings are stress
  assumptions and do not reproduce marketed-product incidence or causal effects.
- **Special populations.** Renal strata use synthetic absolute eGFR and a
  prospectively chosen renal fraction of total clearance. Some pathways are
  sensitive to renal function and some less so. Hepatic scores use explicit
  synthetic strata and a conservative function-associated CL effect. Pediatric
  PK uses weight-based dosing, allometry, and a bounded maturation factor.
  Exposure ratios alone support a descriptive comparison. See FDA
  [renal impairment guidance](https://www.fda.gov/media/78573/download#page=11),
  September 2026
  [hepatic impairment draft](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/pharmacokinetics-patients-impaired-hepatic-function-study-design-data-analysis-and-impact-dosing),
  and [ICH E11A](https://www.fda.gov/media/161190/download).
- **Crossover.** Synthetic IV DDI changes disposition at a documented
  administered dose. Oral, two-period BE and DDI use separately defined
  comparisons. The reference estimates both AUC and Cmax with confidence
  intervals on the documented paired population. DDI leaves clinical
  no-effect bounds unspecified. Scoped oral BE uses the prespecified
  dual-endpoint limits and same-period predose rule. See
  [ICH M13A](https://www.fda.gov/media/165049/download) and
  [ICH M12](https://www.fda.gov/media/161199/download).

## Prespecification and traceability

The design establishes planned doses, randomized and exploratory cohorts,
sampling windows, and target estimands before computing a reference answer.
Each task also publishes an actual administration ledger, an assignment ledger,
and a simulated source adjudication file. Dose deviations used by the calibrated
simulator modify the input dose before observations are generated. Incomplete
observations have endpoint-specific eligibility. A documented specimen issue
applies to the individual sample. Unresolved observations remain in the reported
input and have a separate sensitivity exercise. Each gold bundle includes
subject-period exposure records, sample dispositions, and the analysis summaries
from its execution.

## Realism and profile review

Tier C adds between-subject mixtures of clearance and absorption, plus broader
distribution volumes. Oral bioavailability is bounded, and the participant
effect is shared across dosing occasions. Small-molecule collection times vary
around the visit schedule and concentrations are evaluated at those times.
IV peak timing remains tied to infusion and sampling. For antibodies, wider
clearance and distribution alter later predose levels, and SC cases also
allow absorption and bioavailability to vary.

Within D2 tasks, the median study-level P90/P10 ratio for observed Tmax is
2.00 in Tier A and 5.57 in Tier C. The analogous peak-per-mg ratios are
2.20 and 3.67. For D6 geometric exposure comparisons, the median arm-level
P90/P10 ratio of positive second-cycle predose concentrations is 2.21 in
Tier A and 3.68 in Tier C. These comparisons describe the benchmark and
depend on dose arms, assay limits, and the recorded visit schedule.

The raw Tier B/C records include independent operational effects such as
isolated assay discrepancies, multi-sample drift, and transposed recorded
times. These can produce late rises. A monotonicity check alone cannot
identify a cause, particularly when true enterohepatic recycling, sparse
sampling, or an altered dose is relevant. The observed analysis retains
unresolved points. The tail sensitivity changes only its analysis copy, and
a documented specimen-identity decision is applied at the sample level in
both analyses.

Early linear-scale and full-window semilog plots were reviewed for every
task. Some secondary peaks look more like shoulders. Sparse visits can
make the period median bend when the contributing participants change.
These plots support qualitative review. Mechanistic interpretation also
uses the model design and independently reconstructed endpoints.

ICH [E6(R3)](https://www.fda.gov/media/169090/download), FDA
[E9(R1)](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/e9r1-statistical-principles-clinical-trials-addendum-estimands-and-sensitivity-analysis-clinical),
FDA [Population Pharmacokinetics](https://www.fda.gov/media/128793/download),
EMA [PopPK reporting](https://www.ema.europa.eu/en/scientific-guidelines/reporting-results-population-pharmacokinetic-analyses),
and [ICH M15](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/m15-general-principles-model-informed-drug-development)
inform the reporting design. The CSV ledgers do not claim CDISC compliance,
an eCTD structure, or regulatory review or endorsement. See the FDA [study
data technical conformance guide](https://www.fda.gov/media/153632/download).

The current D2 tasks use a descriptive apparent-exposure screen. D7 measures
structural fit and held-out aggregate prediction against the fixed R starter
and a one-compartment baseline fitted on the same training bins. It scores
censored-bin counts, fit loss, quantified-only error, and the stated
identifiability limitation. These exercises do not verify an NLME fit, solver repair,
VPC, or NPDE. D8 tests a synthetic exposure decision using directly observed
cohorts. Its scenario thresholds are synthetic, and a regimen that cannot be
supported by these inputs is explicit. D6 contains no comparative benefit-risk
endpoints to support an RP2D.

Clinical ranges and complete statistics remain source-, route-, population-,
and regimen-dependent. Dataset plausibility should be rechecked when adding a
mechanism or changing a route. Published labels are calibration evidence and
not benchmarks of future compound performance.

## Release verification

All 200 tasks were replayed in isolated directories with the published inputs
and full reference scores. The release has 4,390,171 rows. A separate implementation
reconstructed 58,307 evaluable or attempted subject-period exposure profiles
and the applicable summaries. All task-level Cmax-per-mg and window-AUC-per-mg
medians fell inside their broad scale checks. It verified 2,867 recorded
dose modifications, 1,376 exploratory cohort assignments, and 186
source-confirmed sample decisions. The checks also cover terminal extrapolation,
retained-tail sensitivity, fixed-subject crossover intervals, independent D7
numerical predictions from fitted parameters, and D8 exact intervals and
seeded resampling. Results are in [verification.csv](verification.csv).

D5 includes 16 DDI comparisons and six oral BE exercises. Four BE exercises
meet their prespecified criteria and two do not establish BE. Of 20 D8
scenarios, eight support a dose for the synthetic exposure exercise and 12
have insufficient attainment evidence. These outputs are part of the benchmark.

Run the independent checks on a checkout with:

```bash
python -m synthetic_factory.verify_release --release-root . --out verification.csv
```

## Follow-on work

1. Add dedicated validation by compound family and route with independent
   public datasets or published aggregate distributions. Prespecify ranges
   for observed Tmax, terminal half-life, Ctrough, accumulation and BLQ rate.
   Compare distributions within dose arms and sampling schedules, including
   tails and site-level clustering. The current Tier C mixtures express
   different subject trajectories and operational stress scenarios, with
   no clinical frequency estimates for the planted record problems.
2. Extend operational tasks with stable specimen and dose-event identifiers,
   assays and re-assays, competing sources for timestamp corrections, missing
   visits, held doses, and explicit withdrawal. Define distinct analysis
   populations and estimands, and make each decision independently replayable.
3. Add full manuscript-style diagnostic evidence where identifiable.
   Include reusable NLME fits, predictive validation, and solver failure
   cases for D2 and D7. For D3 add time-ordered concentration–response plots
   and challenge designs where a static response cannot explain the data.
4. Establish an external reviewer workflow and a genuinely blind evaluation
   snapshot with case identifiers randomized and scoring held separately.
   Add an independent pilot run by multiple agents to measure grading
   sensitivity, missing-answer behavior, and performance by domain.
