# Prespecified benchmark analysis plan

## Source records

- `data/assignment.csv` contains the assigned treatment and the randomized, exploratory lead-in, or PK cohort for each subject and period.
- `data/administration.csv` contains planned and actually administered doses in mg, route, infusion duration when applicable, and dose start on the study clock.
- `data/sample_adjudication.csv` gives source-confirmed sample-level exclusions. Each exclusion joins by subject, period, and nominal elapsed time. Keep the original input rows and preserve a disposition trace.
- `docs/analysis_plan.json` gives the machine-readable study scope, estimands, units and analysis settings.

Separate supervised PK occasions are simulated without carryover. Elapsed times reset after each recorded study dose. These profiles do not represent accumulation or steady state.

## Population and record handling

Use the visit and administration records to define the analysis set. Use assigned
treatment for the grouping and actual administered amount for normalization.
Include lead-in subjects in accounting, but only report them in a separate
exploratory set. On dose-assigned parallel studies keep a record of reduced
doses and use the actual dose for dose-adjusted observations. Nominal regimen
summaries distinguish those deviations. A confirmed specimen identity issue
affects its individual sample. Keep timestamp discrepancies and late rises in
the observed analysis when their cause is unresolved.

For a two-period comparison, require a randomized subject, both evaluable
periods, one administration of the assigned victim or formulation at the
prescribed dose in each period, and the planned sequence. In a scoped oral BE
study, predose above 5% of same-period Cmax makes that period ineligible. The
corresponding pair is absent from the primary analysis. This BE criterion does
not define general sample exclusion. The prespecified crossover contrast
adjusts for period through separate RT and TR sequence means, and reports 90%
intervals for AUC and Cmax. A DDI result gives exposure ratios without borrowing
a general decision threshold from oral BE.

## Exposure endpoints

Plasma concentration units are ng/mL and elapsed times are hours. Calculate
Cmax from quantified post-dose observations. AUClast and AUC0–24 use
linear-up/log-down interpolation on recorded elapsed time, with no extension
for incomplete profiles. Apply the fixed-window endpoint only if the observation
span from the predose anchor through the last quantified postdose observation
reaches 24 h. A terminal BLQ record cannot establish this coverage.
Average values entered into integration at identical recorded times after applying the
BLQ rule. Before the first quantified postdose sample, a
recorded BLQ is zero for integration. Interior and terminal BLQ remain
unquantified. A valid predose or an explicitly justified zero anchors the
initial integration of an isolated dose. Do not impute a predose for a repeated
dose profile without source support. When informative, report a separate
terminal-extrapolation assessment and the observed common-window endpoint.

## Output accounting

Use the `EXCLUDE_SAMPLE` action code for a confirmed sample exclusion.
The legacy spelling `EXCLUDE_SAMPLE_ONLY` has the same meaning. Use
`pk_tail_review` for unresolved findings when the task includes it.

Report `operations_review` using these definitions.

- `n_assigned_subjects` — Unique subject IDs in the joined assignment and administration ledgers.
- `n_randomized_subjects` — Unique subject IDs labeled RANDOMIZED in those ledgers.
- `n_exploratory_subjects` — Unique subject IDs labeled EXPLORATORY_LEAD_IN in those ledgers.
- `n_documented_dose_modifications` — Ledger subject-period rows whose administered and prescribed amounts differ.
- `n_confirmed_samples_excluded` — Delivered observation rows removed by the confirmed sample ledger.
- `n_assigned_treatment_discrepancies` — Delivered EVID=0 observation rows whose reported treatment differs from assigned treatment, across all periods and before removing adjudicated samples.
- `n_primary_evaluable_first_period_auc_window` — Non-exploratory first-period subject profiles with defined fixed-window AUC after sample exclusions, before dose-match and complete-pair restrictions.
- `n_primary_evaluable_first_period_cmax` — Non-exploratory first-period subject profiles with a positive quantified Cmax after sample exclusions, before dose-match and complete-pair restrictions.

The analysis plan and references are part of a synthetic benchmark.

## Domain-specific estimand

Use AUClast and Cmax in a complete two-period analysis. Require an evaluable common-window AUC for both periods. Require at least two eligible subjects in each sequence and at least 12 complete pairs for oral BE. Return MEETS_PRESPECIFIED_BE_CRITERIA only if the entire 90% interval of each endpoint is contained in 0.80–1.25, otherwise BE_CRITERIA_NOT_ESTABLISHED. Report EXPOSURE_RATIOS_ONLY for an estimable DDI and INSUFFICIENT_PAIRED_EVIDENCE if pair support fails.

## Evidence for reproducibility

Report these arrays under `benchmark_evidence` in `solution.json`. Use the adjudicated observed profiles and the assignment and administration ledgers.

- `population` has one row per assigned subject, including exploratory subjects and subjects with incomplete profiles. Give `usubjid`, `cohort` and `sequence` from the assignment ledger. For each period report whether at least one observation was retained in `period_1_has_profile` and `period_2_has_profile`. Separately, report period eligibility using `period_1_eligible` and `period_2_eligible`. An eligible period has a randomized subject, observed administered amount equal to the prescribed amount, treatment in the planned sequence, an integration anchor, and positive Cmax, AUClast and common-window AUC. Mark `included_in_primary_pairs` when both periods qualify. This DDI exercise uses the DDI eligibility and decision rules above.
- `subject_exposure` has one row per observed period-1 or period-2 profile with retained data, including profiles outside the primary pairs. Give `usubjid`, `period`, `assigned_treatment`, `prescribed_dose_mg`, `administered_dose_mg`, `predose_ng_ml`, `cmax_ng_ml`, `auclast_h_ng_ml` and `auc_window_h_ng_ml`. The predose value is the concentration used to anchor integration at elapsed time zero. Use `null` for unavailable numbers.
- `crossover_model` has one row for each `endpoint`, coded `AUCLAST` and `CMAX`. Give `n_rt` and `n_tr` as the eligible subject counts per sequence, `residual_df`, `gmr`, `ci90_lower`, `ci90_upper`, `period2_vs_period1_ratio` and `within_subject_cv`. Form each subject's log test/reference difference. The average of the RT and TR sequence means gives the treatment contrast, and half of their difference (RT minus TR) gives the period contrast. Use the pooled variance about the two sequence means, with residual degrees of freedom equal to the total number of pairs minus two. Construct a two-sided t interval on the log scale and exponentiate the endpoints. Compute the within-subject CV as the square root of exp(pooled variance / 2) minus one, expressed as a fraction. For an inestimable contrast, report the sequence counts and use `null` for the remaining model fields.
