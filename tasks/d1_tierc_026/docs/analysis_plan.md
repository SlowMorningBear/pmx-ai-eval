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

Summarize the period-1 PK endpoints as geometric means of positive values in the primary population. For AUCinf use the last three positive observations strictly after observed Tmax. Require a negative log-linear slope, R² of at least 0.80, and no more than 20% extrapolated AUC.

## Evidence for reproducibility

Report these arrays under `benchmark_evidence` in `solution.json`. Each array contains one row per assigned period-1 subject and identifies the subject and occasion with `usubjid` and `period`. Use the adjudicated observed profiles throughout.

- `population` gives `in_primary_population` for a non-exploratory subject with a period-1 retained profile and a positive administered dose. The flags `cmax_eligible`, `auclast_eligible` and `auc_window_eligible` require primary membership and a finite positive value for their respective endpoints. The flag `aucinf_reliable` requires primary membership and an AUCinf meeting the terminal rules above.
- `subject_exposure` gives `cmax_ng_ml`, `auclast_h_ng_ml`, `auc_window_h_ng_ml` and `aucinf_h_ng_ml`. Use `null` for unavailable endpoints. Evaluate common-window coverage and AUCinf reliability independently.
- `terminal_diagnostics` gives `tmax_h` and `last_auc_time_h`, the last actual elapsed time contributing to AUClast. Give `terminal_r_squared` for a candidate fit whenever three terminal points and positive log-concentration variance are available. Give `lambda_z_per_h` and `extrapolated_fraction` when the candidate slope is negative and R² is at least 0.80. The extrapolated fraction is the last terminal concentration divided by lambda-z, expressed as a fraction of AUClast plus that projected area. Use `null` for unavailable diagnostics.
