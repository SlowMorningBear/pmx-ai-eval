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

For the diagnostic model cohort, join observations to the single administration record in data/administration.csv by USUBJID and PERIOD. Use only subject-periods in diagnostic.period whose ADMINISTERED_DOSE_MG equals diagnostic.dose_mg exactly. Use measured concentrations directly at that fixed dose for training and holdout. A different actual dose makes the subject-period ineligible for this model cohort only. Keep its source records and apply the usual rules for the postdose BLQ estimand, operations accounting, sample disposition and other analyses.

Use the weight range, subject split, censoring, structural model assumptions and bounded training objective in the diagnostic section of analysis_plan.json. Reconstruct the median recorded time in each nominal bin and evaluate the fixed starter, the independently training-refitted one-compartment baseline and the structural candidate in holdout. Report both censored bin counts, the training candidate objective, and its quantified-only holdout RMSE. Select one identifiability limitation from the schema and explain the study-specific evidence in assumptions_and_deviations.
