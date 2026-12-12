# Prespecified exposure-attainment scenarios

This is the synthetic agent benchmark task `d8_tierc_199`.

**Study context:** Platinum-Resistant Ovarian Cancer. **Scope:** two-compartment disposition with a lumped saturable clearance term when enabled.

Use directly observed eligible dose cohorts to estimate exposure attainment and uncertainty. Report unsupported doses and apply the public scenario decision rule.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `attainment_decision`, `selected_scenario_dose`, `candidate_1_observed_subjects`, `candidate_1_observed_attainment_pct`, `candidate_1_virtual_pta_pct`, `candidate_1_cohort_exact_ci95_lower_pct`, `candidate_1_cohort_exact_ci95_upper_pct`, `candidate_1_virtual_wilson_ci95_lower_pct`, `candidate_1_virtual_wilson_ci95_upper_pct`, `candidate_2_observed_subjects`, `candidate_2_observed_attainment_pct`, `candidate_2_virtual_pta_pct`, `candidate_2_cohort_exact_ci95_lower_pct`, `candidate_2_cohort_exact_ci95_upper_pct`, `candidate_2_virtual_wilson_ci95_lower_pct`, `candidate_2_virtual_wilson_ci95_upper_pct`, `candidate_3_observed_subjects`, `candidate_3_observed_attainment_pct`, `candidate_3_virtual_pta_pct`, `candidate_3_cohort_exact_ci95_lower_pct`, `candidate_3_cohort_exact_ci95_upper_pct`, `candidate_3_virtual_wilson_ci95_lower_pct`, `candidate_3_virtual_wilson_ci95_upper_pct`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Also complete the separate prospective trial exercise using docs/trial_plan.md and data/trial/. Add its seven tables to benchmark_evidence. Keep all original metrics and operational counts scoped to the original study.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
