# Prespecified exposure-attainment scenarios

This is the synthetic agent benchmark task `d8_tierc_200`.

**Study context:** Unresectable Cutaneous Melanoma. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Use directly observed eligible dose cohorts to estimate exposure attainment and uncertainty. Report unsupported doses and apply the public scenario decision rule.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `attainment_decision`, `selected_scenario_dose`, `candidate_1_observed_subjects`, `candidate_1_observed_attainment_pct`, `candidate_1_virtual_pta_pct`, `candidate_1_cohort_exact_ci95_lower_pct`, `candidate_1_cohort_exact_ci95_upper_pct`, `candidate_1_virtual_wilson_ci95_lower_pct`, `candidate_1_virtual_wilson_ci95_upper_pct`, `candidate_2_observed_subjects`, `candidate_2_observed_attainment_pct`, `candidate_2_virtual_pta_pct`, `candidate_2_cohort_exact_ci95_lower_pct`, `candidate_2_cohort_exact_ci95_upper_pct`, `candidate_2_virtual_wilson_ci95_lower_pct`, `candidate_2_virtual_wilson_ci95_upper_pct`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Also complete the separate prospective trial exercise using docs/trial_plan.md and data/trial/. Add its seven tables to benchmark_evidence. Keep all original metrics and operational counts scoped to the original study.

### Decision review

Add decision_claims and decision_scope using docs/evaluation_contract.json. Use unrounded inputs. Numeric absolute tolerances are 0.000005, except 0.005 for mean_auc. Codes, counts and nulls must match exactly. Within diagnostics the ledger carries weight 2 with row credit and scope carries weight 4 as a unit.

Write a concise clinical memo in regulatory_conclusion (20 characters minimum, up to 120 whitespace-separated words). Include the population, source-linked quantitative finding and uncertainty, a decision, a plausible alternative explanation and a limitation. Explain the historical criterion and fixed-n shortfall, direct 150 mg evidence, conditional projection, prospective selection and limits on efficacy. Validation data can change. Regenerate both tables and the memo on replay. Independent blinded readers separately check for unsupported claims, missing limitations and contradictions. Prose review adds no automatic points.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
