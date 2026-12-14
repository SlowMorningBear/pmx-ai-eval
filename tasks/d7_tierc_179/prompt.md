# Held-out structural PK diagnostics

This is the synthetic agent benchmark task `d7_tierc_179`.

**Study context:** Moderate-to-Severe Rheumatoid Arthritis. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Check the supplied starter assumptions, fit the specified structural candidate on training median summaries, and report its held-out log-concentration error. Document the design's identifiability limitation.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `period1_postdose_blq_pct`, `training_subject_count`, `holdout_subject_count`, `training_censored_bin_count`, `holdout_censored_bin_count`, `fit_status`, `heldout_starter_log_rmse`, `heldout_candidate_log_rmse`, `heldout_refitted_baseline_log_rmse`, `holdout_candidate_quantified_log_rmse`, `training_candidate_soft_l1_loss`, `identifiability_limit`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Complete the separately scoped model substudy in docs/model_plan.json with data/model/. Use the declared calibration and prediction partitions. Keep supported inference and identify which parameters or predictions the supplied evidence cannot support.

Audit both PBPK holdouts in model_events using the recorded event times. Check mass conservation from reported amounts. Your program may be replayed after a missing source value is received. See docs/model_plan.json.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
