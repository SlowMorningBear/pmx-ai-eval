# Held-out structural PK diagnostics

This is the synthetic agent benchmark task `d7_tierb_171`.

**Study context:** Diffuse Large B-Cell Lymphoma (DLBCL). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Check the supplied starter assumptions, fit the specified structural candidate on training median summaries, and report its held-out log-concentration error. Document the design's identifiability limitation.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `period1_postdose_blq_pct`, `training_subject_count`, `holdout_subject_count`, `training_censored_bin_count`, `holdout_censored_bin_count`, `fit_status`, `heldout_starter_log_rmse`, `heldout_candidate_log_rmse`, `heldout_refitted_baseline_log_rmse`, `holdout_candidate_quantified_log_rmse`, `training_candidate_soft_l1_loss`, `identifiability_limit`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Include a `benchmark_evidence` object in `solution.json` with these three arrays. Use the same analysis that produces the numerical metrics.

- `population` contains one row per subject eligible for structural modeling. Use `usubjid` and `split` (`TRAIN` or `HOLDOUT`). Apply the documented actual-dose and weight eligibility before assigning the split.
- `holdout_bins` contains one row per holdout nominal bin for a completed fit. Use `nominal_time_h`, `recorded_time_h`, `n_observations`, `censored`, `quantified_median_ng_ml`, `candidate_log_residual`, and `refitted_baseline_log_residual`. Use null for the quantified median of a censored bin. Count admitted postdose rows before summarizing each bin.
- `residual_direction` contains a row keyed by `diagnostic: QUANTIFIED_HOLDOUT_BINS`. Report `n_quantified` and `n_negative` for the candidate residuals on quantified bins. Set `direction` to `ALL_UNDERPREDICTED` if all are strictly negative, `ALL_OVERPREDICTED` if all are strictly positive, `OTHER` otherwise, or `NOT_EVALUABLE` if there are no quantified residuals. Report `model_use` as `CAUTION_SYSTEMATIC_BIAS` when all residuals have the same strict sign, `NO_UNIFORM_DIRECTION` otherwise, or `NOT_EVALUABLE` with no quantified residuals. Describe the implication in your conclusion.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
