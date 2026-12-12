# Population PK data review and exposure screening

This is the synthetic agent benchmark task `d2_tiera_041`.

**Study context:** Acute Myeloid Leukemia (AML). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Estimate dose-normalized exposure, and regress log dose-normalized AUC on log weight and log renal function. This task measures preprocessing and apparent exposure associations.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_evaluable_window_auc`, `gmean_auc_window_per_mg`, `log_crcl_exposure_association_adjusted_for_log_wt`, `model_scope`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Add the `benchmark_evidence.exposure_screen_population` array to `solution.json`. Generate it from the same analysis as the reported metrics. Include one row with `usubjid` for each subject admitted to the first-period exposure screen. Apply the positive actual-dose, fixed-window AUC, weight, and renal-function requirements from the analysis plan.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
