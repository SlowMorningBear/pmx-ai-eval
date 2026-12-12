# Population PK data review and exposure screening

This is the synthetic agent benchmark task `d2_tierc_054`.

**Study context:** Systemic Lupus Erythematosus (SLE). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Estimate dose-normalized exposure, and regress log dose-normalized AUC on log weight and log renal function. This task measures preprocessing and apparent exposure associations.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_evaluable_window_auc`, `gmean_auc_window_per_mg`, `log_crcl_exposure_association_adjusted_for_log_wt`, `model_scope`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Also analyze the separate repeated-dose cohort using docs/repeat_pk.md, docs/repeat_pk.json and data/repeat_pk/. Supply all six rp_ tables. Keep original metrics, operations and exclusion accounting scoped to the isolated occasions. Validation outcomes are withheld.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
