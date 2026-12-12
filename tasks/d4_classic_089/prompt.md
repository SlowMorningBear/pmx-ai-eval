# Observed exposure in special populations

This is the synthetic agent benchmark task `d4_classic_089`.

**Study context:** Chronic Kidney Disease (CKD Stages 2-5). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Compare dose-normalized observed exposure across the declared organ or age strata. Assess whether a clinical decision target is supported.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `mild_to_normal_auc_window_per_mg_ratio`, `moderate_to_normal_auc_window_per_mg_ratio`, `severe_to_normal_auc_window_per_mg_ratio`, `dose_decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
