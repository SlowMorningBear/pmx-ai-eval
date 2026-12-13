# Paired crossover exposure comparison

This is the synthetic agent benchmark task `d5_tierc_128`.

**Study context:** Non-Valvular Atrial Fibrillation. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Use complete eligible randomized pairs. Estimate period-adjusted test/reference AUClast and Cmax with 90% confidence intervals. Apply the prespecified decision appropriate to the design.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_primary_pairs`, `auc_gmr`, `auc_ci90_lower`, `auc_ci90_upper`, `cmax_gmr`, `cmax_ci90_lower`, `cmax_ci90_upper`, `decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Reconstruct the dated specimen decisions in docs/source_review.md using docs/source_plan.json and data/source/history.csv. Add all five source_ tables. Use period-one SEQUENCE for D1. Keep the original answers on the original adjudications. Your unchanged analysis may be rerun with reordered or withdrawn source events.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
