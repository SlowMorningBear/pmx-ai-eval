# Paired crossover exposure comparison

This is the synthetic agent benchmark task `d5_classic_112`.

**Study context:** BA/BE, Food Effect & Clinical DDI. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Use complete eligible randomized pairs. Estimate period-adjusted test/reference AUClast and Cmax with 90% confidence intervals. Apply the prespecified decision appropriate to the design.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_primary_pairs`, `auc_gmr`, `auc_ci90_lower`, `auc_ci90_upper`, `cmax_gmr`, `cmax_ci90_lower`, `cmax_ci90_upper`, `decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

## Analysis replay

Set `execution_metadata.script_path` to the path relative to this workspace, for example `run_analysis.py`. The evaluator replays the script in a fresh copy of the inputs.
