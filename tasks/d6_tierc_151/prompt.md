# Biologic exposure and longitudinal immunogenicity review

This is the synthetic agent benchmark task `d6_tierc_151`.

**Study context:** NSCLC (EGFR/KRAS-mutant). **Scope:** two-compartment disposition with a lumped saturable clearance term when enabled.

Summarize first-dose exposure, second-cycle predose, and observed postbaseline ADA counts. Evaluate what the available endpoints support.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `gmean_cmax_ng_ml`, `gmean_auc_window_h_ng_ml`, `gmean_cycle2_predose_ng_ml`, `n_observed_postbaseline_ada_subjects`, `n_exploratory_postbaseline_ada_subjects`, `rp2d_status`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. Apply each analysis population to the corresponding output.

Also analyze the separate IV and SC cohort using data/route151/ and docs/route151.md. Add its seven route_ tables. Keep the original metrics, ledger counts and exclusion log scoped to the original IV study. Its observed ADA flags have a different definition.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
