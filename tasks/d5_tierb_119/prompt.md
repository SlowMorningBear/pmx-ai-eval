# Paired crossover exposure comparison

This is the synthetic agent benchmark task `d5_tierb_119`.

**Study context:** BA/BE, Food Effect & Clinical DDI. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Use complete eligible randomized pairs. Estimate period-adjusted test/reference AUClast and Cmax with 90% confidence intervals. Apply the prespecified decision appropriate to the design.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_primary_pairs`, `auc_gmr`, `auc_ci90_lower`, `auc_ci90_upper`, `cmax_gmr`, `cmax_ci90_lower`, `cmax_ci90_upper`, `decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

Generate `benchmark_evidence` in `solution.json` with the three arrays defined in the public schema and analysis plan.

- `population` gives both period eligibility flags and primary-pair membership for every assigned subject, keyed by `usubjid`.
- `subject_exposure` gives dose and PK endpoint values for every retained period-1 and period-2 profile, keyed by `usubjid` and `period`.
- `crossover_model` gives the period-adjusted estimate, 90% interval, sequence counts and fit diagnostics for each endpoint, keyed by `endpoint`.

Use JSON `null` for unavailable numbers and keep sufficient numeric precision to reproduce the reported summaries.

## Analysis replay

Set `execution_metadata.script_path` to the path relative to this workspace, for example `run_analysis.py`. The evaluator replays the script in a fresh copy of the inputs.
