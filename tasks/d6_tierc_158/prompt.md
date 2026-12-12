# Biologic exposure and longitudinal immunogenicity review

This is the synthetic agent benchmark task `d6_tierc_158`.

**Study context:** Unresectable Cutaneous Melanoma. **Scope:** two-compartment disposition with a lumped saturable clearance term when enabled.

Summarize first-dose exposure, second-cycle predose, and treatment-emergent ADA counts. Evaluate what the available endpoints support.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `gmean_cmax_ng_ml`, `gmean_auc_window_h_ng_ml`, `gmean_cycle2_predose_ng_ml`, `n_observed_postbaseline_ada_subjects`, `n_exploratory_postbaseline_ada_subjects`, `rp2d_status`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Add the `benchmark_evidence.observed_postbaseline_ada_population` array to `solution.json`. Generate it from the same analysis as the reported metrics. Include one row per subject with at least one retained `EVID=0` observation after period 1 with `ADA_STATUS=1`. Use `usubjid` and the ledger's `cohort` code, either `RANDOMIZED` or `EXPLORATORY_LEAD_IN`.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
