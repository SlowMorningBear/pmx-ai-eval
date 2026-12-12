# Observed exposure in special populations

This is the synthetic agent benchmark task `d4_tiera_092`.

**Study context:** Pediatric Acute Lymphoblastic Leukemia. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Compare dose-normalized observed exposure across the declared organ or age strata. Assess whether a clinical decision target is supported.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_adult_evaluable`, `n_pediatric_evaluable`, `pediatric_to_adult_auc_window_per_mg_ratio`, `dose_decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

## Rubric 3 evidence

Add the `benchmark_evidence.stratified_exposure_population` array to `solution.json`. Generate it from the same analysis as the reported metrics. Include one row per subject with evaluable first-period fixed-window AUC normalized by actual dose. Use `usubjid` and `stratum`, with `ADULT` for the adult reference and `PEDIATRIC` for the pooled pediatric strata.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
