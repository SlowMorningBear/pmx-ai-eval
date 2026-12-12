# Data assembly and noncompartmental exposure

This is the synthetic agent benchmark task `d1_tiera_006`.

**Study context:** BA/BE, Food Effect & Clinical DDI. **Scope:** generic synthetic compound, separate single-dose PK occasions.

Compute period-1 Cmax and AUClast, a common-window AUC, and the count with a reliable terminal extrapolation.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `gmean_cmax_ng_ml`, `gmean_auclast_h_ng_ml`, `gmean_auc_window_h_ng_ml`, `n_reliable_aucinf`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.

Generate `benchmark_evidence` in `solution.json` with the three original arrays defined in the public schema and analysis plan. Use one row per assigned period-1 subject in each array, keyed by `usubjid` and `period`.

- `population` gives primary membership and endpoint-specific eligibility flags.
- `subject_exposure` gives Cmax, AUClast, common-window AUC, and reliable AUCinf.
- `terminal_diagnostics` gives the actual times and terminal fit results used to establish window coverage and AUCinf reliability.

Use JSON `null` for unavailable numbers and keep sufficient numeric precision to reproduce the reported summaries.

## Seven-day substudy

Also analyze the separate cohort in data/repeat/ using docs/repeat_plan.md and
docs/repeat_plan.json. Append four arrays to benchmark_evidence. Each record
uses subject as the participant key except the single inference record.
Keep the original four summary metrics unchanged in scope. Inference credit requires correct subject IDs,
dose counts and eligibility statuses in repeat_pairs. Predose concentrations
and prior dose gaps receive separate credit. Numerical tolerance for these four arrays
is 0.000001 plus 0.000001 times the absolute reference value, with exact counts,
IDs, flags, statuses and missingness.

## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
