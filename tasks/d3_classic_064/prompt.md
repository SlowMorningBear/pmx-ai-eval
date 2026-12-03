# Longitudinal PK/PD and exposure response

This is the synthetic agent benchmark task `d3_classic_064`.

**Study context:** Metastatic Colorectal Cancer (mCRC). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Analyze the randomized dose cohorts. Compare within-subject biomarker changes and the time of the PD extremum against PK Tmax. Report dose-normalized exposure.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `n_paired_baseline_and_postdose`, `median_change_from_pd_baseline`, `median_pd_extremum_minus_pk_tmax_h`, `gmean_auc_window_per_mg`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.
