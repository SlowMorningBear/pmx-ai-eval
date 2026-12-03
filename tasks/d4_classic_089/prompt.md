# Observed exposure in special populations

This is the synthetic agent benchmark task `d4_classic_089`.

**Study context:** Chronic Kidney Disease (CKD Stages 2-5). **Scope:** generic synthetic compound, separate single-dose PK occasions.

Compare dose-normalized observed exposure across the declared organ or age strata. Assess whether a clinical decision target is supported.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `mild_to_normal_auc_window_per_mg_ratio`, `moderate_to_normal_auc_window_per_mg_ratio`, `severe_to_normal_auc_window_per_mg_ratio`, `dose_decision`. Your main script must create both `solution.json` and `script_metrics.json` on a clean run. The latter must contain the same flat metric keys and values as the solution's `metrics`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.
