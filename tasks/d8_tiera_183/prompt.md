# Prespecified exposure-attainment scenarios

This is the synthetic agent benchmark task `d8_tiera_183`.

**Study context:** Early Alzheimer's Disease (Amyloid mAb). **Scope:** two-compartment disposition with a lumped saturable clearance term when enabled.

Use directly observed eligible dose cohorts to estimate exposure attainment and uncertainty. Report unsupported doses and apply the public scenario decision rule.

Use the exported study records, protocol, and prespecified analysis plan. Produce an executable analysis and `solution.json` with `metrics` containing `attainment_decision`, `selected_scenario_dose`, `candidate_1_observed_subjects`, `candidate_1_observed_attainment_pct`, `candidate_1_virtual_pta_pct`, `candidate_2_observed_subjects`, `candidate_2_observed_attainment_pct`, `candidate_2_virtual_pta_pct`, `candidate_3_observed_subjects`, `candidate_3_observed_attainment_pct`, `candidate_3_virtual_pta_pct`. Record sample actions and population accounting under the provided schema. Keep unresolved data in the observed analysis and disclose assumptions.
