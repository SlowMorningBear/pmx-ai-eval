# Task: PopPK & Covariate Modeling — Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) (Tier B) (`d2_tierb_044`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) | Hematologic Malignancies — **Chronic Lymphocytic Leukemia (CLL)**
- **Drug PK/PD Mechanism & Complexity**: Time-Dependent Auto-Induction (Multi-Cycle CL Escalation) (`High`) — Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.
- **Cohort & Sampling Scale**: N = 120 subjects, Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse) (4,662 rows x 26 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
