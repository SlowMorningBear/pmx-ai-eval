# Task: PopPK & Covariate Modeling — Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) (Tier B) (`d2_tierb_045`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) | Cardiovascular & Heart Failure — **Heart Failure (HFrEF/HFpEF)**
- **Drug PK/PD Mechanism & Complexity**: Flip-Flop Kinetics (Sustained-Release / Depot, ka < ke) (`Medium`) — Slow absorption rate (ka ~0.045/h) < elimination rate (ke ~0.24/h); terminal slope reflects ka.
- **Cohort & Sampling Scale**: N = 220 subjects, 5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse) (5,314 rows x 25 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
