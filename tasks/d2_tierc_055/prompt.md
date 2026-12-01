# Task: PopPK & Covariate Modeling — Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) (Tier C) (`d2_tierc_055`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) | Neurology & CNS Disorders — **Early Alzheimer's Disease (Amyloid mAb)**
- **Drug PK/PD Mechanism & Complexity**: Flip-Flop Kinetics (Sustained-Release / Depot, ka < ke) (`Medium`) — Slow absorption rate (ka ~0.045/h) < elimination rate (ke ~0.24/h); terminal slope reflects ka.
- **Cohort & Sampling Scale**: N = 220 subjects, 5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse) (5,310 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
