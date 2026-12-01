# Task: PopPK & Covariate Modeling — Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) (Tier C) (`d2_tierc_057`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) | Neurology & CNS Disorders — **Refractory Focal Epilepsy**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment Oral with Absorption Lag Time (TLAG) (`Medium`) — Zero concentration prior to TLAG (0.6-1.0h) followed by bi-exponential decline.
- **Cohort & Sampling Scale**: N = 850 subjects, Hybrid Ph1 Rich + Ph2/3 16-Visit Longitudinal (>105,000 rows) (107,600 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv.gz`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
