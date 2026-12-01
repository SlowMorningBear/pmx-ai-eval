# Task: PopPK & Covariate Modeling — Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) (Classic: theo_sd (Non-Oncology Respiratory/Metabolic PopPK Reference)) (`d2_classic_030`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) | Respiratory & Pulmonary Diseases — **Severe Eosinophilic Asthma**
- **Drug PK/PD Mechanism & Complexity**: Flip-Flop Kinetics (Sustained-Release / Depot, ka < ke) (`Medium`) — Slow absorption rate (ka ~0.045/h) < elimination rate (ke ~0.24/h); terminal slope reflects ka.
- **Cohort & Sampling Scale**: N = 560 subjects, Hybrid Pool: Ph1 Rich + Ph2 Semi-Rich + Ph3 Longitudinal (6 visits) (27,056 rows x 25 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv.gz`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
