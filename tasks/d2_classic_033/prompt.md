# Task: PopPK & Covariate Modeling — Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) (Classic: wbcSim (Oncology PopPK/PD Reference)) (`d2_classic_033`)

- **Sub-Domain**: D2 — PopPK & Covariate Modeling
- **Study Phase & Specialty / Indication**: Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) | Solid Tumor Oncology (Thoracic & GI) — **NSCLC (EGFR/KRAS-mutant)**
- **Drug PK/PD Mechanism & Complexity**: Michaelis-Menten Saturable Elimination (Nonlinear PK) (`High`) — ODE dC/dt = input - Vmax*C/(Km+C); supra-proportional AUC/Dose increase with dose.
- **Cohort & Sampling Scale**: N = 120 subjects, Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse) (5,016 rows x 26 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_l_hr`, `tv_v_l`, `beta_crcl_on_cl`, `significant_covariates_on_cl`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
