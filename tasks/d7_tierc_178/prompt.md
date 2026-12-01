# Task: Diagnostics, VPC/NPDE & Convergence Repair — Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) (Tier C) (`d7_tierc_178`)

- **Sub-Domain**: D7 — Diagnostics, VPC/NPDE & Convergence Repair
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) | Metabolic & Endocrine Disorders — **MASH / NASH (Fibrosis F2-F3)**
- **Drug PK/PD Mechanism & Complexity**: Michaelis-Menten Saturable Elimination (Nonlinear PK) (`High`) — ODE dC/dt = input - Vmax*C/(Km+C); supra-proportional AUC/Dose increase with dose.
- **Cohort & Sampling Scale**: N = 560 subjects, Hybrid Pool: Ph1 Rich + Ph2 Semi-Rich + Ph3 Longitudinal (6 visits) (26,547 rows x 44 columns)
- **Data Realism Tier**: C (Spec provided)
- **Input Data**: `data/raw_edc_extract.csv.gz`

## Regulatory Context of Use
Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_repaired_l_hr`, `tv_v_repaired_l`, `bloq_percentage`, `requires_m3_method`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
