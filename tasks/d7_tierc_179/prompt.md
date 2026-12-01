# Task: Diagnostics, VPC/NPDE & Convergence Repair — Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) (Tier C) (`d7_tierc_179`)

- **Sub-Domain**: D7 — Diagnostics, VPC/NPDE & Convergence Repair
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) | Autoimmune & Inflammatory Diseases — **Moderate-to-Severe Rheumatoid Arthritis**
- **Drug PK/PD Mechanism & Complexity**: Time-Dependent Auto-Induction (Multi-Cycle CL Escalation) (`High`) — Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.
- **Cohort & Sampling Scale**: N = 850 subjects, Hybrid Ph1 Rich + Ph2/3 16-Visit Longitudinal (>105,000 rows) (107,600 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv.gz`

## Regulatory Context of Use
Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_repaired_l_hr`, `tv_v_repaired_l`, `bloq_percentage`, `requires_m3_method`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
