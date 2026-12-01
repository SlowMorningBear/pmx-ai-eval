# Task: Diagnostics, VPC/NPDE & Convergence Repair — Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset (Tier B) (`d7_tierb_168`)

- **Sub-Domain**: D7 — Diagnostics, VPC/NPDE & Convergence Repair
- **Study Phase & Specialty / Indication**: Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset | Solid Tumor Oncology (Breast, GU, Gyn & Melanoma) — **Unresectable Cutaneous Melanoma**
- **Drug PK/PD Mechanism & Complexity**: Michaelis-Menten Saturable Elimination (Nonlinear PK) (`High`) — ODE dC/dt = input - Vmax*C/(Km+C); supra-proportional AUC/Dose increase with dose.
- **Cohort & Sampling Scale**: N = 750 subjects, Longitudinal Multi-Cycle Oncology (12 cycles, >75k-115k rows) (71,149 rows x 26 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv.gz`

## Regulatory Context of Use
Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_repaired_l_hr`, `tv_v_repaired_l`, `bloq_percentage`, `requires_m3_method`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
