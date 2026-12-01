# Task: Diagnostics, VPC/NPDE & Convergence Repair — Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) (Tier B) (`d7_tierb_165`)

- **Sub-Domain**: D7 — Diagnostics, VPC/NPDE & Convergence Repair
- **Study Phase & Specialty / Indication**: Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) | Solid Tumor Oncology (Breast, GU, Gyn & Melanoma) — **HER2+/TNBC Breast Cancer**
- **Drug PK/PD Mechanism & Complexity**: Enterohepatic Recirculation (EHC Secondary Peak) (`High`) — Gallbladder emptying pulse at 5-7h post-dose producing physiological secondary concentration peak.
- **Cohort & Sampling Scale**: N = 120 subjects, Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse) (4,662 rows x 26 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_repaired_l_hr`, `tv_v_repaired_l`, `bloq_percentage`, `requires_m3_method`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
