# Task: Mechanistic PK/PD & Exposure-Response — Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) (Tier B) (`d3_tierb_074`)

- **Sub-Domain**: D3 — Mechanistic PK/PD & Exposure-Response
- **Study Phase & Specialty / Indication**: Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) | Cardiovascular & Heart Failure — **Non-Valvular Atrial Fibrillation**
- **Drug PK/PD Mechanism & Complexity**: Dose-Dependent Saturable Oral Bioavailability (`High`) — Solubility-limited F(D) = 1 / (1 + (D/D50)^0.85); sub-proportional AUC/Dose at high doses.
- **Cohort & Sampling Scale**: N = 220 subjects, 5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse) (5,312 rows x 27 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Multi-dose Phase 2b / Oncology Phase 1b-2a exposure-response characterization (E0, Emax, EC50) and response probability.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `e0_baseline`, `emax_true`, `ec50_ng_ml`, `overall_response_rate`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
