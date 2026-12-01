# Task: Data Assembly, QC & NCA — Phase 1 2x2 Crossover BA/BE or DDI (Tier B) (`d1_tierb_013`)

- **Sub-Domain**: D1 — Data Assembly, QC & NCA
- **Study Phase & Specialty / Indication**: Phase 1 2x2 Crossover BA/BE or DDI | Healthy Volunteers & Clinical Pharmacology — **FIH SAD / MAD Healthy Adults**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment Oral with Absorption Lag Time (TLAG) (`Medium`) — Zero concentration prior to TLAG (0.6-1.0h) followed by bi-exponential decline.
- **Cohort & Sampling Scale**: N = 32 subjects, 2-Period Crossover Intensive (14 pts/period) (896 rows x 24 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Primary Phase 1 SAD/MAD/BE PK dataset assembly, defensive QC, and Cycle 1 NCA exposure summary.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmean_cmax_ng_ml`, `gmean_auclast_hr_ng_ml`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
