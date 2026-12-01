# Task: Data Assembly, QC & NCA — Phase 1 MAD Multi-Day (Healthy Volunteers) (Tier C) (`d1_tierc_020`)

- **Sub-Domain**: D1 — Data Assembly, QC & NCA
- **Study Phase & Specialty / Indication**: Phase 1 MAD Multi-Day (Healthy Volunteers) | Healthy Volunteers & Clinical Pharmacology — **BA/BE, Food Effect & Clinical DDI**
- **Drug PK/PD Mechanism & Complexity**: Enterohepatic Recirculation (EHC Secondary Peak) (`High`) — Gallbladder emptying pulse at 5-7h post-dose producing physiological secondary concentration peak.
- **Cohort & Sampling Scale**: N = 36 subjects, Day 1 Rich + Days 2-7 Troughs + Day 7 Rich (3 cycles) (1,200 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
Primary Phase 1 SAD/MAD/BE PK dataset assembly, defensive QC, and Cycle 1 NCA exposure summary.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmean_cmax_ng_ml`, `gmean_auclast_hr_ng_ml`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
