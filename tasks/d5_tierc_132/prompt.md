# Task: DDI, Food Effect & Bioequivalence — Phase 1 2x2 Crossover BA/BE or DDI (Tier C) (`d5_tierc_132`)

- **Sub-Domain**: D5 — DDI, Food Effect & Bioequivalence
- **Study Phase & Specialty / Indication**: Phase 1 2x2 Crossover BA/BE or DDI | Healthy Volunteers & Clinical Pharmacology — **FIH SAD / MAD Healthy Adults**
- **Drug PK/PD Mechanism & Complexity**: Enterohepatic Recirculation (EHC Secondary Peak) (`High`) — Gallbladder emptying pulse at 5-7h post-dose producing physiological secondary concentration peak.
- **Cohort & Sampling Scale**: N = 32 subjects, 2-Period Crossover Intensive (14 pts/period) (896 rows x 43 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
2x2 crossover BE/food-effect 90% CI evaluation or CYP3A4 inhibitor DDI exposure ratio assessment.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_auc`, `ci90_lower`, `ci90_upper`, `be_criteria_met`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
