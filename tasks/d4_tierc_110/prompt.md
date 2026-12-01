# Task: Special Populations & Organ Impairment — Phase 1 Dedicated Organ Impairment (Renal/Hepatic) (Tier C) (`d4_tierc_110`)

- **Sub-Domain**: D4 — Special Populations & Organ Impairment
- **Study Phase & Specialty / Indication**: Phase 1 Dedicated Organ Impairment (Renal/Hepatic) | Renal & Hepatic Organ Impairment — **Chronic Kidney Disease (CKD Stages 2-5)**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment IV Infusion (Bi-Exponential) (`Medium`) — 1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.
- **Cohort & Sampling Scale**: N = 40 subjects, 4-Strata Intensive Extended (15 pts, 0-96h) (577 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
Dedicated organ-impairment exposure ratio (GMR) evaluation or pediatric maturation/allometric bridging.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_moderate_vs_normal_auc`, `gmr_severe_vs_normal_auc`, `recommended_severe_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
