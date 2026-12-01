# Task: Special Populations & Organ Impairment — Phase 1 Dedicated Organ Impairment (Renal/Hepatic) (Classic: mavoglurant (Renal/Hepatic Organ Impairment Reference)) (`d4_classic_089`)

- **Sub-Domain**: D4 — Special Populations & Organ Impairment
- **Study Phase & Specialty / Indication**: Phase 1 Dedicated Organ Impairment (Renal/Hepatic) | Renal & Hepatic Organ Impairment — **Chronic Kidney Disease (CKD Stages 2-5)**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment IV Infusion (Bi-Exponential) (`Medium`) — 1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.
- **Cohort & Sampling Scale**: N = 40 subjects, 4-Strata Intensive Extended (15 pts, 0-96h) (600 rows x 25 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Dedicated organ-impairment exposure ratio (GMR) evaluation or pediatric maturation/allometric bridging.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_moderate_vs_normal_auc`, `gmr_severe_vs_normal_auc`, `recommended_severe_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
