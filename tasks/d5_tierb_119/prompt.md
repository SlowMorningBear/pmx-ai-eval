# Task: DDI, Food Effect & Bioequivalence — Phase 1 2x2 Crossover BA/BE or DDI (Tier B) (`d5_tierb_119`)

- **Sub-Domain**: D5 — DDI, Food Effect & Bioequivalence
- **Study Phase & Specialty / Indication**: Phase 1 2x2 Crossover BA/BE or DDI | Healthy Volunteers & Clinical Pharmacology — **BA/BE, Food Effect & Clinical DDI**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment IV Infusion (Bi-Exponential) (`Medium`) — 1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.
- **Cohort & Sampling Scale**: N = 32 subjects, 2-Period Crossover Intensive (14 pts/period) (896 rows x 25 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
2x2 crossover BE/food-effect 90% CI evaluation or CYP3A4 inhibitor DDI exposure ratio assessment.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_auc`, `ci90_lower`, `ci90_upper`, `be_criteria_met`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
