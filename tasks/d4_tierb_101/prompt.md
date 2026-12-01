# Task: Special Populations & Organ Impairment — Translational / Pediatric Bridging Study (Tier B) (`d4_tierb_101`)

- **Sub-Domain**: D4 — Special Populations & Organ Impairment
- **Study Phase & Specialty / Indication**: Translational / Pediatric Bridging Study | Pediatrics & Rare Genetic Diseases — **Pediatric Rare Metabolic / Lysosomal**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment IV Infusion (Bi-Exponential) (`Medium`) — 1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.
- **Cohort & Sampling Scale**: N = 48 subjects, Adult Rich Reference + Pediatric Sparse Opportunistic (6 pts) (440 rows x 26 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv`

## Regulatory Context of Use
Dedicated organ-impairment exposure ratio (GMR) evaluation or pediatric maturation/allometric bridging.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_moderate_vs_normal_auc`, `gmr_severe_vs_normal_auc`, `recommended_severe_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
