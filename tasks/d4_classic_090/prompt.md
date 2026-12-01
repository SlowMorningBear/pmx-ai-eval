# Task: Special Populations & Organ Impairment — Translational / Pediatric Bridging Study (Classic: pheno_sd (nlmixr2data Neonatal/Pediatric Phenobarbital)) (`d4_classic_090`)

- **Sub-Domain**: D4 — Special Populations & Organ Impairment
- **Study Phase & Specialty / Indication**: Translational / Pediatric Bridging Study | Pediatrics & Rare Genetic Diseases — **Pediatric Acute Lymphoblastic Leukemia**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment Oral with Absorption Lag Time (TLAG) (`Medium`) — Zero concentration prior to TLAG (0.6-1.0h) followed by bi-exponential decline.
- **Cohort & Sampling Scale**: N = 48 subjects, Adult Rich Reference + Pediatric Sparse Opportunistic (6 pts) (452 rows x 26 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Dedicated organ-impairment exposure ratio (GMR) evaluation or pediatric maturation/allometric bridging.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmr_moderate_vs_normal_auc`, `gmr_severe_vs_normal_auc`, `recommended_severe_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
