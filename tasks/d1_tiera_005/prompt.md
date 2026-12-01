# Task: Data Assembly, QC & NCA — Phase 1 FIH SAD (Healthy Volunteers) (Tier A) (`d1_tiera_005`)

- **Sub-Domain**: D1 — Data Assembly, QC & NCA
- **Study Phase & Specialty / Indication**: Phase 1 FIH SAD (Healthy Volunteers) | Healthy Volunteers & Clinical Pharmacology — **FIH SAD / MAD Healthy Adults**
- **Drug PK/PD Mechanism & Complexity**: Enterohepatic Recirculation (EHC Secondary Peak) (`High`) — Gallbladder emptying pulse at 5-7h post-dose producing physiological secondary concentration peak.
- **Cohort & Sampling Scale**: N = 24 subjects, Intensive Rich (14 pts, 0-72h) (360 rows x 24 columns)
- **Data Realism Tier**: A (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Primary Phase 1 SAD/MAD/BE PK dataset assembly, defensive QC, and Cycle 1 NCA exposure summary.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmean_cmax_ng_ml`, `gmean_auclast_hr_ng_ml`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
