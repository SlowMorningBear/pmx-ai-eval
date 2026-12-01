# Task: Data Assembly, QC & NCA — Phase 1 MAD Multi-Day (Healthy Volunteers) (Tier A) (`d1_tiera_006`)

- **Sub-Domain**: D1 — Data Assembly, QC & NCA
- **Study Phase & Specialty / Indication**: Phase 1 MAD Multi-Day (Healthy Volunteers) | Healthy Volunteers & Clinical Pharmacology — **BA/BE, Food Effect & Clinical DDI**
- **Drug PK/PD Mechanism & Complexity**: 1-Compartment Linear First-Order Oral (`Low`) — Mono-exponential elimination with ka >> ke.
- **Cohort & Sampling Scale**: N = 36 subjects, Day 1 Rich + Days 2-7 Troughs + Day 7 Rich (3 cycles) (1,296 rows x 25 columns)
- **Data Realism Tier**: A (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Primary Phase 1 SAD/MAD/BE PK dataset assembly, defensive QC, and Cycle 1 NCA exposure summary.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `gmean_cmax_ng_ml`, `gmean_auclast_hr_ng_ml`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
