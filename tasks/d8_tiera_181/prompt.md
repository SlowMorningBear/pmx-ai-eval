# Task: MIDD Virtual Trial Simulation & Labeling — Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) (Tier A) (`d8_tiera_181`)

- **Sub-Domain**: D8 — MIDD Virtual Trial Simulation & Labeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) | Autoimmune & Inflammatory Diseases — **Moderate-to-Severe Plaque Psoriasis**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment Oral with Absorption Lag Time (TLAG) (`Medium`) — Zero concentration prior to TLAG (0.6-1.0h) followed by bi-exponential decline.
- **Cohort & Sampling Scale**: N = 560 subjects, Hybrid Pool: Ph1 Rich + Ph2 Semi-Rich + Ph3 Longitudinal (6 visits) (27,056 rows x 25 columns)
- **Data Realism Tier**: A (Spec provided)
- **Input Data**: `data/pkpd_clean.csv.gz`

## Regulatory Context of Use
Pivotal Phase 1-3 PopPK-driven Monte Carlo virtual trial simulation (N=2000) to compute PTA and support regulatory labeling dosage.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `pta_base_dose_pct`, `pta_high_dose_pct`, `recommended_label_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
