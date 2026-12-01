# Task: MIDD Virtual Trial Simulation & Labeling — Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) (Tier A) (`d8_tiera_182`)

- **Sub-Domain**: D8 — MIDD Virtual Trial Simulation & Labeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) | Autoimmune & Inflammatory Diseases — **Systemic Lupus Erythematosus (SLE)**
- **Drug PK/PD Mechanism & Complexity**: Time-Dependent Auto-Induction (Multi-Cycle CL Escalation) (`High`) — Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.
- **Cohort & Sampling Scale**: N = 850 subjects, Hybrid Ph1 Rich + Ph2/3 16-Visit Longitudinal (>105,000 rows) (109,072 rows x 25 columns)
- **Data Realism Tier**: A (Spec provided)
- **Input Data**: `data/pkpd_clean.csv.gz`

## Regulatory Context of Use
Pivotal Phase 1-3 PopPK-driven Monte Carlo virtual trial simulation (N=2000) to compute PTA and support regulatory labeling dosage.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `pta_base_dose_pct`, `pta_high_dose_pct`, `recommended_label_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
