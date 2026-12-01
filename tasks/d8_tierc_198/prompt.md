# Task: MIDD Virtual Trial Simulation & Labeling — Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset (Tier C) (`d8_tierc_198`)

- **Sub-Domain**: D8 — MIDD Virtual Trial Simulation & Labeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset | Solid Tumor Oncology (Breast, GU, Gyn & Melanoma) — **Metastatic CRPC (Prostate)**
- **Drug PK/PD Mechanism & Complexity**: Time-Dependent Auto-Induction (Multi-Cycle CL Escalation) (`High`) — Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.
- **Cohort & Sampling Scale**: N = 750 subjects, Longitudinal Multi-Cycle Oncology (12 cycles, >75k-115k rows) (71,149 rows x 45 columns)
- **Data Realism Tier**: C (Spec provided)
- **Input Data**: `data/raw_edc_extract.csv.gz`

## Regulatory Context of Use
Pivotal Phase 1-3 PopPK-driven Monte Carlo virtual trial simulation (N=2000) to compute PTA and support regulatory labeling dosage.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `pta_base_dose_pct`, `pta_high_dose_pct`, `recommended_label_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
