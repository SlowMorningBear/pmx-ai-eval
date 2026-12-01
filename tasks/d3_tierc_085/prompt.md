# Task: Mechanistic PK/PD & Exposure-Response — Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) (Tier C) (`d3_tierc_085`)

- **Sub-Domain**: D3 — Mechanistic PK/PD & Exposure-Response
- **Study Phase & Specialty / Indication**: Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) | Solid Tumor Oncology (Thoracic & GI) — **Metastatic Colorectal Cancer (mCRC)**
- **Drug PK/PD Mechanism & Complexity**: Mechanistic Indirect Response (IDR Type I) PK/PD with Hysteresis (`High`) — Biomarker inhibition lags plasma Cmax via dR/dt = kin*(1 - Imax*C/(IC50+C)) - kout*R.
- **Cohort & Sampling Scale**: N = 120 subjects, Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse) (4,660 rows x 47 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
Multi-dose Phase 2b / Oncology Phase 1b-2a exposure-response characterization (E0, Emax, EC50) and response probability.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `e0_baseline`, `emax_true`, `ec50_ng_ml`, `overall_response_rate`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
