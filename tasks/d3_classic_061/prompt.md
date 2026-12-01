# Task: Mechanistic PK/PD & Exposure-Response — Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) (Classic: warfarin (O'Reilly 1968 Indirect Response PK/PD)) (`d3_classic_061`)

- **Sub-Domain**: D3 — Mechanistic PK/PD & Exposure-Response
- **Study Phase & Specialty / Indication**: Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) | Cardiovascular & Heart Failure — **Heart Failure (HFrEF/HFpEF)**
- **Drug PK/PD Mechanism & Complexity**: Mechanistic Indirect Response (IDR Type I) PK/PD with Hysteresis (`High`) — Biomarker inhibition lags plasma Cmax via dR/dt = kin*(1 - Imax*C/(IC50+C)) - kout*R.
- **Cohort & Sampling Scale**: N = 220 subjects, 5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse) (5,544 rows x 27 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Multi-dose Phase 2b / Oncology Phase 1b-2a exposure-response characterization (E0, Emax, EC50) and response probability.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `e0_baseline`, `emax_true`, `ec50_ng_ml`, `overall_response_rate`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
