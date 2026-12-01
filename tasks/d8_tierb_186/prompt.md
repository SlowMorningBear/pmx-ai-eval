# Task: MIDD Virtual Trial Simulation & Labeling — Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) (Tier B) (`d8_tierb_186`)

- **Sub-Domain**: D8 — MIDD Virtual Trial Simulation & Labeling
- **Study Phase & Specialty / Indication**: Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology) | Infectious Diseases & Antimicrobials — **Hospital-Acquired Pneumonia (HABP/VABP)**
- **Drug PK/PD Mechanism & Complexity**: Time-Dependent Auto-Induction (Multi-Cycle CL Escalation) (`High`) — Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.
- **Cohort & Sampling Scale**: N = 560 subjects, Hybrid Pool: Ph1 Rich + Ph2 Semi-Rich + Ph3 Longitudinal (6 visits) (26,547 rows x 25 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv.gz`

## Regulatory Context of Use
Pivotal Phase 1-3 PopPK-driven Monte Carlo virtual trial simulation (N=2000) to compute PTA and support regulatory labeling dosage.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `pta_base_dose_pct`, `pta_high_dose_pct`, `recommended_label_dose_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
