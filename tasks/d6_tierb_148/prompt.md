# Task: Biologics, TMDD, ADA & Project Optimus — Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset (Tier B) (`d6_tierb_148`)

- **Sub-Domain**: D6 — Biologics, TMDD, ADA & Project Optimus
- **Study Phase & Specialty / Indication**: Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset | Solid Tumor Oncology (Breast, GU, Gyn & Melanoma) — **Unresectable Cutaneous Melanoma**
- **Drug PK/PD Mechanism & Complexity**: 2-Compartment IV Infusion (Bi-Exponential) (`Medium`) — 1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.
- **Cohort & Sampling Scale**: N = 750 subjects, Longitudinal Multi-Cycle Oncology (12 cycles, >75k-115k rows) (70,491 rows x 27 columns)
- **Data Realism Tier**: B (Spec provided)
- **Input Data**: `data/pkpd_imperfect_clinical.csv.gz`

## Regulatory Context of Use
Oncology mAb linear clearance, ADA+ immunogenicity clearance shift, and multi-dose RP2D optimization across Phase 1b/2a or pivotal Phase 3.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `linear_cl_l_hr`, `ada_cl_increase_ratio`, `recommended_rp2d_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
