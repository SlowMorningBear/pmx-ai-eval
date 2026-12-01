# Task: Biologics, TMDD, ADA & Project Optimus — Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) (Classic: wbcSim (Friberg Oncology Myelosuppression Reference)) (`d6_classic_133`)

- **Sub-Domain**: D6 — Biologics, TMDD, ADA & Project Optimus
- **Study Phase & Specialty / Indication**: Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus) | Solid Tumor Oncology (Thoracic & GI) — **NSCLC (EGFR/KRAS-mutant)**
- **Drug PK/PD Mechanism & Complexity**: Monoclonal Antibody 2-CPT + QSS-TMDD + Time-Varying CL + ADA (`High`) — Nonlinear target-mediated clearance at low conc + long linear half-life + cycle CL reduction + ADA+ CL surge.
- **Cohort & Sampling Scale**: N = 120 subjects, Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse) (4,908 rows x 27 columns)
- **Data Realism Tier**: Classic (Spec provided)
- **Input Data**: `data/pkpd_clean.csv`

## Regulatory Context of Use
Oncology mAb linear clearance, ADA+ immunogenicity clearance shift, and multi-dose RP2D optimization across Phase 1b/2a or pivotal Phase 3.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Verify clean dataset integrity and execute analysis per protocol.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `linear_cl_l_hr`, `ada_cl_increase_ratio`, `recommended_rp2d_mg`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
