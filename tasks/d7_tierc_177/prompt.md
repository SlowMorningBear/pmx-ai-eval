# Task: Diagnostics, VPC/NPDE & Convergence Repair — Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) (Tier C) (`d7_tierc_177`)

- **Sub-Domain**: D7 — Diagnostics, VPC/NPDE & Convergence Repair
- **Study Phase & Specialty / Indication**: Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology) | Metabolic & Endocrine Disorders — **Obesity (Incretin GLP-1/GIP)**
- **Drug PK/PD Mechanism & Complexity**: Flip-Flop Kinetics (Sustained-Release / Depot, ka < ke) (`Medium`) — Slow absorption rate (ka ~0.045/h) < elimination rate (ke ~0.24/h); terminal slope reflects ka.
- **Cohort & Sampling Scale**: N = 220 subjects, 5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse) (5,314 rows x 44 columns)
- **Data Realism Tier**: C (Missing data_spec.md)
- **Input Data**: `data/raw_edc_extract.csv`

## Regulatory Context of Use
Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.

## Objectives
1. Inspect the dataset and available documentation (`docs/`). Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.
2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: `tv_cl_repaired_l_hr`, `tv_v_repaired_l`, `bloq_percentage`, `requires_m3_method`.
3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.
