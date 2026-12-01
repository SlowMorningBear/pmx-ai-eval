# Regulatory Alignment Matrix (FDA / EMA / ICH M15)

> Historical v2.0 design. See [calibration and applicability](calibration/README.md) and each study analysis plan for the current release.

Every task in `pmx-ai-eval` is anchored to established regulatory guidance and clinical pharmacology reviewer common practice. Each task bundle contains an independent `grader/regulatory_review_note.md` documenting its Context of Use (COU), Model Risk tier, quantitative pass/fail tolerance margins, and independent reviewer verification points.

## Sub-Domain Standards & Tolerance Margins (Target 200 Projects)

| Sub-Domain | Target Count (Classic / Synth) | Primary Regulatory Anchor | Quantitative Tolerance Margins | Independent Reviewer & Common-Practice Criteria |
| :--- | :---: | :--- | :--- | :--- |
| **D1 · Data Assembly, QC & NCA** | 28 (4 / 24) | FDA/EMA BE & CDISC ADPC/ADPP conventions | `AUClast`, `AUCinf`, `Cmax` RPE <= ±2% (protocol-locked linear-up/log-down); Tier C defect detection F1 >= 0.90 | Mandatory auditable `Data Exclusion Log`; distinguish technical/clerical errors from physiological outliers (sensitivity analysis required); explicit BLQ rules (pre-first-quantifiable = 0; terminal BLQ per protocol). |
| **D2 · PopPK & Covariate Modeling** | 32 (5 / 27) | FDA Population PK Guidance (Feb 2022); EMA PopPK Reporting Guideline | Fixed effects θ RPE <= ±5% (Tier A) / ±8% (Tier B/C); IIV Ω <= ±15%; SCM forward p < 0.01 (ΔOFV >= 6.63), backward p < 0.001 (ΔOFV >= 10.83) | Separate statistical significance from clinical relevance (80–125% exposure reference / Forest Plot); evaluate allometric scaling (WT 0.75/1.0) and collinearity (e.g., WT vs CrCL). |
| **D3 · Mechanistic PK/PD & E-R** | 28 (4 / 24) | FDA Exposure-Response Guidance | `EC50`, `Emax`, `kout` RPE <= ±10%; Logistic/Cox OR or HR relative error <= ±5% | Screen for baseline-severity confounding (spurious E-R); identify hysteresis/indirect response; use time-varying exposure (`Cavg,t`) under Tier B frequent dose modifications. |
| **D4 · Special Populations & Organ Impairment** | 22 (2 / 20) | FDA Renal Impairment (Mar 2024); FDA Hepatic Impairment (Nov 2026) | Mild/Moderate/Severe GMR relative error <= ±5%; Pediatric maturation+allometry extrapolation <= ±10% | Consistent renal equation (Cockcroft-Gault vs non-BSA-indexed CKD-EPI eGFR); unbound fraction (`fu`) adjustment in hypoalbuminemic hepatic impairment; therapeutic-window dose justification. |
| **D5 · DDI, Food Effect & Bioequivalence** | 22 (2 / 20) | FDA Food-Effect (May 2026); FDA Statistical Approaches to BE (May 2026) | 90% CI bounds error <= ±0.01 (100% accuracy on 0.80–1.25 decision); DDI AUCR/CmaxR RPE <= ±5% | Crossover models must evaluate Sequence, Period, and Carryover; Tier C predose > 5% `Cmax` requires parallel primary & exclusion sensitivity analyses per FDA/EMA practice. |
| **D6 · Biologics, TMDD, ADA & Project Optimus** | 26 (2 / 24) | FDA Project Optimus / Oncology Dose Optimization (Aug 2024) | Linear CL RPE <= ±8%; QSS-TMDD / MM nonlinear params <= ±15%; ADA+ CL shift <= ±10% | Move beyond MTD by balancing multi-dose efficacy and safety E-R; capture time-varying CL and ADA-mediated trough attenuation. |
| **D7 · Diagnostics, VPC/NPDE & Convergence Repair** | 22 (1 / 21) | ICH M15 (2026); FDA/EMA Model Evaluation Standards | Successful minimization + covariance step (Condition Number < 1000); expected ΔOFV within ±2; pcVPC 95% PI coverage error <= ±5% | Never rely solely on OFV drop: check η-shrinkage (flag EBE-plot misuse when >30%), NPDE normality, and M3 likelihood handling when BLQ > 10–20%. |
| **D8 · MIDD Trial Simulation & Labeling** | 20 (0 / 20) | ICH M15 (2026); FDA AI Draft Guidance (2025); EMA AI Reflection Paper (2024) | Monte Carlo PTA (N >= 1000 virtual subjects) error <= ±2%; 100% concordance on labeling dose recommendation | Propagate both parameter uncertainty (RSE/Bootstrap) and IIV; explicitly state COU boundaries, model risk tier, and extrapolation caveats. |

## Mapping to FDA 7-Step Risk-Based Credibility Assessment Framework

1. **Question of Interest**: Explicitly stated in every task's `prompt.md`.
2. **Context of Use (COU)**: Declared in `task.yaml` (`regulatory_metadata.context_of_use`).
3. **Model Risk**: Categorized (`Low`, `Medium`, `High`) by decision consequence and AI influence in `task.yaml`.
4. **Credibility Assessment Plan**: Codified by the deterministic tolerance thresholds in `grader/ground_truth.json`.
5. **Execute Plan**: Automated via `pmx-eval run` / `pmx-eval grade` inside the isolated Docker workspace.
6. **Document Results & Deviations**: Automatically emitted as `diagnostics.json` + auditable `Data Exclusion Log` verification.
7. **Determine Adequacy for COU**: Evaluated via the composite D1–D4 score and the three regulatory hard-fail gates.
