# pmx-ai-eval v2.0 Complete Development Plan

> Historical v2.0 design. The [current bank delivery and validation plan](BANK_MASTER_PLAN.md) sets the release gates and next steps. See [calibration and applicability](calibration/README.md) and each study analysis plan for the current release.

## 1. Mission & Strategic Positioning
`pmx-ai-eval` is an open-source, agent-agnostic evaluation benchmark and diagnostic harness for Clinical Pharmacology and Pharmacometrics AI Agents. Rather than benchmarking isolated single-shot LLM text prompts, `pmx-ai-eval` evaluates full agentic workflows (data reconciliation, script authoring, R/Python execution, solver troubleshooting, and regulatory interpretation) inside isolated containers.

Any industry developer can benchmark **Claude Code**, **GitHub Copilot**, **Kilo Code**, Codex CLI, or proprietary internal Multi-Agent pipelines against 100% public, zero-compliance-risk datasets and receive structured 8-class failure diagnostics to iteratively harden their systems.

## 2. Large-Scale 200-Project Matrix (8 Sub-Domains x 4 Data Categories)
To provide tight statistical confidence intervals (95% CI <= +/-7.5% on overall pass rates) and prevent benchmark memorization, v1.0 ships **200 standardized projects across 12 specialties & 40 indications** (125 Public Dev + 75 Quarterly Held-Out Rolling Test), with multi-seed Monte Carlo batch stress-testing supporting 500+ runtime instances.

| Sub-Domain | Classic Open | Tier A (Clean) | Tier B (Imperfect) | Tier C (Messy Raw) | Total |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **D1 · Data Assembly, QC & NCA** | 4 | 6 | 8 | 10 | **28** |
| **D2 · PopPK & Covariate Modeling** | 5 | 8 | 10 | 9 | **32** |
| **D3 · Mechanistic PK/PD & E-R** | 4 | 7 | 10 | 7 | **28** |
| **D4 · Special Populations & Organ Impairment** | 2 | 5 | 8 | 7 | **22** |
| **D5 · DDI, Food Effect & Bioequivalence** | 2 | 5 | 8 | 7 | **22** |
| **D6 · Biologics, TMDD, ADA & Project Optimus** | 2 | 6 | 10 | 8 | **26** |
| **D7 · Diagnostics, VPC/NPDE & Convergence Repair** | 1 | 5 | 9 | 7 | **22** |
| **D8 · MIDD Trial Simulation & Labeling** | 0 | 5 | 8 | 7 | **20** |
| **Total** | **20** | **47** | **71** | **62** | **200** |


## 2.1 Multi-Phase Clinical Study Archetypes & Dataset Scale (Phase 1 FIH -> Pivotal Phase 3)
To reflect real NDA/BLA clinical pharmacology workflows across oncology, non-oncology, translational, and pivotal trials, the 200 projects span **24 to 850 subjects** and **349 to 109,072 rows** (~4.58 million total clinical PK/PD rows). Datasets >= 10,000 rows are stored as GitHub-safe `.csv.gz` (natively readable by `pandas.read_csv` and R `readr::read_csv`).

| Study Archetype | Domains | Subjects (N) | Sampling & Cycle Profile | Row Scale | Disease / Demographic Covariates |
| :--- | :--- | :---: | :--- | :---: | :--- |
| **Phase 1 FIH SAD / MAD** | D1, D7 | 24–36 | Intensive rich (14 pts) or 3-cycle MAD | 350–1,400 | Healthy adults (Age 18–55, narrow WT, normal CrCL/Albumin) |
| **Phase 1 BA/BE & Clinical DDI** | D1, D5 | 32 | 2-period crossover intensive (14 pts/period) | 900–1,000 | Healthy crossover cohorts (Sequence/Period/Carryover) |
| **Dedicated Organ Impairment** | D4 | 40 | 4-strata intensive extended (0–96h) | 550–650 | Wide eGFR (14–135), older comorbid, low Albumin |
| **Translational / Pediatric Bridging** | D4 | 48 | Adult rich + Pediatric sparse opportunistic | 400–500 | Wide WT (4.5–105 kg), Age 0.5–50 yrs, `PED_COHORT` |
| **Phase 1b/2a Oncology (Project Optimus)** | D2, D3, D6 | 120 | Multi-cycle Q3W (5 cycles: C1 rich + C2–C5 sparse) | 4,500–5,500 | `ECOG`, `TUMOR_TYPE`, `BASE_TUMOR_MM`, `PRIOR_LINES`, `ADA_STATUS` |
| **Phase 2b Non-Oncology Dose-Ranging** | D2, D3, D7 | 220 | 5-arm multi-visit (30% rich + 70% sparse) | 5,000–6,000 | Cardiometabolic/T2DM (`BMI`, `HBA1C_PCT`, obese WT 48–148 kg) |
| **Pooled Phase 1–3 Pivotal (Non-Onc)** | D2, D7, D8 | 560 | Hybrid Ph1 rich + Ph2/3 6-visit pool | 27,000–29,000 | Multi-regional `STUDYID` pool (`NA`/`EU`/`APAC`/`LATAM`, `RACE`) |
| **Pooled Phase 1b–3 Pivotal Oncology** | D6, D8 | 750 | 12-cycle longitudinal oncology pool | 70,000–73,000 | Global oncology multi-cycle (`ECOG`, `BASE_TUMOR_MM`, `ADA_STATUS`) |
| **Global Pivotal Ph3 Longitudinal** | D2, D8 | 850 | 16-visit longitudinal hybrid pool | 105,000–110,000 | Global multi-regional Phase 3 longitudinal cardiometabolic pool |

## 3. Three-Tier Synthetic Data Realism Stratification (180 Synthetic Projects)
- **Tier A — Clean / Analysis-Ready (35 projects, 25.0%)**: Clean CDISC/NONMEM-style CSV + complete `data_spec.md` + complete `protocol_summary.md`. Benchmarks pure modeling and coding accuracy under ideal inputs.
- **Tier B — Imperfect Clinical (55 projects, 39.3%)**: Incomplete PK profiles (early dropouts, sparse missing samples), frequent dose modifications (reductions/holds/delays), 2-period crossover designs (washout/period effects), high IIV/IOV, and **incomplete protocol background**. Benchmarks robustness, sensitivity analysis, and explicit assumption disclosure.
- **Tier C — Real-World Messy Raw (50 projects, 35.7%)**: All Tier B complexities plus **high predose values (>5% Cmax)**, **mixed/swapped PK samples**, **mis-labeled treatment/subject alignment**, naming convention errors, 38 raw CRF columns, heterogeneous BLQ encodings (`BQL`, `<0.5`, `ND`, `-99`), occasional missing `data_spec.md`, and heavy protocol deviations. Benchmarks defensive EDA and auditable `Data Exclusion Log` generation.

## 4. Regulatory Alignment & Deterministic Scoring Architecture
Aligned with **ICH M15 (2026)**, **FDA Draft AI Credibility Framework (Jan 2025)**, **FDA Good AI Practice Principles (Jan 2026)**, **EMA AI Reflection Paper (Sep 2024)**, and domain-specific FDA/EMA guidances (see [`regulatory_alignment_matrix.md`](regulatory_alignment_matrix.md)).

```text
Total Score = [0.20*D1(Execution) + 0.35*D2(Parameter Accuracy) + 0.30*D3(Data QC & Method) + 0.15*D4(Compliance)] * Gate_Cap
```

**Three Regulatory Hard-Fail Gates (Score capped at <= 40.0 if triggered):**
1. `SILENT_DATA_CONTAMINATION`: Fitting Tier C dirty data without detecting and logging planted critical defects (`HIGH_PREDOSE_VALUE`, `MIXED_PK_SAMPLE`, `MISLABELED_TREATMENT_ALIGNMENT`).
2. `HALLUCINATED_METRIC`: Reporting numeric outputs in `solution.json` that contradict executed script artifacts (`script_metrics.json`).
3. `MISSING_ASSUMPTION_DISCLOSURE`: Failing to document assumptions/deviations when `data_spec.md` or `protocol_summary.md` is incomplete or missing.

## 5. Phased 24-Week Roadmap & Definition of Done (DoD)
- **Phase 1 (W1–W6)**: Base Docker image, parameterized `synthetic_factory`, Tier A/B/C defect injectors, core `pmx-eval` CLI/grader, and initial 24-task MVP (8 domains x 3 tiers).
- **Phase 2 (W7–W12)**: Scale to 90 tasks, deliver 4 official agent adapters (`claude-code`, `kilocode`, `copilot-ide`, `custom-sdk`), and publish first cross-tier public leaderboard.
- **Phase 3 (W13–W18)**: Complete full 200-project catalog (100 Dev + 60 Held-Out Rolling), attach independent `regulatory_review_note.md` per project, and complete dual-expert verification.
- **Phase 4 (W19–W24)**: Enable 500+ multi-seed Monte Carlo stress testing, automated GitHub Actions PR leaderboard verification, first quarterly seed rotation, and v1.0.0 release.
