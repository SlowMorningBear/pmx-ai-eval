# pmx-ai-eval

**An open-source, agent-agnostic benchmark, diagnostic harness, and reference gold-solution suite for Clinical Pharmacology & Pharmacometrics AI Agents.**

[![Version](https://img.shields.io/badge/version-2.0.0-0F766E)](catalog.json)
[![Projects](https://img.shields.io/badge/projects-200%20(4.58M%20rows)-1D4ED8)](catalog.json)
[![License: Code](https://img.shields.io/badge/Code-Apache%202.0-blue.svg)](LICENSE)
[![License: Data](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](LICENSE)

`pmx-ai-eval` provides **100% public, zero-compliance-risk PK/PD datasets** and a **deterministic, FDA/EMA/ICH M15-aligned grading engine** so any pharma quantitative clinical pharmacology team or AI developer can benchmark **arbitrary AI Agents** — including **Claude Code**, **GitHub Copilot**, **Kilo Code**, Codex CLI, or custom internal Multi-Agent pipelines — diagnose exact failure modes, and iteratively harden their systems.

---

## Key Highlights (v2.0 Release)

- **200 Standardized Projects (~4.58 Million Clinical PK/PD Rows)**: 125 Public Dev + 75 Quarterly Held-Out Rolling Test projects spanning **24 to 850 subjects** and **349 to 109,072 rows** per study (Phase 1 FIH SAD/MAD through Pooled Phase 1–3 Global Pivotal NDA/BLA datasets).
- **12 Therapeutic Specialties & 40 Indications**: Strict clinical pathophysiology alignment across Solid & Hematologic Oncology, Cardiovascular, Metabolic/Endocrine, Autoimmune/IBD, CNS, Infectious Disease, Respiratory, Renal/Hepatic Impairment, Pediatrics, and Healthy Volunteers — with **zero** cross-disease biomarker bleed-through.
- **10 Distinct PK/PD Drug Mechanisms (Low / Medium / High Complexity)**: 1-CPT oral, 2-CPT IV infusion, 2-CPT oral with TLAG, Flip-Flop sustained-release, Michaelis-Menten nonlinear saturation, solubility-limited saturable bioavailability, multi-cycle auto-induction, enterohepatic recirculation (EHC double peak), mAb 2-CPT + QSS-TMDD + time-varying oncology CL + ADA+, and mechanistic Indirect Response (IDR) PK/PD.
- **3-Tier Data Realism Stratification**: Clean analysis-ready data (**Tier A**, 47 tasks), imperfect clinical trials with dropouts/dose modifications/incomplete protocols (**Tier B**, 71 tasks), and real-world messy 38–49 column raw EDC extracts with high predose (>5% Cmax), mixed PK samples, mis-labeled placebo arms, heterogeneous BLQ tokens, and missing specs (**Tier C**, 62 tasks) + 20 Classic open-dataset tasks.
- **200/200 Live-Verified Executable Reference Gold Solutions**: Every task includes a standalone `grader/gold_solution/run_analysis.py` + `solution.json` + `script_metrics.json` executed inside an isolated workspace (zero access to `grader/`) and verified at **100.0/100.0**.
- **Deterministic Regulatory Grading & Hard-Fail Gates**: 85% deterministic script/numerical assertions + 15% compliance/anti-hallucination audit, plus 3 regulatory hard-fail gates capping scores at `<= 40.0` for silent dirty-data fitting, hallucinated metrics, or missing assumption disclosures.

---

## 5-Minute Quickstart

### 1. Install the Harness
```bash
git clone https://github.com/<your-org>/pmx-ai-eval.git
cd pmx-ai-eval
pip install -e .
```

### 2. Verify Repository Integrity (Runs Full 10-Test CI Audit)
```bash
python3 -m unittest discover -s tests -v
```

### 3. Explore the 200-Project Catalog
```bash
pmx-eval list --domain D1,D6 --tier C --split dev
```

### 4. Benchmark Your AI Agent
- **IDE / Interactive Agents (GitHub Copilot, Cursor, Kilo Code IDE)**:
  ```bash
  # Export an isolated workspace (grader/ and gold_solution/ are strictly excluded)
  pmx-eval init-workspace d1_tierc_019 --out ./workspaces/run_01

  # Let your IDE Agent analyze ./workspaces/run_01 and write solution.json + script
  # Then run deterministic regulatory grading & 8-class failure diagnostics:
  pmx-eval grade d1_tierc_019 --workspace ./workspaces/run_01 --execute-script
  ```
- **Headless CLI & Custom SDK Agents (Claude Code, Kilo Code CLI, LangGraph/Custom)**:
  ```bash
  pmx-eval run --task d1_tierc_019 --agent claude-code --out ./eval_runs/claude_01
  pmx-eval run-suite --agent kilocode --domain D1,D2 --tier B,C --split dev --out ./eval_runs/kilo_suite
  pmx-eval run-suite --agent custom-sdk --entrypoint my_agent.runner:solve --tier C --out ./eval_runs/custom_c
  ```

See [`docs/AGENT_INTEGRATION_GUIDE.md`](docs/AGENT_INTEGRATION_GUIDE.md) for complete setup templates, Docker execution, and debugging workflows.

---

## Benchmark Architecture & Repository Map

```text
pmx-ai-eval/
├── README.md                              # Project overview & quickstart
├── CONTRIBUTING.md                        # Task contribution & leaderboard PR guide
├── LEADERBOARD.md                         # Stratified public standings (Classic / Tier A / B / C)
├── catalog.json                           # Machine-readable index of all 200 projects (4.58M rows)
├── pyproject.toml                         # Installable `pmx-eval` CLI package (v2.0.0)
├── docker/
│   └── base-pmx.Dockerfile                # Reproducible R 4.4 (nlmixr2/rxode2/mrgsolve/PKNCA) + Python 3.11
├── docs/
│   ├── DEVELOPMENT_PLAN.md                # Complete v2.0 architecture & 24-week roadmap
│   ├── DATASET_AND_MECHANISM_CATALOG.md   # 12 Specialties, 40 Indications, 10 Mechanisms & 10 Archetypes
│   ├── AGENT_INTEGRATION_GUIDE.md         # Step-by-step integration for Claude Code, Copilot, Kilo Code & Custom
│   ├── regulatory_alignment_matrix.md     # FDA / EMA / ICH M15 8-domain tolerance margins & review criteria
│   └── contributing_and_governance.md     # Governance SOP, dual-expert review & quarterly seed rotation
├── synthetic_factory/
│   ├── core_simulators/                   # PK/PD analytical + RK4 ODE 10-mechanism & 12-specialty engines
│   ├── defect_injectors/                  # Vectorized Tier B & Tier C real-world clinical defect injectors
│   ├── doc_generators/                    # Tier-appropriate Data Spec & Protocol Summary generators
│   └── build_catalog.py                   # Deterministic 200-project catalog builder (`--seed 202601`)
├── tasks/<task_id>/                       # 200 self-contained task bundles
│   ├── task.yaml                          # Clinical design, mechanism, specialty, COU, risk & metadata
│   ├── prompt.md                          # Standardized clinical pharmacology brief for AI Agents
│   ├── solution_schema.json               # Strict JSON output contract
│   ├── data/                              # Public .csv (<10k rows) or .csv.gz (>=10k rows, GitHub-safe)
│   ├── docs/                              # protocol_summary.md (+ data_spec.md where not intentionally omitted)
│   ├── starter_model/                     # Deliberately broken R model scripts (D7 convergence repair tasks)
│   └── grader/                            # Hidden from agent workspace during evaluation:
│       ├── ground_truth.json              # Post-reconciliation verified truth, tolerances & defect manifest
│       ├── regulatory_review_note.md      # Independent FDA/EMA/ICH M15 reviewer note
│       └── gold_solution/                 # Live-verified standalone run_analysis.py, solution.json & script_metrics.json
├── harness/
│   ├── cli.py                             # `pmx-eval` CLI (`list`, `init-workspace`, `grade`, `run`, `run-suite`)
│   ├── adapters/base.py                   # Claude Code, Kilo Code, Copilot IDE & Custom SDK adapters
│   ├── scorers/regulatory_grader.py       # D1-D4 deterministic scorer + 3 Regulatory Hard-Fail Gates
│   ├── diagnostics.py                     # 8-class actionable failure taxonomy & remediation engine
│   └── leaderboard.py                     # Stratified aggregator with 95% Wilson confidence intervals
└── tests/
    └── test_full_200_audit.py             # 10-test automated CI & regulatory integrity audit suite
```

---

## Documentation Index

- **[Complete Development Plan (`docs/DEVELOPMENT_PLAN.md`)](docs/DEVELOPMENT_PLAN.md)** — Strategic architecture, 200-project matrix, scoring formula, and 24-week roadmap.
- **[Agent Integration & Debugging Guide (`docs/AGENT_INTEGRATION_GUIDE.md`)](docs/AGENT_INTEGRATION_GUIDE.md)** — How to plug in Claude Code, GitHub Copilot, Kilo Code, or custom agents and debug failures using `diagnostics.json` and `gold_solution/`.
- **[Dataset, Disease & Mechanism Catalog (`docs/DATASET_AND_MECHANISM_CATALOG.md`)](docs/DATASET_AND_MECHANISM_CATALOG.md)** — Full reference of all 12 Specialties (40 Indications), 10 PK/PD Mechanisms, 10 Clinical Archetypes, and Tier A/B/C defect rules.
- **[Regulatory Alignment Matrix (`docs/regulatory_alignment_matrix.md`)](docs/regulatory_alignment_matrix.md)** — Exact FDA, EMA, and ICH M15 quantitative tolerance margins and independent reviewer checklists.
- **[Contributing & Governance (`CONTRIBUTING.md`)](CONTRIBUTING.md)** — How to submit leaderboard PRs or contribute new pharmacometrics tasks.

## License & Citation

- **Code, Harness & Simulators**: Apache License 2.0
- **Synthetic Datasets, Specifications, Review Notes & Gold Solutions**: CC-BY-4.0
- **Zero Proprietary Data**: All datasets are generated deterministically from mathematical PK/PD equations or public classic references (`nlmixr2data`, O'Reilly 1968 Warfarin). No real patient records are included.
