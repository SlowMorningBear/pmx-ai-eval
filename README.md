# pmx-ai-eval

**An open benchmark and diagnostic harness for clinical pharmacology and
pharmacometrics AI agents**, including CLI, IDE and SDK workflows.

Version 2.1 provides 200 synthetic tasks spanning eight evaluation domains.
The public data include typical PK/PD profiles, operational imperfections, and
raw records with unresolved late observations. The task bundles include
prespecified analysis plans, planned versus actual dose events, assignment and
sample-level adjudication records, and executable reference answers. The
scope and limitations of each question are part of its output contract.

- **Public scientific calibration.** The
  [evidence and applicability notes](docs/calibration/README.md) explain broad
  unit and route-specific comparison ranges, primary sources, and structural
  checks. The data do not represent marketed compounds or clinical treatment
  recommendations.
- **Agent-ready task inputs.** Workspace export supplies observable data,
  protocol and cohort assignments, and a precise output schema. Tier B/C tests
  retained raw PK discrepancies, endpoint eligibility, and sensitivity analysis.
- **Verification.** Standalone references run with only exported task inputs.
  Each includes population accounting, sample actions and reproducible
  endpoint results. Independent checks reconstruct observed exposure,
  compare crossover estimates, and verify dose-attainment decisions.
- **Scope.** D2 is descriptive exposure screening, D7 is held-out structural
  diagnostics, and D8 is an exposure-attainment exercise. These scopes
  differ from the original task snapshot. The legacy label
  `heldout_rolling` is a public split identifier in this repository; it is
  not a blind test.

## 5-Minute Quickstart

### 1. Install the Harness
```bash
git clone https://github.com/SlowMorningBear/pmx-ai-eval.git
cd pmx-ai-eval
pip install -e .
```

### 2. Verify Repository Integrity (Runs the test suite)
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

To regenerate the calibrated release and replay all 200 standalone references into a new staging directory, use:

```bash
python -m synthetic_factory.build_release --out ./calibrated-release
```

See [`docs/AGENT_INTEGRATION_GUIDE.md`](docs/AGENT_INTEGRATION_GUIDE.md) for complete setup templates, Docker execution, and debugging workflows.

## v2.2 validation pilot

The [external human PK pilot](docs/calibration/external_v22/README.md) compares
the published v2.1 profiles with two independent observed cohorts. The
[operational pilot](docs/calibration/operational_pilot.md) adds three
separately generated agent tasks with site and assay-batch incidents, dose
record conflicts, and eligible retests. Use the pilot workflow for these
cases and report its scores with the pilot version.


---

## Benchmark Architecture & Repository Map

```text
pmx-ai-eval/
├── README.md                              # Project overview & quickstart
├── CONTRIBUTING.md                        # Task contribution & leaderboard PR guide
├── LEADERBOARD.md                         # Versioned standings and result policy
├── catalog.json                           # Machine-readable index of all 200 projects (see catalog for row counts)
├── pyproject.toml                         # Installable `pmx-eval` CLI package (v2.1.0)
├── docker/
│   └── base-pmx.Dockerfile                # Reproducible R 4.4 (nlmixr2/rxode2/mrgsolve/PKNCA) + Python 3.11
├── docs/
│   ├── DEVELOPMENT_PLAN.md                # Historical v2.0 roadmap
│   ├── DATASET_AND_MECHANISM_CATALOG.md   # Historical v2.0 catalog
│   ├── AGENT_INTEGRATION_GUIDE.md         # Step-by-step integration for Claude Code, Copilot, Kilo Code & Custom
│   ├── calibration/                       # Current evidence, comparisons, and applicability
│   └── contributing_and_governance.md     # Governance SOP, dual-expert review & quarterly seed rotation
├── synthetic_factory/
│   ├── core_simulators/                   # PK/PD analytical + RK4 ODE 10-mechanism & 12-specialty engines
│   ├── defect_injectors/                  # Vectorized Tier B & Tier C real-world clinical defect injectors
│   ├── doc_generators/                    # Tier-appropriate Data Spec & Protocol Summary generators
│   └── build_release.py                   # Reproducible calibrated release and reference replay
├── tasks/<task_id>/                       # 200 self-contained task bundles
│   ├── task.yaml                          # Clinical design, mechanism, specialty, COU, risk & metadata
│   ├── prompt.md                          # Standardized clinical pharmacology brief for AI Agents
│   ├── solution_schema.json               # Strict JSON output contract
│   ├── data/                              # Public .csv (<10k rows) or .csv.gz (>=10k rows, GitHub-safe)
│   ├── docs/                              # Protocol summary and prespecified analysis plan
│   ├── starter_model/                     # Baseline R model used by D7 structural diagnostics
│   └── grader/                            # Hidden from agent workspace during evaluation:
│       ├── ground_truth.json              # Post-reconciliation verified truth, tolerances & defect manifest
│       ├── regulatory_review_note.md      # Benchmark methods and clinical applicability
│       └── gold_solution/                 # Standalone reference, outputs, and per-profile evidence
├── harness/
│   ├── cli.py                             # `pmx-eval` CLI (`list`, `init-workspace`, `grade`, `run`, `run-suite`)
│   ├── adapters/base.py                   # Claude Code, Kilo Code, Copilot IDE & Custom SDK adapters
│   ├── scorers/regulatory_grader.py       # Deterministic benchmark scorer and diagnostics
│   ├── diagnostics.py                     # 8-class actionable failure taxonomy & remediation engine
│   └── leaderboard.py                     # Stratified aggregator with 95% Wilson confidence intervals
└── tests/                                 # Reference, integration, and scientific regression checks
```

---

## Documentation Index

- **[Historical v2.0 Development Plan](docs/DEVELOPMENT_PLAN.md)** — Original project intent and roadmap.
- **[Agent Integration & Debugging Guide (`docs/AGENT_INTEGRATION_GUIDE.md`)](docs/AGENT_INTEGRATION_GUIDE.md)** — How to plug in Claude Code, GitHub Copilot, Kilo Code, or custom agents and debug failures using `diagnostics.json` and `gold_solution/`.
- **[Calibrated data, methods and evidence](docs/calibration/README.md)** — Current public anchors, scientific checks and limits.
- **[Historical v2.0 alignment design](docs/regulatory_alignment_matrix.md)** — Original evaluation goals. Task-specific 2.1 parameters are in each public analysis plan.
- **[Contributing & Governance (`CONTRIBUTING.md`)](CONTRIBUTING.md)** — How to submit leaderboard PRs or contribute new pharmacometrics tasks.

## License & Citation

- **Code, Harness & Simulators**: Apache License 2.0
- **Synthetic Datasets, Specifications, Review Notes & Gold Solutions**: CC-BY-4.0
- **Synthetic study data**: The release contains simulated subject records. The Classic split names refer to inspiration, and public studies and labels inform calibration.
