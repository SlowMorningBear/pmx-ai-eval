# Agent Integration & Debugging Guide

`pmx-ai-eval` is designed from the ground up to evaluate **any AI Agent** — not just raw LLM APIs — and give developers actionable engineering diagnostics to fix their agents.

## 1. The Workspace Isolation Contract
When you run `pmx-eval init-workspace <task_id> --out <dir>` (or `pmx-eval run`), the harness exports **only** the agent-visible files:
- `prompt.md` — clinical pharmacology brief and objectives
- `data/` — raw `.csv` or `.csv.gz` dataset plus assignment, administration, and adjudicated sample ledgers
- `docs/` — `protocol_summary.md`, `analysis_plan.json`, `analysis_plan.md`, and `data_spec.md` where available
- `solution_schema.json` — required JSON contract for `solution.json`
- `starter_model/` — R starter used as the specified baseline in D7 structural prediction

The workspace export excludes `grader/` and its reference solutions. For a fair
benchmark, run the agent from the isolated workspace and limit its access to
the checkout, internet, and other copies of the public answers.

Use [RUN_BENCHMARK.md](../RUN_BENCHMARK.md) to delegate a full catalog run to a
coordinating agent. It includes examples for OpenCode with DeepSeek on macOS and Pi with llama.cpp on Windows, plus a CLI-independent export and grading workflow.

## 2. Four Supported Integration Modes

### Mode A — Claude Code (Headless CLI)
Ensure `claude` CLI is installed and authenticated, then run:
```bash
# Single task
pmx-eval run --task d1_tierc_019 --agent claude-code --out ./eval_runs/claude_single --rubric 3

# Filtered batch suite (e.g., all Tier C Dev tasks in D1 & D2)
pmx-eval run-suite --agent claude-code --domain D1,D2 --tier C --split dev --out ./eval_runs/claude_c --rubric 3
```

### Mode B — Kilo Code (CLI or VS Code IDE)
- **Headless CLI**:
  ```bash
  pmx-eval run-suite --agent kilocode --tier B,C --split dev --limit 10 --out ./eval_runs/kilo_cli --rubric 3
  ```
- **Interactive VS Code Mode / MCP Debugging**:
  ```bash
  pmx-eval init-workspace d6_tierc_157 --out ./workspaces/kilo_d6
  # Open ./workspaces/kilo_d6 in VS Code, run Kilo Code, then grade:
  pmx-eval grade d6_tierc_157 --workspace ./workspaces/kilo_d6 --execute-script --rubric 3
  ```

### Mode C — GitHub Copilot / Cursor (IDE Workspace Export)
```bash
pmx-eval init-workspace d2_tierc_056 --out ./workspaces/copilot_d2
# Open ./workspaces/copilot_d2 in VS Code with GitHub Copilot Agent Mode.
# Prompt Copilot: "Follow prompt.md and produce run_analysis.py, script_metrics.json, and solution.json matching solution_schema.json."
pmx-eval grade d2_tierc_056 --workspace ./workspaces/copilot_d2 --execute-script --rubric 3
```

### Mode D — Custom Internal Agents (LangGraph, CrewAI, ADK, Python SDK)
Implement a simple Python hook accepting `(workspace_dir: Path, prompt_path: Path)`:
```python
# my_agent/runner.py
from pathlib import Path

def solve(workspace_dir: Path, prompt_path: Path) -> dict:
    prompt = prompt_path.read_text(encoding="utf-8")
    # Invoke your custom agent loop inside workspace_dir to produce:
    # 1. analysis script (e.g. run_analysis.py)
    # 2. script_metrics.json (flat object mirroring all computed metrics)
    # 3. solution.json (conforming to solution_schema.json)
    return {"status": "completed"}
```
Then benchmark it across any slice of the 200-project catalog:
```bash
pmx-eval run-suite --agent custom-sdk --entrypoint my_agent.runner:solve --tier A,B,C --split dev --out ./eval_runs/my_agent --rubric 3
```

## Analysis replay

`grade --execute-script`, `run`, and graded `run-suite` runs replay the
declared `.py` or `.R` entry point using a fresh copy of the exported task
inputs. The script must write a new `solution.json` and a
`script_metrics.json` object next to the task data. Set
`execution_metadata.script_path` in the solution to the workspace-relative
script path, such as `run_analysis.py`. For additional local Python or R
files used by the entry point, set `execution_metadata.supporting_code`
to a list such as `["model_fit.py", "scripts/nca.py"]`. Only the declared
code and exported task inputs are available in the replay. R runs require
`Rscript` and the packages used by the submission. Plain `grade` performs
a static review. A replay directory separates files for reproducibility.
Use OS-level isolation and least-privilege credentials for third-party scripts.

## Compare agent versions

Run both configurations over the same task filters in fresh output directories.
Use `--agent-revision` to label each configuration, including the model, prompt
or workflow revision where available. A completed suite records a fingerprint
of the selected task inputs, expected endpoints, and grader implementation.

```bash
python -m harness.regression \
  --pair ./eval_runs/baseline_01 ./eval_runs/candidate_01 \
  --pair ./eval_runs/baseline_02 ./eval_runs/candidate_02
```

The comparison rejects differing benchmark fingerprints. It reports
task-paired changes for endpoint accuracy, data handling, replay and overall
score, plus hard-gate transitions. Each paired run should use the same
resource limits and fresh, isolated agent workspaces. The result summarizes
the supplied runs. Repeated pairs help expose run-to-run variability.

## 3. Running Inside the Reproducible R + Python Docker Container
```bash
docker build -f docker/base-pmx.Dockerfile -t pmx-ai-eval-sandbox .
docker run --rm -it -v "$(pwd):/repo" -w /repo pmx-ai-eval-sandbox bash
```

## Reading rubric 3 diagnostics

Read the replay status and hard gates first, then the five components. Execution contributes 15 points, data QC 25, analysis population 20, calculation 25 and diagnostics 15. Use the case-specific evidence groups and row-level discrepancies to locate the error. Inspect the evaluator reference after sealing the submission. [Calibration and worked examples](calibration/v3_checkpoint.md)

For baseline submissions, use the same analysis for the delivered and regenerated QC. Rubric 3 scores both against the study. The lower QC score counts once. Either side can trigger the existing contamination gate. A new `SUBMITTED_QC_ERROR` means the delivered QC lost additional credit or triggered a gate absent from the replay. Inspect `details.submitted_qc` for the delivered checks and both point totals when diagnostics differ. The original `operations_review` and `pk_tail_review` diagnostics under `details` still describe the replay. [Control results and limits](coverage/reviews/submitted_qc/README.md)

The full-repository Docker mount above is for the evaluator or maintainers. For a candidate session, expose only the exported case directory.

## Archived four-component diagnostics
Every graded run writes `diagnostics.json` inside the workspace with:
- **Dimension breakdown**: `D1` Execution (20), `D2` Parameter Accuracy (35), `D3` Data QC & Method (30), `D4` Compliance & Anti-Hallucination (15).
- **Hard-fail gates triggered** (caps score at `<= 40.0`):
  - `SILENT_DATA_CONTAMINATION` → Add a mandatory defensive EDA pass before modeling (check predose >5% Cmax, log-linear sample mix-ups, mis-labeled placebo arms, dose modifications, early dropouts).
  - `HALLUCINATED_METRIC` → Force your agent to write `solution.json` directly from its executed script rather than transcribing numbers in prose.
  - `MISSING_ASSUMPTION_DISCLOSURE` → Require explicit entries in `assumptions_and_deviations` whenever `data_spec.md` or `protocol_summary.md` is incomplete.
- **Retained PK discrepancies (Tier B/C)**: Workspaces include `docs/retained_pk_review.md`. Keep unresolved observations in the primary data, localize the review signal in `solution.json`, and report the specified fixed-window tail AUC sensitivity. `details.pk_tail_review` in `diagnostics.json` shows detection and disposition, the sensitivity checks, and whether unresolved subjects were put in the exclusion log. This component earns 12 of the 30 QC points. The other 18 points cover the existing reconciliation checks.
- **Comparing against the Reference Gold Solution**: Inspect `tasks/<task_id>/grader/gold_solution/run_analysis.py` and `solution.json` alongside `grader/regulatory_review_note.md` to see the exact verified data-cleaning and modeling logic.
