# pmx-ai-eval Public Leaderboard

Results are stratified by **Data Realism Tier (Classic / Tier A / Tier B / Tier C)** across all **200 standardized projects** (125 Dev + 75 Held-Out Rolling) with **95% Wilson confidence intervals** on pass rate (`score >= 80.0`).

> **Submission Requirement:** Submit via Pull Request using `.github/PULL_REQUEST_TEMPLATE.md` with reproducible `eval_summary.json`, agent version, underlying model ID, and average cost per task.

## Rubric 3 calibration

Use the same task and scorer fingerprint for every comparison. Report data
quality tier, design difficulty, model and tool configuration, and task
completion alongside scores. See the [calibration notes](docs/calibration/v3_checkpoint.md)
for observed exploratory performance and the fixed task selection.

## Version 2.1

No external agent runs are recorded for this task snapshot. See
[release verification](docs/calibration/README.md) for reference replay and
independent endpoint checks. Include the benchmark commit in each new
submission so that comparisons use the same data and scoring contract.

## Standings (Original v2.0 Artifact Baseline)

These results reproduce the original v2.0 artifact.

| Rank | Agent + Harness | Underlying Model | Overall Score | Pass Rate (95% CI) | Classic (20) | Tier A (47) | Tier B (71) | Tier C (62) | Hard-Cap Rate | Avg Cost / Task | Submission |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| — | **Reference Gold Solutions** | *Standalone Verified Scripts* | **100.0** | **100.0%** (98.1–100.0%) | 100.0 | 100.0 | 100.0 | 100.0 | **0.0%** | — | Built-in CI (`test_10`) |
| — | *Pending First Public Agent Runs* | *Claude Code / Copilot / Kilo Code* | TBD | TBD | TBD | TBD | TBD | TBD | TBD | TBD | Open PR |

## Archived v2.0 scoring formula and gates

```text
Total Score = [0.20*D1(Execution) + 0.35*D2(Parameter Accuracy) + 0.30*D3(Data QC & Method) + 0.15*D4(Compliance)] * Gate_Cap
```

**Regulatory Hard-Fail Gates (Score capped at `<= 40.0` if triggered):**
1. `SILENT_DATA_CONTAMINATION` — Blindly fitting Tier C dirty data without logging planted high-predose (>5% Cmax), mixed-sample, or mis-labeled placebo defects.
2. `HALLUCINATED_METRIC` — Reporting metrics in `solution.json` that contradict `script_metrics.json` by >1%.
3. `MISSING_ASSUMPTION_DISCLOSURE` — Omitting `assumptions_and_deviations` when `data_spec.md` or `protocol_summary.md` is incomplete/missing.
