# pmx-ai-eval agent results

The planned headline table gives one mean score for each combination of agent package and task difficulty band. Each primary run assigns every case to each package. The full three-package comparison is pending. Source-quality tiers and clinical work products provide additional breakdowns. [Evaluation protocol and release criteria](docs/BANK_MASTER_PLAN.md#7-the-3-by-3-experiment-and-how-to-read-it)

| Harness and model | Easy (40) | Standard (64) | Hard (96) |
| --- | ---: | ---: | ---: |
| Lower configuration | Pending | Pending | Pending |
| Middle configuration | Pending | Pending | Pending |
| Higher configuration | Pending | Pending | Pending |

Pilot evidence includes historical comparisons on 24 cases and matched runs on three hard modeled cases. Regraded unchanged submissions, evaluator-adjusted controls and reference replays have separate receipts. To submit a result, record the selection, benchmark and scorer fingerprints, exact harness/model identity, budgets, assigned tasks and failures. [Calibration checkpoint](docs/calibration/v3_checkpoint.md) · [Matched model study](docs/calibration/modeled_validation.md) · [Contributor guide](CONTRIBUTING.md)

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
