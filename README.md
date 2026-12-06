# pmx-ai-eval

**An open benchmark for AI agents that analyze clinical pharmacology and pharmacometrics data.**

Give an agent a synthetic study, its protocol, and an output schema. Then score its analysis against executable references and inspect where it missed an endpoint, mishandled a record, or used an ineligible analysis population.

The benchmark includes 200 synthetic tasks across eight domains, from noncompartmental PK analysis to crossover exposure comparisons and dose-attainment scenarios. Tier B and C cases include incomplete observations and operational discrepancies. Some anomalous records remain unresolved and must be retained in the primary analysis and assessed through a prespecified sensitivity analysis.

[Browse tasks](catalog.json) · [Agent integration](docs/AGENT_INTEGRATION_GUIDE.md) · [Calibration and verification](docs/calibration/README.md) · [Leaderboard](LEADERBOARD.md)

## Run one task

Requires Python 3.10 or later. Install from the checkout and export the case to a fresh workspace.

```bash
git clone https://github.com/SlowMorningBear/pmx-ai-eval.git
cd pmx-ai-eval
python -m pip install -e .
pmx-eval init-workspace d1_tierc_019 --out ./workspaces/d1_example
```

Give your agent only the exported workspace. Ask it to follow `prompt.md` and produce an analysis script, `script_metrics.json`, and a `solution.json` that matches the supplied schema. Then run:

```bash
pmx-eval grade d1_tierc_019 --workspace ./workspaces/d1_example --execute-script --rubric 3
```

The grader runs the submitted analysis in a fresh copy of the task inputs and scores the newly written outputs. It supports a self-contained Python or R script. Use a separate runtime with restricted filesystem and network access to evaluate code from an untrusted agent. For headless CLI agents, custom SDKs, batch runs, and Docker setup, see the [integration guide](docs/AGENT_INTEGRATION_GUIDE.md). To find other cases, run `pmx-eval list --domain D1,D6 --tier C --difficulty challenge`.

## Run all 200 tasks

Point your coordinating agent to [RUN_BENCHMARK.md](RUN_BENCHMARK.md).
The guide starts a complete rubric 3 evaluation with Pi and a configured
local model, or exports the same tasks for another CLI. The Pi runner uses
one fresh session per task and saves progress, results and per-task logs
in the directory you choose.

## What the benchmark tests

| Domain | Analysis |
| --- | --- |
| D1 | Data assembly and noncompartmental exposure |
| D2 | Descriptive exposure screening and population PK substudies |
| D3 | Longitudinal PK/PD, exposure–response, and QSP substudies |
| D4 | Observed exposure in special populations |
| D5 | Paired crossover comparisons for bioequivalence or drug interactions |
| D6 | Biologic exposure and longitudinal immunogenicity review |
| D7 | Held-out structural PK diagnostics and PBPK substudies |
| D8 | Prespecified exposure-attainment scenarios |

Task inputs include analysis plans, planned and actual dosing, cohort assignments, and sample adjudication records where applicable. The repository includes public gold solutions, and the workspace export excludes them. For an evaluation, limit the agent's access to the exported inputs. Treat `heldout_rolling` as a public split label.

## Versions and reproducibility

- **v2.1** identifies the synthetic study data. The [verification table](docs/calibration/verification.csv) records independent endpoint checks by task. Report the benchmark commit alongside agent results.
- **v2.2.0-rc.2** (package `2.2.0rc2`) revises the scoring and reference contract over the v2.1 study data. Use the [regression workflow](docs/AGENT_INTEGRATION_GUIDE.md#compare-agent-versions) to compare agents on matching task and grader fingerprints. The [external PK evidence](docs/calibration/external_v22/README.md) records endpoint eligibility and comparison scope. The [operational pilot](docs/calibration/operational_pilot.md) has its own three separately scored cases.

Run the audit suite with `python -m unittest discover -s tests -v`. To regenerate v2.1 and replay its reference analyses, run `python -m synthetic_factory.build_release --out ./calibrated-release` with a fresh output path.

## Evidence and difficulty

Rubric 3 scores all 200 tasks in five components. The design difficulty
distribution is 40 foundational, 64 standard, 72 advanced, and 24 challenge.
Data quality remains a separate attribute. Eighteen tasks also include a
separately scoped, graded model substudy. The model substudies cover six
families across PopPK, PBPK, and QSP, with an A, B, and C variant per family.
See the [rubric 3 calibration and release notes](docs/calibration/v3_checkpoint.md)
for the evaluation workflow, reference verification, and current agent results.
The internal trials show an observed score ceiling between the medium and
high configurations.

## Contributing and licenses

See [CONTRIBUTING.md](CONTRIBUTING.md) for task and leaderboard submissions. The code is Apache 2.0 licensed. Synthetic datasets, specifications, review notes, and gold solutions are CC BY 4.0. Public clinical studies inform calibration. The benchmark is for evaluating agents on simulated records.
