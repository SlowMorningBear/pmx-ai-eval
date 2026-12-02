# pmx-ai-eval

**An open benchmark for AI agents that analyze clinical pharmacology and pharmacometrics data.**

Give an agent a synthetic study, its protocol, and an output schema. Then score its analysis against executable references and inspect where it missed an endpoint, mishandled a record, or used an ineligible analysis population.

The **v2.1 benchmark** includes 200 synthetic tasks across eight domains, from noncompartmental PK analysis to crossover exposure comparisons and dose-attainment scenarios. Tier B and C cases include incomplete observations and operational discrepancies. Some anomalous records remain unresolved and must be retained in the primary analysis and assessed through a prespecified sensitivity analysis.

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
pmx-eval grade d1_tierc_019 --workspace ./workspaces/d1_example --execute-script
```

The grader reports a score and diagnostic details. For headless CLI agents, custom SDKs, batch runs, and Docker setup, see the [integration guide](docs/AGENT_INTEGRATION_GUIDE.md). To find other cases, run `pmx-eval list --domain D1,D6 --tier C`.

## What the benchmark tests

| Domain | Analysis |
| --- | --- |
| D1 | Data assembly and noncompartmental exposure |
| D2 | Population PK data review and descriptive exposure screening |
| D3 | Longitudinal PK/PD and exposure–response summaries |
| D4 | Observed exposure in special populations |
| D5 | Paired crossover comparisons for bioequivalence or drug interactions |
| D6 | Biologic exposure and longitudinal immunogenicity review |
| D7 | Held-out structural PK diagnostics |
| D8 | Prespecified exposure-attainment scenarios |

Task inputs include analysis plans, planned and actual dosing, cohort assignments, and sample adjudication records where applicable. The repository includes public gold solutions, and the workspace export excludes them. For an evaluation, limit the agent's access to the exported inputs. Treat `heldout_rolling` as a public split label.

## Versions and reproducibility

- **v2.1** is the benchmark on `main`. The [verification table](docs/calibration/verification.csv) records independent endpoint checks by task. Report the benchmark commit alongside agent results.
- **v2.2.0-rc.1** (package `2.2.0rc1`, upgrading `v2.2-pilot.1`) upgrades the [external PK validation](docs/calibration/external_v22/README.md) decile-tail gate to `N >= 100` (exact multinomial joint probability `0.9529 >= 0.95` for `>= 5` subjects per outer decile) and evaluates 224 comparisons across four pinned public human cohorts (`medicaldata::theoph`, `nlme::Remifentanil`, 60-minute IV `Schnider 1998`, and longitudinal human mAb `nlmixr2data::nimoData`, with 26/26 D6 mAb 7-day retention checks within the `0.5-2.0x` exploratory median band). Because 0/224 external comparisons reach `N >= 100` (max external `N = 28`), the [operational pilot](docs/calibration/operational_pilot.md) expansion gate remains formally **HOLD** at its three baseline source-reconciliation cases. Report pilot scores separately from the v2.1 benchmark.

Run the audit suite with `python -m unittest discover -s tests -v`. To regenerate v2.1 and replay its reference analyses, run `python -m synthetic_factory.build_release --out ./calibrated-release` with a fresh output path.

## Contributing and licenses

See [CONTRIBUTING.md](CONTRIBUTING.md) for task and leaderboard submissions. The code is Apache 2.0 licensed. Synthetic datasets, specifications, review notes, and gold solutions are CC BY 4.0. Public clinical studies inform calibration. The benchmark is for evaluating agents on simulated records.
