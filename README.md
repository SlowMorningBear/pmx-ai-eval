# pmx-ai-eval

**An open benchmark for AI agents that analyze clinical pharmacology and pharmacometrics data.**

Give an agent a synthetic study, its protocol, and an output schema. Then score its analysis against executable references and inspect where it missed an endpoint, mishandled a record, or used an ineligible analysis population.

The benchmark includes 200 synthetic tasks across eight domains, from noncompartmental PK analysis to crossover exposure comparisons and dose-attainment scenarios. Tier B and C cases include incomplete observations and operational discrepancies. Some anomalous records remain unresolved and must be retained in the primary analysis and assessed through a prespecified sensitivity analysis.

[Bank delivery and validation plan](docs/BANK_MASTER_PLAN.md) · [Browse tasks](catalog.json) · [Agent integration](docs/AGENT_INTEGRATION_GUIDE.md) · [Calibration and verification](docs/calibration/README.md) · [Leaderboard](LEADERBOARD.md)

## Give your agent one instruction

> Download https://github.com/SlowMorningBear/pmx-ai-eval if needed. Read RUN_BENCHMARK.md and run the three delivery cases with my configured agent and model in my isolated environment. I authorize local tool use and grading. Keep the original submissions and tell me the output directory, replay counts and scores.

[Open the single-file guide](RUN_BENCHMARK.md) · [Windows with llama.cpp, Pi and Qwen](RUN_BENCHMARK.md#windows-with-llamacpp-pi-and-qwen) · [MacBook with OpenCode and DeepSeek](RUN_BENCHMARK.md#macos-with-opencode-and-deepseek)

Specify the exact model and approved provider. Replace three with balanced30, random10, stratified80 or full. A hosted provider may receive case data and incur charges. The bank also works with other agents through the same public task export and grading commands.

## Status of the task bank

This research preview ships all 200 case bundles, including the inputs, study instructions, evaluator references and scoring contracts. Each task has a published content fingerprint. Run `python -m harness.bank_inventory` from the checkout to verify the files. [Task inventory](docs/calibration/bank_inventory.csv)

The development plan identifies twelve clinical pharmacology and PMx jobs and the evidence needed to claim coverage of each. [Task 006](tasks/d1_tiera_006/prompt.md) now tests seven days of oral dosing alongside the original single-dose analysis. The new cohort asks the agent to keep valid individual intervals while excluding incomplete courses from the paired comparison. Rerun this task before comparing agents across the revision. [Review and recovery log](docs/coverage/PHASE4.md)

[Task 054](tasks/d2_tierc_054/prompt.md) adds a separate repeat-dose oral PopPK study. Reconcile daily administrations, compare three models, then freeze forecasts for 48 new participants. Validation assays are withheld from the agent export. [Scientific checks and plots](docs/coverage/reviews/054/README.md)

[Task 088](tasks/d3_tierc_088/prompt.md) asks the agent to reconstruct daily exposure through day 14, distinguish missing follow-up from an observed negative result, and estimate separate associations with response and incident safety events. [Profile review and independent results](docs/coverage/reviews/088/README.md)

[Tasks 020 and 128](docs/coverage/reviews/source/README.md) test whether an agent can apply a dated specimen decision, keep an unexplained rise and trace the change through an oral NCA or a paired DDI analysis. [Replay a changed source history](docs/calibration/catalog_transfer.md).

[Tasks 082 and 085](docs/coverage/reviews/qsp/README.md) test QSP forecasts under parameter uncertainty. Trace each forecast range to actual fitted parameter sets and decide which estimates remain reportable after [losing calibration samples](docs/calibration/catalog_transfer.md#qsp-conditional-forecasts-in-082-and-085).

[Task 113](docs/coverage/reviews/meal/README.md) separates a drug interaction from a randomized food-effect crossover. [Replay a changed meal time](docs/calibration/catalog_transfer.md#food-effect-study-in-113) to test whether the paired estimates update while observed PK stays intact.

[Tasks 105 and 107](docs/coverage/reviews/pediatric/README.md) test pediatric exposure comparisons. Distinguish missing evidence from a missed comparison criterion, then check which infants are within the supplied IV model domain. [Replay changed sources](docs/calibration/catalog_transfer.md#pediatric-exposure-in-105-and-107).

[Task 151](tasks/d6_tierc_151/prompt.md) adds a randomized IV and SC comparison. Check whether the assays can be compared, retain unexplained late peaks and bound ADA incidence when follow-up is incomplete. [Review and independent results](docs/coverage/reviews/151/README.md) · [Test the same script after the assay evidence changes](docs/calibration/catalog_transfer.md#iv-and-sc-assay-comparison-in-151)

[Decision review in 110 and 200](docs/coverage/reviews/decision_v2/README.md) · Calculate the missingness threshold for a renal comparison or the minimum number of target attainers needed to satisfy a fixed-cohort exposure criterion. Both tasks score the claim ledger and decision scope. The memo receives a separate blinded review. Use a fresh run directory for the revised task fingerprints.

[Task 174](tasks/d7_tierc_174/prompt.md) adds three independent panels to the original held-out PK exercise. Compare two residual models, handle censored assays and check prediction bands without refitting on validation outcomes. Rerun 174 before comparing revisions. Inspect [joint diagnostic qualification](docs/calibration/catalog_transfer.md#individual-pk-diagnostics-in-174) alongside the score. [Plots and independent recalculation](docs/coverage/reviews/174/README.md)

[Tasks 179 and 180](docs/coverage/reviews/pbpk/README.md) test induction and recycling in reduced PBPK models. Balance each reported amount against actual doses and trace event times across [holdout source revisions](docs/calibration/catalog_transfer.md#reduced-pbpk-in-179-and-180).

[Task 199](tasks/d8_tierc_199/prompt.md) and [task 200](tasks/d8_tierc_200/prompt.md) add hypothetical randomized trial simulations to the original observed exposure decisions. Task 200 tests whether an agent can separate an unsupported observed dose from a conditional projection and explain the effect of missing outcomes through numerical evidence. [Validation and controls](docs/coverage/reviews/trials/README.md)

[Paired revisions in 110 and 200](docs/coverage/reviews/decision/README.md) tested the earlier task versions. Under the new contracts both fresh attempts passed the original and revised states. A controlled claim of efficacy still scored 96.47 on 200 despite losing all decision-scope credit. Read the separate review outcome alongside the score. Independent package separation remains unproven.

**Scoring update.** Rubric 3 now checks QC in the delivered solution and in the clean baseline rerun. The lower QC score counts once. See the [200 matched controls](docs/coverage/reviews/submitted_qc/README.md). The shared grader changes the benchmark fingerprint. Start a fresh run for comparisons. Keep earlier scores with their original checkout. Current gaps include more varied repeat-dose designs, additional SC absorption and assay designs, and pediatric bridging. The full 3 by 3 comparison of agent configurations across difficulty bands is pending. [Run and audit the comparison](docs/calibration/phase2/README.md). All 200 shipped references passed clean replay. [What the 200 tasks actually score](docs/coverage/gaps.md) · [Master plan and phase checklist](docs/BANK_MASTER_PLAN.md) · [Case work order for developers and reviewers](docs/BANK_WORK_ORDER.md) · [Per-task reference results](docs/calibration/v3_final_reference_replays.csv) · [Historical design and white paper](docs/history/README.md)

**Check the decision as well as the score.** [A primary signal audit](docs/coverage/reviews/label_audit/README.md) found 61 of 64 deliberately wrong choices still received at least 95 points. For rubric 3 manual and Pi batches, inspect `primary_signals.mismatches_at_least_95` in `eval_summary.json`. Pi also writes `choice_result` to `results.csv`. Only 64 of 200 tasks have multiple choices at this specific primary field. Other analyses remain separately scored.

## Run one task

Requires Python 3.10 or later. Install from the checkout and export the case to a fresh workspace.

```bash
python -m pip install -e .
pmx-eval init-workspace d1_tierc_019 --out ./workspaces/d1_example
```

Give your agent only the exported workspace. Ask it to follow `prompt.md` and produce an analysis script, `script_metrics.json`, and a `solution.json` that matches the supplied schema. Then run:

```bash
pmx-eval grade d1_tierc_019 --workspace ./workspaces/d1_example --execute-script --rubric 3
```

The grader runs the submitted Python or R analysis in a fresh copy of the task inputs and scores the newly written outputs. Declare any local code dependencies in `execution_metadata.supporting_code`. Use a separate runtime with restricted filesystem and network access to evaluate code from an untrusted agent. For headless CLI agents, custom SDKs, batch runs, and Docker setup, see the [integration guide](docs/AGENT_INTEGRATION_GUIDE.md). To find other cases, run `pmx-eval list --domain D1,D6 --tier C --difficulty challenge`.

## Run a batch

**Local Qwen + Pi** · Use [PowerShell on Windows](RUN_BENCHMARK.md#windows-with-llamacpp-pi-and-qwen) or [the macOS and Linux setup](RUN_LOCAL_QWEN.md). After setup, run this from the checkout in an isolated environment where Pi and the grader can execute generated code.

```bash
.venv/bin/python -m harness.local_pi run --sample balanced30 --out "$HOME/pmx-runs/qwen-30" --execute-script
```

Choose `three` for a delivery check or `balanced30` for ten development studies per reporting band across all eight domains. Other options are `random10`, `stratified80` and `full`. The runner saves a separate Pi configuration per run. Review `by_band.json` and `run/results.csv` in the output directory. [The current three-case effort check](docs/calibration/local_pi/README.md) produced nine full scores. Actual local Qwen performance remains unmeasured.

You can try 10 random tasks before committing to a long local run, choose
a fixed distribution of 80 tasks, or run all 200. Give your coordinating
agent [RUN_BENCHMARK.md](RUN_BENCHMARK.md) and tell it which selection to use.
The commands below also run directly from the repository root. For Pi and
a local model, create the Python environment and set your registered
provider, model ID, and revision label.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -e .
export PMX_PI_PROVIDER='pmx-local'
export PMX_PI_MODEL='your-exact-local-model-id'
export PMX_PI_REVISION='model tag, quantization, and backend version'
```

See the [Pi setup](RUN_LOCAL_QWEN.md#pi-setup-on-macos-or-linux) if Pi or
your local model provider still needs configuring.

### 10 random tasks

```bash
.venv/bin/python -m harness.selection --random 10 --seed 42 --out selections/random10.json
.venv/bin/python -m harness.pi_suite run --selection selections/random10.json \
  --thinking low --out "$HOME/pmx-runs/pi-random10" --execute-script
```

The seed reproducibly selects 10 distinct tasks from this catalog. Add
`--where 'tier=C,design_difficulty=challenge'` to draw from a narrower pool.
Use a fresh selection filename when changing the sampling settings.

### 80 tasks with a chosen difficulty distribution

```bash
.venv/bin/python -m harness.selection --seed 42 --out selections/difficulty80.json \
  --quota design_difficulty=foundational:8 --quota design_difficulty=standard:24 \
  --quota design_difficulty=advanced:32 --quota design_difficulty=challenge:16
.venv/bin/python -m harness.pi_suite run --selection selections/difficulty80.json \
  --thinking low --out "$HOME/pmx-runs/pi-difficulty80" --execute-script
```

Quotas can use `domain`, `tier`, `design_difficulty`, `split`, or
`model_family`. Combine fields with commas, such as `--quota 'domain=D5,tier=C:4'`. Choose groups that
share no eligible tasks. Each quota must fit its group. To name the cases
yourself, repeat `--task TASK_ID` when creating the selection.

For a short modeling run, select two cases each from PopPK, PBPK, and QSP.
Use the same `--selection` flag in the Pi launch command with this file.

```bash
.venv/bin/python -m harness.selection --seed 42 --out selections/models6.json \
  --quota model_family=poppk:2 --quota model_family=pbpk:2 --quota model_family=qsp:2
```

### All 200 tasks

```bash
.venv/bin/python -m harness.pi_suite run --thinking low \
  --out "$HOME/pmx-runs/pi-full" --execute-script
```

Each task runs in a fresh Pi session. The output directory holds
`results.csv`, `eval_summary.json`, and `pi_logs/`. Use `status --out PATH`
with `harness.pi_suite` to check progress. To resume, repeat the launch
command with the same model settings, output directory, and selection file.
Add `--max-new-tasks 10` to pause after 10 additional attempts within that
run. The `--execute-script` flag authorizes replay of the generated
analysis scripts. See [replay and isolation](RUN_LOCAL_QWEN.md#smoke-pause-resume-and-grade)
for how to review submissions before running them.

When comparing two agents, reuse the same selection and benchmark commit
with separate output directories. A sample score describes those selected
tasks. Other CLIs can use the same selection through
[the external harness workflow](RUN_BENCHMARK.md#other-headless-harnesses).

For task 054, after normal grading, the evaluator can check the frozen forecasts against held-back assays from the repository root. Supply the submitted solution file and a new report path.

```sh
python -m harness.rp054_validation --solution path/to/solution.json --out validation-054.json
```

Keep the checkout and report outside the agent workspace. The command checks all six repeated-dose tables before joining assays and records the submission hash. Its decision describes prediction on these schedules. It does not change the task score or replace script replay. Select 054 by task ID for this exercise. The original model-family sampler still selects its 18 matched variants.

Reuse a crossover or structural PK submission to check whether its script
recomputes results after changes to sample adjudication, administration,
or validation concentrations. [Run the catalog transfer check](docs/calibration/catalog_transfer.md).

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

- **v3.0.0-rc.1** (package `3.0.0rc1`) couples clean replay with evidence-based grading and scoped model substudies. See the [rubric 3 calibration notes](docs/calibration/v3_checkpoint.md) for the current reference and agent results.
- **v2.1** identifies the synthetic study data. The [verification table](docs/calibration/verification.csv) records independent endpoint checks by task. Report the benchmark commit alongside agent results.
- **v2.2.0-rc.2** (package `2.2.0rc2`) revises the scoring and reference contract over the v2.1 study data. Use the [regression workflow](docs/AGENT_INTEGRATION_GUIDE.md#compare-agent-versions) to compare agents on matching task and grader fingerprints. The [external PK evidence](docs/calibration/external_v22/README.md) records endpoint eligibility and comparison scope. The [operational pilot](docs/calibration/operational_pilot.md) has its own three separately scored cases.

Run the audit suite with `python -m unittest discover -s tests -v`. To regenerate v2.1 and replay its reference analyses, run `python -m synthetic_factory.build_release --out ./calibrated-release` with a fresh output path.

## Evidence and difficulty

Rubric 3 scores all 200 tasks in five components. The design difficulty
distribution is 40 foundational, 64 standard, 72 advanced, and 24 challenge.
Data quality remains a separate attribute. The 19 graded modeling substudies
include 18 matched cases across six PopPK, PBPK and QSP families, with an A,
B and C variant per family. Task 054 adds a repeated oral PopPK design.
Task 174 has a separate model diagnostic exercise.
See the [rubric 3 calibration and release notes](docs/calibration/v3_checkpoint.md)
for the evaluation workflow, reference verification, and current agent results.
The internal trials show an observed score ceiling between the medium and
high configurations.

## Contributing and licenses

See [CONTRIBUTING.md](CONTRIBUTING.md) for task and leaderboard submissions. The code is Apache 2.0 licensed. Synthetic datasets, specifications, review notes, and gold solutions are CC BY 4.0. Public clinical studies inform calibration. The benchmark is for evaluating agents on simulated records.
