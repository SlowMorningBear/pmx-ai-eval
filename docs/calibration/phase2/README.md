# Phase 2 engineering check

The [six-case selection](smoke6.json) fixes two tasks per band at [9fab64b](https://github.com/SlowMorningBear/pmx-ai-eval/tree/9fab64b21574550fef816c627d33f825d780a45e). The harness exported six separate public workspaces. Six fresh Codex native agent sessions with GPT-6.2 Astra at high effort authored the submissions. The agents shared a host and were instructed to use only their assigned workspace. They received eight minutes of guidance with no enforced authoring time or token limit. The selection and native run manifest preceded authoring. The matrix lock was created during authoring as part of the tooling check. Each submitted analysis was graded in a clean workspace with a 120-second replay limit.

| Band | Case and work product | First score | Replay |
| --- | --- | ---: | --- |
| Easy | d1_tiera_007 NCA | 100 | Completed |
| Easy | d4_tiera_091 renal contrast | 100 | Completed |
| Standard | d3_tierb_074 sampled PD change | 100 | Completed |
| Standard | d5_tierb_119 DDI | 100 | Completed |
| Hard | d2_tierc_052 PopPK | 0 | Imported an undeclared helper |
| Hard | d7_tierc_180 PBPK | 100 | Completed |

Five of six analyses replayed. The assigned mean is 83.33 and the completed-replay mean is 100. Pi with the user's exact local quantized Qwen build and Devin with SWE-2 Flash lacked runnable configurations on the evaluation host. Their twelve assignments remain pending. These observations do not establish the scientific ordering of three packages. [Matrix with per-task receipts](smoke_results.json)

The original 052 submission imported `substudy.py` at line 14. The evaluator copied only the declared entry point. Its diagnostic was `ModuleNotFoundError: No module named 'substudy'`. The candidate exports at this snapshot omitted instructions for declaring local modules across all 200 tasks. The repository-level integration guide described the option. In an evaluator-controlled copy, adding only `execution_metadata.supporting_code = ["substudy.py"]` made the same two scripts replay at 100. All seven scoring groups passed. This finding triggered a separate repair to the candidate-facing contract. [Control receipt](control052.json)

## Public replay instructions after the smoke test

All 200 public prompts now describe local Python and R dependencies. Each schema defines the optional list, and a regression test exports every workspace and checks the instructions and schema together. The task fingerprint changes across this revision. Use a new run directory and lock for new comparisons.

The [same-script check](helper_replay.json) runs the six original submissions and the separate metadata control against the revised contract. The original 052 script still lacks its declaration and still fails. The control passes with the declared helper. One fresh GPT-6.2 Astra high session received the revised 052 workspace with the original authoring instruction. It declared its helper and scored 100 on clean replay with all seven groups passing. This single new observation is outside the original smoke run. An estimate of the effect on delivery rates requires a larger matched experiment.

## Operating the comparison

Use a separate root for each of `smoke`, `pilot`, `primary` and `repeat`. Its three subdirectories are `low`, `middle` and `high`. Only a smoke test allows unavailable packages. Prepare each available directory with the same selection using [the manual or Pi runner](../../../RUN_BENCHMARK.md). Give each manual package a distinct agent/revision combination. For example, from the repository root:

```bash
python -m harness.manual_suite prepare --selection docs/calibration/phase2/smoke6.json \
  --out runs/smoke/high --agent YOUR_HARNESS --revision YOUR_MODEL_AND_SETTINGS
python -m harness.score_matrix lock --runs runs/smoke --phase smoke \
  --run-id smoke-001 --lock runs/smoke/lock.json
```

Use a fresh session in each case. Keep the lock, run manifests, grader, attempt logs and receipts outside candidate access. For a manual package the evaluator supplies `attempts.json` alongside its run manifest. The following example records one task with the manifest digest copied from the package entry in the lock. Add one object per attempted task.

```json
{
  "phase": "smoke",
  "run_id": "smoke-001",
  "manifest_sha256": "digest from lock.packages.high.sha256",
  "attempts": [{"task_id": "d1_tiera_007", "status": "finished", "session": "session-001"}]
}
```

Use finished, agent_error or timed_out for a terminal agent attempt. Record an evaluator outage as infrastructure with a reason. Include the original outage as `previous` when recording the single permitted retry. Leave an unattempted task absent. The Pi path reads its own attempt receipts. Provider outages, interruptions, missing grades and unattempted tasks keep the affected mean null. An attempted task with no gradeable submission gets its recorded zero. Preserve original logs, budgets and timestamps separately for scientific sign-off. An evaluator should review the attempted sessions and run the following commands in an isolated grading environment.

```bash
python -m harness.score_matrix grade --runs runs/smoke --lock runs/smoke/lock.json --execute-script
python -m harness.score_matrix report --runs runs/smoke --lock runs/smoke/lock.json --out runs/smoke/report.json
```

The grade command executes candidate code. It writes evaluator receipts for each finished attempt, binding the run identity, manifest, event, script and JSON hashes to the generated diagnostics. Rerunning checks and skips sealed attempts. An existing unsigned diagnostics file alone cannot supply a score. Use a new report filename for updated progress. The report carries the lock, detailed ledger, unrounded-input paired differences, assigned mean and mean among successful replays. The hash checks address accidental drift. The evaluator controls custody and access.

### Locking larger experiments

Use 10 tasks per band and all eight domains for the pilot, all 200 for primary and six per band for repeats. For each non-smoke root add `registration.json` with a `packages` object keyed by low, middle and high. Each package must specify nonempty strings for `agent`, `revision`, `harness_version`, `model`, `backend`, `effort`, `tools`, `budget` and `access`. Match the native agent/revision exactly. Record quantization and hardware in backend. List unavailable vendor limits in budget. Include the prompt revision and permitted capabilities in tools.

For primary and repeat use the same registration with an additional top-level `repeat_task_ids` list of 18 sorted IDs, preselected before primary authoring. Pass `--primary-lock PATH` to all three repeat commands. Repeat uses a fresh ID and a separate run directory. Archive the locks under evaluator control. The code checks the declared roster and package identity. Its headline eligibility flag describes completeness of primary records. Independent review of actual budgets, input isolation, repeatability and the six paired comparisons remains necessary under the [master plan](../../BANK_MASTER_PLAN.md).
