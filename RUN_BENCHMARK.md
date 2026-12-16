# Run the PMx benchmark

For local Qwen with Pi, follow [RUN_LOCAL_QWEN.md](RUN_LOCAL_QWEN.md) for isolated provider setup, fixed selections and automatic scoring. The general instructions below cover other integrations.

Use this file as the starting instruction for the coordinating agent. The
user can choose a sample or all 200 catalog tasks under rubric 3. Each task gets a fresh
session with its own public files. The coordinator launches sessions and
reports progress. The individual sessions do the scientific work.

## Instructions for the coordinating agent

1. Work from the repository root. Use the user's selected harness and exact
   model identity. For Pi, read `PMX_PI_PROVIDER`, `PMX_PI_MODEL` and
   `PMX_PI_REVISION` from the environment or use the values the user supplied.
   If the exact local model is unclear, resolve it with the user. Do not
   substitute a different model or provider. Use the selection the user
   requested. If the user gave no selection, use the full catalog.
2. Follow the Pi commands below for Pi. Start the selected run once and use its
   absolute output path in every status and resume command. The runner launches
   the child sessions. Keep benchmark references and earlier scores out of the
   child sessions. For a different CLI, follow the external harness procedure
   at the end of this file.
3. Keep the process running through all cases. A long-running shell tool can
   start the background command below. Check `status` or the log to confirm
   that it started. If the provider or startup fails, inspect the evaluator
   log for that failure before resuming. Keep the original model, quantization,
   thinking setting and time limit for the run.
4. When complete, report the exact configuration, benchmark commit, task count,
   attempted and submitted counts, successful replays, mean score on all
   assigned tasks, and mean score on completed replays. Give the paths to the
   result files and any concrete blocker. A partial run is still partial.

## Pi setup on macOS or Linux

Use Python 3.10+ and install the repository package in a virtual environment.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -e .
```

For Pi, the tested CLI release is 1.8.0. An npm installation requires
Node.js 22.19 or later. Check an existing installation with `pi --version`,
or install the tested release if Pi is absent.

```bash
npm install -g --ignore-scripts @earendil-works/pi-coding-agent@1.8.0
pi --version
```

Start your chosen local inference server and connect Pi to it. Use the actual
model ID registered in Pi. A description such as “Qwen 4-bit” is useful for
the run label and may differ from the server's ID. For an OpenAI-compatible
local server, Pi accepts a provider entry in `~/.pi/agent/models.json` such
as the example below. Merge the provider entry into an existing config.
Replace the endpoint and model ID with the values from your server. The
dummy key is suitable for a local endpoint that accepts unauthenticated
requests.

```json
{
  "providers": {
    "pmx-local": {
      "baseUrl": "http://127.0.0.1:11434/v1",
      "api": "openai-completions",
      "apiKey": "local",
      "models": [{"id": "your-exact-local-model-id"}]
    }
  }
}
```

For a dedicated Pi config folder, pass `--agent-dir /absolute/config/path`;
its `models.json` holds the same provider configuration. Record the weights
or artifact tag, quantization, and backend version in the revision label.
Pi requests `low` by default. Pi and the backend decide if the selected model
can use that setting. For a custom model whose endpoint supports reasoning,
set `"reasoning": true` on its model entry and configure any backend-specific
effort mapping there. Some backends expose only an on/off setting. Use both
the reported thinking level and your backend configuration to document the
effective setup. See
[Pi's local-model configuration](https://github.com/earendil-works/pi/blob/main/packages/coding-agent/docs/models.md#connect-local-models).

## Start the Pi run

Set the three values before giving this file to your coordinating agent.

```bash
export PMX_PI_PROVIDER='pmx-local'
export PMX_PI_MODEL='your-exact-local-model-id'
export PMX_PI_REVISION='your model tag, 4-bit format, and backend version'
export PMX_RUN="$HOME/pmx-runs/pi-qwen4-q4-full"
```

Use `pi --offline --list-models "$PMX_PI_MODEL"` to look up the registered
provider and model. Add the same `--agent-dir` to your Pi commands when
using a dedicated configuration folder.

Run from the repository root. Use `--execute-script` when you trust the
local agent's generated analysis scripts and authorize their replay. You may
omit that flag to collect all submissions first, then review and grade them.

```bash
.venv/bin/python -m harness.pi_suite run --out "$PMX_RUN" --execute-script
```

For a sample, create the requested list with the
[README batch examples](README.md#run-a-batch) or reuse the user's selection
JSON. Use a run directory for that sample. Add `--selection /absolute/path/to/selection.json`
to the launch, background launch, and resume commands. If you ask a
coordinating agent to launch it, pass the same path with your instructions.

If your coordinating agent's shell has a short tool timeout, start one
background process. Its log path is adjacent to the run directory.

```bash
mkdir -p "$(dirname "$PMX_RUN")"
nohup .venv/bin/python -m harness.pi_suite run --out "$PMX_RUN" --execute-script \
  >> "$PMX_RUN.runner.log" 2>&1 < /dev/null &
```

To have Pi read this file and coordinate the same run, use this command in
place of the direct launch.

```bash
pi --provider "$PMX_PI_PROVIDER" --model "$PMX_PI_MODEL" --thinking low \
  @RUN_BENCHMARK.md 'Start the full benchmark using PMX_RUN. Follow the coordinator instructions.'
```

The runner exports the case files, preflights the selected model, and runs
one Pi process at a time. Each process receives the same short task
instruction and the four stock tools `read,bash,edit,write`. The runner
disables session persistence, discovered context files, skills, extensions
and MCP. Separate working directories and file export keep reference files
out of the case. These measures are process conventions. Use OS isolation
and restricted filesystem access for a blind evaluation of an untrusted
agent. The scorer can replay Python or R. If a submitted script requires R
and extra packages, install them in the evaluation runtime.

### Smoke, pause, resume and grade

Use a fresh output directory for the three-case smoke test. The smoke and
full runs have separate task lists and scores.

```bash
.venv/bin/python -m harness.pi_suite run --out "${PMX_RUN}-smoke" --smoke --execute-script
```

Inspect a long run and continue it by using the same run directory and
settings. `--max-new-tasks 10` can limit a single invocation to ten additional
tasks. The default authoring cap is 300 seconds per case. Set a different
`--timeout` before starting a new run if your local runtime needs it.
The native grader has its own 120-second script replay limit.

```bash
.venv/bin/python -m harness.pi_suite status --out "$PMX_RUN"
.venv/bin/python -m harness.pi_suite run --out "$PMX_RUN" --execute-script
.venv/bin/python -m harness.pi_suite grade --out "$PMX_RUN" --execute-script
```

The runner saves each attempt immediately. It preserves interrupted and
timed-out attempts and resumes with pending tasks. Attempts with a startup
or provider failure have their own logged status. A per-task model error,
such as reaching its context limit, is recorded and the next case can run.
If a connection failure pauses the batch, restore the provider before
resuming and report the affected attempts. Use a new output directory for
a fresh comparison or for retries under a changed configuration. Grading
starts when all assigned attempts have been recorded.

## Read and share the results

| File under `$PMX_RUN` | Contains |
| --- | --- |
| `run_manifest.json` | Task list, benchmark fingerprint, commit when available, rubric and Pi configuration |
| `selection.json` | Pinned sampling instructions and selected tasks when using `--selection` |
| `eval_summary.json` | Aggregate scores by domain, tier and design difficulty, plus submission, replay and reported token counts |
| `results.csv` | One row per task with tier, difficulty, runtime, reported token use, replay, score and hard gates |
| `pi_logs/<task_id>/` | Attempt status, native Pi JSON events and stderr |
| `<task_id>/` | Public inputs, candidate artifacts and per-task grading diagnostics |

Check `primary_signals` in `eval_summary.json` for the number of assigned categorical choices, the fraction correct over all assigned choices, and the fraction correct among completed ungated replays. Inspect `mismatches_at_least_95` for high scores paired with a wrong decision. In `results.csv`, filter `choice_result` to MISMATCH. Check NO_REPLAY and GATED separately. A fixed declaration or numerical count is NOT_APPLICABLE to this particular check. An empty denominator produces null. Also inspect `decision_claims` and `decision_scope` for 110 and 200. [Definitions and limits](docs/coverage/reviews/label_audit/README.md)

For baseline QC, submit the same counts, sample dispositions and tail review that the executable generates. The lower QC score across the two artifacts counts once. When a delivered error costs additional credit, inspect `SUBMITTED_QC_ERROR` and `details.submitted_qc` in the task diagnostics. Use a new run directory after any scorer change.

The overall mean uses all assigned tasks, including zero scores for missing
or unscorable results. The completed-replay mean uses only the cases that
replayed. Inspect both alongside counts. Pi token usage comes from final
assistant messages. A blank value means no usable counter was reported.
The totals exclude the coordinator and the separate preflight call.
The public catalog has 200 cases, including its graded modeling substudies.
Separate research pilots and transfer experiments have their own commands. The [bank master plan](docs/BANK_MASTER_PLAN.md#7-the-3-by-3-experiment-and-how-to-read-it) defines the full three-package experiment, denominators and evidence required for a bank-wide claim.

## Other headless harnesses

Use the same rubric and give the target agent only one exported task
directory at a time. Launch a fresh session per task with the configured CLI
and task prompt. Keep a record of attempts, limits and exact backend
configuration. The exported case directories are the output locations.

```bash
.venv/bin/python -m harness.manual_suite prepare --selection catalog.json \
  --out "$PMX_RUN" --agent YOUR_HARNESS --revision YOUR_MODEL_AND_SETTINGS
# Run the target CLI on the prompt.md in each exported case.
.venv/bin/python -m harness.manual_suite grade --out "$PMX_RUN" --execute-script
```

For a sample, replace `catalog.json` with the selection JSON from the README.
