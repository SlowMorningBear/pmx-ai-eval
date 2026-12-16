# Run PMx tasks with local Qwen and Pi

For native Windows PowerShell, OpenCode or any other harness, start with [RUN_BENCHMARK.md](RUN_BENCHMARK.md). This page covers Pi on macOS and Linux.

Give this file to the coordinating agent. It operates the runner and reports results. Each candidate session receives a fresh directory of public inputs and solves just one task. Never coach candidates, repair their submissions or send them the reference answers.

## Copy this instruction to your coordinator

> Read RUN_LOCAL_QWEN.md and follow it in my isolated test environment. Use my local Qwen model with Pi and request low thinking. Run three for delivery checks, then balanced30 in a new directory. I authorize the local analysis commands and automated replay of generated scripts. Print the absolute output path before and after each run. Keep failed attempts. Report assignments, submissions, completed replays, scores and critical decision errors by difficulty and domain. Use only my local model. Do not upload results.

Replace balanced30 with full for all 200 tasks. If the user specifies just one selection, run only that selection. Omit `--execute-script` without replay authorization and stop after collecting submissions. Report in the user's language.

## 1. Check the environment

Use a disposable test account or VM. Pi automatically runs bash and writes files. Grading executes generated code again. Separate working directories, offline mode and disabled plugins do not isolate the host. Keep private data, credentials and other projects out of the environment. Formal blind runs also need enforced network and filesystem boundaries around other sessions, the evaluator and answers.

Run from the repository root. Use Python 3.10+, Node.js 22.19+ and a local server with tool calling enabled and the intended weights installed. The default is Ollama at `http://127.0.0.1:11434/v1`. Do not download model weights or switch to cloud inference. Report connection failures and the required port. Check the commit and Pi version. Skip installation in an existing working environment. Dependency installation needs internet access.

```bash
git rev-parse HEAD
python3 -m venv .venv
.venv/bin/python -m pip install -e .
if ! command -v pi >/dev/null 2>&1; then
  npm install --prefix "$HOME/.local/pmx-pi" --ignore-scripts @earendil-works/pi-coding-agent@1.8.0
  export PATH="$HOME/.local/pmx-pi/node_modules/.bin:$PATH"
fi
pi --version
```

Check for stale PMX_PI_BASE_URL, PMX_PI_MODEL and PMX_PI_REVISION variables from earlier experiments. Use only values intended for this run. List the server's model IDs with

```bash
curl --noproxy '*' -fsS "${PMX_PI_BASE_URL:-http://127.0.0.1:11434/v1}/models"
```

With a single Qwen ID the runner selects it automatically. If several match, set `export PMX_PI_MODEL='exact-model-id'` using the intended ID. Never guess. Model family, size, 4-bit quantization and reasoning effort are separate attributes. Verify any specific weight or quantization request against the actual deployment. The runner tries to record the Ollama digest, quantization and version. For a service such as LM Studio use `export PMX_PI_BASE_URL=http://127.0.0.1:1234/v1` and set `export PMX_PI_REVISION='actual weights revision, quantization and server version'`. A user-supplied label alone cannot detect a change of weights behind an unchanged ID. The endpoint must accept OpenAI-compatible Chat Completions without real credentials.

## 2. Run the requested sample

Restore the PATH above and any necessary environment variables in a new terminal. Save each new run under a different OUT. Keep the absolute path printed at launch. The delivery check uses

```bash
SAMPLE=three
OUT="$HOME/pmx-runs/qwen-$SAMPLE-$(date +%Y%m%d-%H%M%S)"
echo "$OUT"
.venv/bin/python -m harness.local_pi run --sample "$SAMPLE" --thinking low --timeout 900 --out "$OUT" --execute-script
```

The runner uses one session at a time to limit memory use. This example allows 900 seconds per task. For a delivery check followed by a longer run, inspect model, tool and replay receipts first. Stop and report infrastructure problems or zero completed replays before a long run. Preserve ordinary mistakes and low scores without retries. Once delivery works, repeat the entire block with the requested SAMPLE, for example `SAMPLE=balanced30`. Continue automatically without per-task confirmation.

| SAMPLE | Tasks | Intended use |
| --- | ---: | --- |
| three | 3 | NCA 007, DDI 119 and PopPK 052, one per band |
| balanced30 | 30 | Ten development tasks per band, all eight domains in each band and hard PopPK, PBPK and QSP. Disjoint from three. |
| random10 | 10 | Draw from the catalog with seed 42 by default. Use e.g. `--seed 2027` for another draw. |
| stratified80 | 80 | 8 foundational, 24 standard, 32 advanced and 16 challenge. The last two form the hard band. |
| full | 200 | 40 easy, 64 standard and 96 hard |

Replace `--sample "$SAMPLE"` with `--selection /absolute/path/selection.json` for a custom rubric 3 selection. Random, 80-task and full selections can include held-out cases. Keep tuning runs separate from confirmation. For matched comparisons lock all configurations and the same roster before authoring. Use `--prepare-only` in place of `--execute-script` to export manifests under OUT/run without launching candidate sessions. The exploratory balanced30 selection has no registered three-package result.

## 3. Check progress and resume

Use `--max-new-tasks 5` to pause after five new attempts. Keep OUT and the original settings. To find a saved run in a fresh terminal use `ls -dt "$HOME"/pmx-runs/*`, then restore OUT to the correct path.

```bash
.venv/bin/python -m harness.local_pi status --out "$OUT"
.venv/bin/python -m harness.local_pi resume --out "$OUT" --execute-script
```

Status works offline. Resume starts only unattempted tasks. After a disconnect restore the original model first. Recorded interruptions, timeouts, errors and missing submissions stay in the denominator. Use a new run for changed settings, model or benchmark. For preflight errors inspect `run/pi_logs/preflight-*/logs/`. If the server cannot support reasoning settings, start a separate run with `--thinking off`. Distinguish the requested level from what the backend reports. A blank field means unknown.

If grading was skipped, inspect the scripts and obtain execution authorization. After all tasks have been attempted, grade offline with

```bash
.venv/bin/python -m harness.local_pi grade --out "$OUT" --execute-script
```

## 4. Report and preserve evidence

- State the absolute OUT path, selection, model, source of quantization information, Pi version, requested thinking, time budget and completion status. Report progress only for partial runs.
- Use `$OUT/by_band.json` for overall, band, domain and band-by-domain summaries. Give both mean_all including missing submissions and mean_completed over completed replays. Source tier A/B/C and task difficulty are distinct.
- Inspect `$OUT/run/results.csv` for individual scores, attempts, gates, replay status, thinking and usage. See [domain names](README.md#what-the-benchmark-tests). Check primary_signals.mismatches_at_least_95 in `$OUT/run/eval_summary.json` for serious decisions masked by high totals.
- Scripts, solution.json, script_metrics.json and diagnostics remain in `$OUT/run/TASK_ID/`. The corresponding logs and attempt.json are in `$OUT/run/pi_logs/TASK_ID/`. Do not upload logs or settings.
- Preserve `selection.json` and `run/run_manifest.json` for comparisons. Remove private paths from any shared copies. Do not extrapolate a 30-task average to the entire bank or assign one package to several capability levels.

---

The following alternative uses the lower-level Pi runner with a registered provider. Use one workflow per run.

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
  @RUN_LOCAL_QWEN.md 'Use the registered provider section and PMX_RUN to run the full bank.'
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
