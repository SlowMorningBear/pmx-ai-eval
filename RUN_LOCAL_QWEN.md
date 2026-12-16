# Run PMx tasks with local Qwen and Pi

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
