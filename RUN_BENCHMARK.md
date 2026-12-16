# Run the PMx benchmark

This is the single entry point for a coordinating agent. Use the user's existing harness, exact model and requested sample. The examples cover OpenCode with DeepSeek on macOS and Pi with llama.cpp on Windows. Other agents use the same export and grading commands.

## Instructions for the coordinating agent

1. Use an existing checkout if supplied. Otherwise download the public bank once with the commands below. Record the commit. Keep it fixed for the experiment. Never overwrite an existing run.
2. Use an isolated test account or VM. Candidate tools and the grader execute code. Keep unrelated credentials, earlier outputs and references out of candidate sessions. For formal blind evaluation, enforce filesystem and network limits outside the harness. Only use a hosted provider if authorized to send task data and incur charges.
3. Pick one stack below. Identify the installed CLI and actual model first. Use the commands yourself. Do not invent a model ID, change providers or download model weights. If no sample was specified, start with three. Run the requested selection without waiting for per-task approval.
4. Start a fresh candidate session per task. Never solve a candidate's task, edit its submission or retry to improve its score. Preserve failures. If execution or replay is not authorized, stop before that step and report the saved location.
5. Print the absolute output directory at launch and completion. Report the commit, model and CLI versions, sample, task counts, submissions, completed replays and both means. Label partial runs clearly. Keep logs local.

```sh
git clone --depth 1 https://github.com/SlowMorningBear/pmx-ai-eval.git
cd pmx-ai-eval
git rev-parse HEAD
```

| Selection | Pi sample | Export file for any agent |
| --- | --- | --- |
| NCA, DDI and PopPK delivery check | three | docs/calibration/local_pi/three.json |
| Ten development cases per difficulty, all eight domains | balanced30 | docs/calibration/local_pi/balanced30.json |
| Ten random cases | random10 | Generate below with seed 42 |
| 8 foundational, 24 standard, 32 advanced, 16 challenge | stratified80 | Generate below with seed 42 |
| All 200 cases | full | catalog.json |

## macOS with OpenCode and DeepSeek

Use Python 3.10+ and an existing OpenCode installation. If missing, install the tested CLI with `npm install -g opencode-ai@1.19.6` using Node.js 24. Use the user's configured provider. For hosted DeepSeek, use the CLI's existing login or an already configured DEEPSEEK_API_KEY. Run `opencode models` for a local DeepSeek endpoint or `opencode models deepseek` for the official API. Confirm the exact provider/model ID. Never type credentials into the repository or prompt.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
opencode --version
```

## Other headless harnesses

Continue here for OpenCode or use this workflow with any CLI. Replace the example model value with the selected ID. Set PLAN to the file from the table above. For a custom list, supply a rubric 3 selection JSON. The timestamped folder is created by prepare. For random10 or stratified80, run the matching command below before prepare and set PLAN to its output. Reuse the same file across agents.

```bash
python -m harness.selection --random 10 --seed 42 --out selections/random10.json
python -m harness.selection --seed 42 --out selections/stratified80.json \
  --quota design_difficulty=foundational:8 --quota design_difficulty=standard:24 \
  --quota design_difficulty=advanced:32 --quota design_difficulty=challenge:16
```

For example, export the three delivery cases with

```bash
MODEL='deepseek/REPLACE_WITH_EXACT_ID'
PLAN=docs/calibration/local_pi/three.json
OUT="$HOME/pmx-runs/opencode-$(date +%Y%m%d-%H%M%S)"
echo "$OUT"
python -m harness.manual_suite prepare --selection "$PLAN" --out "$OUT" --agent opencode --revision "$MODEL $(opencode --version)"
```

Launch the candidate only inside each exported case. For another CLI, replace the OpenCode command and the agent and revision labels above. Give it this same prompt. Keep the venv active. The example enables unattended tool use. Set the time budget through the coordinating agent.

```bash
PROMPT='Read prompt.md and complete this one benchmark task in your current directory. Use only its public inputs. Generate solution.json and script_metrics.json with an analysis script. Use a workspace-relative execution_metadata.script_path. If the script needs local Python or R helpers, list their workspace-relative paths under execution_metadata.supporting_code.'
for brief in "$OUT"/*/prompt.md; do
  case_dir=$(dirname "$brief")
  [ -f "$case_dir/attempt.log" ] && continue
  echo "$case_dir"
  code=0
  (cd "$case_dir" && opencode run --dir "$case_dir" --pure --auto --format json --model "$MODEL" "$PROMPT") \
    >"$case_dir/attempt.log" 2>&1 || code=$?
  echo "$code" >"$case_dir/exit-code.txt"
  if [ "$code" -ne 0 ]; then echo "Check $case_dir/attempt.log"; break; fi
done
```

If interrupted, first check no candidate is running. Restore OUT, MODEL and the venv and repeat only the loop with PROMPT. An existing log marks an attempt, even if it failed. Inspect startup and provider errors before continuing. After all attempts, replay reviewed code from the repository root.

```bash
python -m harness.manual_suite grade --out "$OUT" --execute-script
```

Read `$OUT/eval_summary.json` and each case's `diagnostics.json`. The manual workflow provides domain, source tier, submission and replay summaries. For difficulty use the reporting_band column in `docs/calibration/bank_inventory.csv` joined by task_id. Source tier and difficulty are different.

## Windows with llama.cpp, Pi and Qwen

Use PowerShell, Git for Windows including Git Bash, Python 3.11 and Node.js 24. Use the existing llama.cpp server if already running. Otherwise launch it in a separate terminal with the user's actual executable and GGUF paths. Keep its DLLs beside the executable. Confirm the model and quantization from the actual files. The alias below is only a local name. Use a context size that fits the machine.

```powershell
& "C:\llama\llama-server.exe" -m "D:\Models\YOUR_MODEL.gguf" --alias pmx-qwen --host 127.0.0.1 --port 8080 --jinja --ctx-size 32768 --parallel 1
```

From the checkout, set up once. Skip the npm install if Pi is already available. No PowerShell policy change or venv activation is needed.

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
npm.cmd install -g --ignore-scripts "@earendil-works/pi-coding-agent@1.8.0"
pi.cmd --version
```

Check the local endpoint and replace the revision with the actual weights, quantization and llama.cpp version. If a server already exists, use its URL and advertised ID. The runner uses private settings per run. It cannot verify a manually supplied weight revision.

```powershell
$env:PYTHONUTF8 = "1"
$Python = ".\.venv\Scripts\python.exe"
$Url = "http://127.0.0.1:8080/v1"
(Invoke-RestMethod "$Url/models").data.id
$Model = "pmx-qwen"
$Revision = "REPLACE_WITH_WEIGHTS_QUANT_AND_SERVER_BUILD"
$Sample = "three"
$Out = Join-Path $HOME ("pmx-runs\pi-" + $Sample + "-" + (Get-Date -Format yyyyMMdd-HHmmss))
Write-Output $Out
& $Python -m harness.local_pi run --base-url $Url --model $Model --revision $Revision --thinking off --sample $Sample --timeout 900 --out "$Out" --execute-script
```

Use `--thinking low` only if supported and requested. Substitute `--selection PATH` for `--sample $Sample` to run an exact ID list. Use a new output directory if changing the model or settings. Keep the local service running for resume. Run status to check progress, and resume only for an interrupted batch.

```powershell
& $Python -m harness.local_pi status --out "$Out"
& $Python -m harness.local_pi resume --out "$Out" --execute-script
```

To find earlier outputs use `Get-ChildItem "$HOME\pmx-runs" -Directory`. Restore Out and Python before resuming. Read `$Out\by_band.json`, `$Out\run\results.csv` and `$Out\run\eval_summary.json`. Missing submissions count in the assigned mean. Inspect high scores with incorrect primary decisions.

For Pi on macOS or Linux, see [local Pi and registered providers](RUN_LOCAL_QWEN.md).
