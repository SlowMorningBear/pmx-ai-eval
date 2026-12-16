# Contributing to pmx-ai-eval

The bank master plan describes the task families, intended uses and development priorities. [Bank master plan](docs/BANK_MASTER_PLAN.md)

## Repository policies

- Write current benchmark assets, code, comments, issues and pull requests in English. The v2.0 white paper is archived in English. Run `python -m harness.english_audit` to screen tracked files. [Design archive](docs/history/README.md)
- Use deterministic synthetic study data. Cite the source and license for any public reference material. Exclude patient records and confidential sponsor files.
- Gzip CSV datasets with 10,000 or more rows and keep individual files below 50 MB.

## Submitting an agent result

1. Select the tasks and record the benchmark commit, rubric, agent revision, underlying model and tool configuration. The public catalog contains 125 `dev` tasks and 75 `heldout_rolling` tasks.
2. Select rubric 3 explicitly for the current bank evidence contract. For example, run `pmx-eval run-suite --agent claude-code --split dev --rubric 3 --out ./eval_runs/claude-dev`. See the [run guide](RUN_BENCHMARK.md) for other selections.
3. Use the pull request template to submit the execution summary, per-task diagnostics and selection with the result. Include assigned and completed counts, runtime and estimated cost per task. Identify missing measurements. [Leaderboard](LEADERBOARD.md)

## Contributing a task

1. Add the generator or task definition under `synthetic_factory/`. Follow the study contract and bundle conventions in the governance guide. [Contributor governance](docs/contributing_and_governance.md)
2. Replay the reference solution under rubric 3 and check an incorrect submission against the intended scoring rule.
3. Run the full audit suite before opening a pull request.

```bash
python3 -m unittest discover -s tests -v
```
