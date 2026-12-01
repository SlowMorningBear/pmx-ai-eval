# Contributing to pmx-ai-eval

Thank you for helping build an open, regulator-grade evaluation standard for Clinical Pharmacology AI Agents.

## Core Repository Policies
1. **English-Only Policy**: All code, comments, datasets, specifications, prompts, review notes, issues, and PRs must be strictly in English (enforced automatically by `test_01_english_only_repo_policy`).
2. **Zero Proprietary / Patient Data**: Never commit real clinical trial data or confidential sponsor files. Use only public open-source references or deterministic generators in `synthetic_factory/`.
3. **GitHub File-Size Hygiene**: Datasets with `>= 10,000` rows must be gzip-compressed (`.csv.gz`) so every individual file stays strictly below 50 MB (enforced by `test_08`).

## Submitting an Agent Result to `LEADERBOARD.md`
1. Run `pmx-eval run-suite --agent <adapter> --split dev --out ./eval_runs/<your_agent>` (or held-out evaluation if submitting for official quarterly ranking).
2. Open a Pull Request using `.github/PULL_REQUEST_TEMPLATE.md` including:
   - Agent name, version/commit hash, adapter mode, and underlying LLM ID(s).
   - Attached `eval_summary.json` (with 95% Wilson CIs and hard-cap trigger rate).
   - Average wall-clock runtime and estimated API cost per task.

## Contributing a New Pharmacometrics Task
1. Add your generator or task definition under `synthetic_factory/`.
2. Ensure the task bundle includes `task.yaml`, `prompt.md`, `solution_schema.json`, `data/`, `docs/`, `grader/ground_truth.json`, `grader/regulatory_review_note.md`, and a live-verified `grader/gold_solution/run_analysis.py` scoring **100.0/100.0**.
3. Run the full 10-test audit suite before opening your PR:
   ```bash
   python3 -m unittest discover -s tests -v
   ```
