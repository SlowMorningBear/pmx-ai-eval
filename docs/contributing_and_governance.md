# Contributing & Benchmark Governance SOP

## 1. Language Policy
All files in this repository — code, comments, synthetic generators, specifications, protocols, task prompts, regulatory review notes, issues, and Pull Requests — must be written strictly in **English**.

## 2. Submitting an Agent Evaluation to `LEADERBOARD.md`
To preserve benchmark credibility and prevent cherry-picking, leaderboard PRs must include:
1. **Agent Metadata**: Agent name, version/commit hash, adapter mode (`CLI`, `IDE`, or `Custom SDK`), and underlying LLM ID(s).
2. **Reproducible Logs**: Full execution summary (`eval_summary.json`) and per-task `diagnostics.json` outputs.
3. **Efficiency Metrics**: Mean wall-clock runtime and estimated API token/USD cost per task.
4. **Held-Out Integrity**: Official rankings require verification on the current quarterly held-out seed rotation.

## 3. Contributing a New Pharmacometrics Task
Every new task PR must pass the **Dual-Expert Review Gate**:
- **Zero Proprietary Data**: Only public classic datasets (with license citation) or parameterized scripts inside `synthetic_factory/`.
- **Complete Bundle**: Must contain `task.yaml`, `prompt.md`, `docs/`, `data/`, `solution_schema.json`, `grader/grade.py`, `grader/ground_truth.json`, and `grader/regulatory_review_note.md`.
- **Gold + Adversarial Verification**: Every task must include a verified Gold Solution (scoring >= 95) and at least one adversarial baseline (e.g., naive fit on Tier C dirty data triggering the <= 40 hard-fail cap) passing CI.

## 4. Anti-Contamination Quarterly Seed Rotation
The 200-project v1.0 suite is split into **100 Public Dev** projects (full graders open for local agent debugging) and **60 Rolling Held-Out** projects whose synthetic parameters and random seeds are rotated quarterly via `synthetic_factory/`.
