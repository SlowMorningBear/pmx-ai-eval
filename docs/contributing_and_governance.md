# Contributing and benchmark governance

## Language and source material

Write current code, comments, synthetic generators, specifications, protocols, prompts, review notes, issues and pull requests in English. The publisher's archived v2.0 white paper retains its original Chinese text. The bank master plan describes the current design and its limitations. [Design archive](history/README.md) · [Bank master plan](BANK_MASTER_PLAN.md)

## Submitting an agent evaluation

Rubric 3 defines the current bank evidence contract. Pass `--rubric 3` explicitly to the CLI for new comparisons. Give the agent only the exported task workspace. Preserve the public task selection, exact benchmark commit and scorer fingerprint so another evaluator can reproduce the comparison. [Run guide](../RUN_BENCHMARK.md)

- Record the agent name and revision, adapter mode, underlying model IDs and tool settings.
- Supply the execution summary, per-task diagnostics, assigned task IDs and completed replay count. Include missing submissions when reporting the mean across assigned tasks.
- Report mean wall-clock runtime and estimated cost per task. Mark unavailable cost or token data explicitly.
- Compare runs on the same tasks and rubric. Report the split and any earlier access to the cases. [Leaderboard](../LEADERBOARD.md)

## Contributing a task

Submit the task for dual-expert review. Reviewers should check the scientific question, estimand, synthetic inputs, reference calculation and grading behavior against the public study instructions.

- Use synthetic study records and cite the license for public reference materials. Exclude proprietary files and patient records.
- Include the task metadata, prompt, output schema, input data and study documents. Supply the ground truth, regulatory review note and executable reference analysis under `grader/`. Record any required changes to the shared grader or generator.
- Verify the reference score by replay and include an incorrect submission that exercises the intended failure condition. Document the expected score or cap and check the actual diagnostics.

## Public splits and evaluation integrity

The released catalog contains 200 tasks. The 125 `dev` tasks and 75 `heldout_rolling` tasks both ship with public inputs and graders. The rolling label identifies a subset within the published snapshot. A claim about performance on unseen cases requires a separately controlled evaluation with documented access and versioning. [Catalog](../catalog.json)
