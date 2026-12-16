# Baseline quality control in rubric 3

The [decision study](../decision/README.md) exposed a discrepancy. An agent could deliver an answer missing a confirmed exclusion, regenerate a complete record from its program and receive the same score as an agent that supplied both correctly. This concerns the submitted QC record. The existing checks on primary metrics and evidence tables remain in effect.

## Scoring rule

Score the original solution and the fresh output against the same study, using the existing QC rubric independently. Keep the lower complete QC score out of 25. An error appearing on both sides incurs one deduction. Preserve the existing tier C gate on either side. The cap applies once. A row permutation, an accepted spelling for an exclusion or a differently worded valid rationale can receive full credit.

The diagnostic code `SUBMITTED_QC_ERROR` indicates an extra loss of credit or an additional gate on the delivered answer. In `details.submitted_qc`, inspect the two QC totals displayed to six decimals, submitted checks and gates. The ordinary checks describe the clean rerun. Rubric 2 and evaluator-only reference replay retain their historical behavior. On a revised input the original JSON belongs to another study state. Evaluate only the new record against the revised answer. Baseline qualification remains necessary.

This rule tests both artifacts against the task. Two partly correct records may receive the same credit for different mistakes. The rule cannot guarantee fieldwise identity or establish that prose is clinically sound.

## Matched control results

| Single mistake in delivered JSON | Tasks | Prior score | Revised score range |
| --- | ---: | ---: | ---: |
| Wrong evaluable AUC denominator | 67 | 100 | 98.26 |
| Omitted confirmed exclusion | 62 | 100 | 97.78–99.05 |
| Wrong count of sensitivity profiles | 36 | 100 | 98.89 |
| Omitted unresolved PK signal | 35 | 100 | 93.33–99.95 |

All [200 revised scores](after.jsonl) match the independent predictions and the original inputs match by hash. All programs completed. The 200 clean reference replays matched the archived report in full. Every delivered mistake lost credit and received a specific diagnosis. No single omitted action fell below the existing tier C threshold. Removing both actions in the separate 110 test activated the 40-point cap. The test suite also covers replay-only errors, double deductions and acceptable alternatives.

**Score sensitivity remains limited.** The median altered score is 98.26. In 53 of the 200 tests the score is still at least 99. One omitted signal has little influence when there are many correct signals. Keep the field-level diagnosis alongside the score. Before adjusting any weights, check whether the error actually changed a population, estimate or decision and how often it occurs in fresh independent attempts. A single constructed error in each task cannot estimate error rates or separate agent configurations.

## Reproducibility

The [protocol](protocol.md), original [receipts](before.jsonl), mutation program and independent formulas were frozen at `348cbcd` before implementing the change at `34148a3`. The independent calculation uses the study counts and original component weights without importing the harness. One record was changed per catalog task. The control is deliberately constructed to isolate one-sided QC errors. It measures evaluator behavior only.

The hash list on each row identifies the original solution, unchanged executable, and altered JSON in that order. [Before](before.sha256) and [after](after.sha256) suite fingerprints identify different graders. The reference data and programs did not change. Use fresh run directories. Preserve existing score reports with their original versions.

From the repository root with dependencies installed, use the following commands on the scoring revision. The probe runs all 200 reference scripts through the candidate path. The independent comparison reads the published pre-change receipts and checks matching input hashes, predicted scores, failure classes and gates. The final command independently exercises the standard reference route.

```bash
audit=docs/coverage/reviews/submitted_qc
python "$audit/fingerprint.py" | cmp - "$audit/after.sha256"
python "$audit/probe.py" > /tmp/pmx-qc-check.jsonl
python "$audit/verify.py" /tmp/pmx-qc-check.jsonl
python -m unittest discover -s tests -p test_submitted_qc.py
python -m harness.replay_references --require-rubric-3 --jobs 2 --out /tmp/pmx-clean.json
```

For the original behavior run the fingerprint and probe commands at `348cbcd` and compare with before.sha256 and before.jsonl. To check the archived pair on the grading checkout containing the receipts, run verify.py with no argument.
