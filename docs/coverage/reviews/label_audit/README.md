# Can a high score hide a wrong primary conclusion?

Yes. In a controlled audit at 8da1dd5, one deliberately wrong primary categorical choice still left 61 of 64 cases at 95 points or above. In ten cases the result reached at least 99. All 64 errors were detected. The small loss often reflects a single field inside a much larger metric group. This is not an estimate of how often an agent fails.

## Which cases were tested?

The [coverage register](../../register.csv) designates a primary signal in each task. The census concerns that field only. It does not measure the difficulty of the whole case.

| Kind | Domains | Tasks | Interpretation |
| --- | --- | ---: | --- |
| Numerical count | D1 and D3 | 56 | Counts of reliable estimates or eligible pairs |
| One allowed declaration | D2, D4 and D6 | 80 | A candidate can copy the label without looking at the data |
| Multiple admissible labels | D5, D7 and D8 | 64 | One consistent wrong choice was tested in each case |

The fixed declarations describe the limits of a descriptive screen, absence of a dose target or absence of comparative benefit and risk outcomes. They can be important to state. Their presence alone gives no evidence that the agent recognized the limitation. In particular, 110 has a fixed dose declaration and a separate, data-dependent decision ledger.

## Matched error experiment

Keep every other answer intact. Change the same primary label in solution.json, its replay and the computed script metrics. Require the altered answer to remain schema-valid. Keep any other evidence that contradicts the changed label. Eligibility, fitted values and other quantitative calculations remain correct by design. This isolates the existing point loss for one field even when the package is internally inconsistent.

| Wrong primary signal | Runs | Final range | At least 95 | At least 99 |
| --- | ---: | ---: | ---: | ---: |
| D5 BE conclusion or inappropriate BE claim on DDI | 22 | 96.88–99.43 | 22 | 1 |
| D7 wrong mechanism limitation | 22 | 95.00–99.58 | 22 | 7 |
| D8 reversed dose support | 20 | 92.50–99.64 | 17 | 2 |

Every changed answer lost some credit. None triggered a hard gate. An [independent formula](predict.py) predicted each result from the existing rubric. In nine cases the affected metric had a dedicated group. The other 55 shared the general prespecified metrics group. The [raw receipts](results.jsonl) give one row per task with recorded changes and hashes for the 64 altered executions. A [second replay](mismatches.json) reproduced all 64 control receipts and flagged each incorrect choice. The [protocol](protocol.md) explains why 95 was selected after inspection. It is an exploratory display filter with no effect on official scores.

## Read actual agent runs

For rubric 3 batches graded with manual_suite or pi_suite, open primary_signals in eval_summary.json. The role_counts cover the entire assignment. The choices section and choices_by_domain use only multivalued primary fields after merging accepted aliases and ignoring null. The denominator includes all assigned choices. NO_REPLAY, GATED, MATCH and MISMATCH are disjoint. NO_REPLAY takes priority over a gate when execution did not complete. A clean replay here means completed execution without a hard gate. Missing metric evidence on an otherwise clean replay counts as a mismatch.

The assigned fraction divides clean matches by assigned choices. The conditional fraction divides them by clean replays among choices. A zero denominator gives null. Inspect mismatches_at_least_95 first. It lists high-scoring clean submissions with the wrong primary signal. Other errors, including incorrect prose, fall outside that list.

The tasks map and Pi results.csv also expose raw field status, role, choice outcome, decision_claims and decision_scope. These last two group statuses concern 110 and 200. Their [prose assessment](../decision_v2/README.md) requires separate blinded readers. The added columns and summary do not change the score or the 3 by 3 plan.

For the README examples at seed 42, the random ten include three primary choices and the 80-case difficulty selection includes 26. Neither denominator represents the entire spectrum of clinical decisions. Report matched selections and compare actual failure examples before revising weights.

## Reproduce

From the checkout root, use an isolated environment with dependencies installed. The probe and diagnostic replay execute the evaluator's fixed control scripts. Run without Python optimization so the assertions are active.

```bash
audit=docs/coverage/reviews/label_audit
PYTHONPATH=. python "$audit/probe.py" > /tmp/pmx-signals.jsonl
python "$audit/verify.py" /tmp/pmx-signals.jsonl
PYTHONPATH=. python "$audit/diagnose.py" > /tmp/pmx-mismatches.json
python -m unittest discover -s tests -p test_primary_signals.py
```

Next calibration should compare correct and incorrect dispositions under a changed target or newly available evidence, and test whether the agent reconciles inconsistent supporting numbers. Keep an explicit declaration when the study design requires it. Do not create fictitious clinical targets just to increase label diversity.
