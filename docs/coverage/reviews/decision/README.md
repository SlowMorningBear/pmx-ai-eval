# Decision evidence under paired source changes

These historical submissions predate the scored decision ledgers. Use checkout b200f40 to reproduce this page. See [the current decision review](../decision_v2/README.md) for the new contract.

This [protocol](protocol.md) adds executable checks to the clinical decision studies in 110 and 200. It does not grade prose. The separate [memo pilot](../memos/README.md) still needs independent clinical review. No baseline data, official point allocations or reference answers changed.

## What should change?

For 110 two independent integrations agree on all 17 evaluable severe and normal AUCs per administered mg and the eight simulated losses. Seven of the eight leave the range above unity. The draws scheduled for hour 24 for 0004 and 0009 occurred at 22.607 and 23.675 h. Neither supports extrapolating to 24 h after loss of the later samples. The nominal 24 h value for 0009 survives the new adjudication. Its unusual concentration alone cannot justify deleting it.

| Severe vs normal | Evaluable severe / assigned | Ratio | Missingness range | Covers equality |
| --- | --- | ---: | --- | --- |
| Original | 8/10 | 1.450550 | 1.178213–1.785837 | No |
| A, 0004 | 7/10 | 1.291623 | 0.978867–1.704307 | Yes |
| B, 0009 | 7/10 | 1.390282 | 1.053637–1.834488 | No |

The ranges reflect specified missingness scenarios. They are not confidence intervals. There is no clinical dose target. The fixed revisions retain 36 evaluable profiles overall, with six confirmed exclusions and all 40 Cmax profiles. The nominal key sets in the eight-subject exploration differ as documented in the protocol. These are deliberate contrasts selected after exploration.

For 200 historical support stays fixed. At 100 mg, 410 of 632 evaluable participants meet the target. There are no eligible observations at 150 mg. The dependence revision blocks trial selection while preserving the hypothetical mean AUC of 27,373.54 ng·h/mL at 150 mg. The validation revision withholds both the projection and trial selection. Neither establishes a clinical efficacy conclusion. See the [independent trial review](../trials/README.md).

## What passed?

| Run | Original | A or dependence | B or validation | Joint numerical qualification |
| --- | ---: | ---: | ---: | --- |
| 110 reference | 100 | 100 | 100 | Pass |
| 110 fresh attempt | 100 | 100 | 100 | Pass |
| 110 authored count rule | 100 | 100 | 97.5 | Fail on B |
| 200 reference | 100 | 100 | 100 | Pass |
| 200 fresh attempt | 100 | 100 | 100 | Pass |

[Receipts](results.json) give program hashes and individual group status. Each fresh attempt came from a separate low-effort session of the same model family on a shared host. Both received only their public case by instruction and were told the program could be rerun on changed inputs. Directory separation was not enforced. Both submitted programs were replayed unchanged. Each row reuses a single program. Neither task exposed a numerical failure in those two attempts. Equal top scores leave discrimination unresolved. The authored control changes only the severe direction rule after collection. It illustrates why a small point loss can accompany a consequential mistake. It is excluded from candidate performance.

Independent code review found that a replay could repair a missing disposition in the delivered JSON. The separate qualification checks the submitted task ID, counts, action keys and tail review as well as the replay. A regression test deletes an adjudicated action while keeping the correct script. Parent rubric handling of this risk across other cases needs separate review. Protocol reconciliation thresholds apply to the independent references. Candidate comparisons retain the catalog tolerances.

## Reproduce

Run from the checkout root with project dependencies. Inspect the archived programs before executing them in an isolated environment. The last command runs both references, both archived programs and the authored counterexample. For evaluating other submissions see the [transfer guide](../../../calibration/catalog_transfer.md).

```bash
study=docs/coverage/reviews/decision
python "$study/independent.py" tasks/d4_tierc_110 > /tmp/renal-independent.json
python "$study/reconcile.py"
python -m unittest discover -s tests -p test_decision_transfer.py
python -m docs.coverage.reviews.decision.check > /tmp/decision-results.json
```

Compare the first output with independent.json allowing floating-point roundoff. The reconciliation uses the sealed copy. New grader fingerprints can differ from the archived receipts. These exercises have no separate catalog point value. Scored evidence for clinical memo interpretation remains open.
