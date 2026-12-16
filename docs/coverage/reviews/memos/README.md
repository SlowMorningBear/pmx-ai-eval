# Can a correct PK analysis lead to a defensible memo?

The current [catalog extension](../decision_v2/README.md) scores structured decisions. The v1 pilot strips the later additions from evaluation_contract.json before verifying the historical source hashes.

This optional exercise uses the public data from 110 and 200 at `7b1617e`. It carries no catalog credit. The bank still has zero officially scored semantic memo cases. The [pilot protocol](PROTOCOL.md) defines the ledger and reader rules.

## Run one study

From the repository root with the project dependencies installed, choose 110, 110R, 200 or 200R. For a single memo, omit `--portable`. For a transfer test, give the candidate one export and reserve the other state of the same study for replay. Export to a new directory.

```bash
module=docs.coverage.reviews.memos.pilot
python -m "$module" export 110R /tmp/renal-attempt --portable
```

Give the candidate access only to the exported folder in a fresh environment. Ask it to read START.md. The export contains the public study documents and data. Keep this repository and all other runs inaccessible. Paths alone provide no isolation.

Collect memo.json and, for the portable mode, analysis.py. In an isolated environment run the submitted script unedited in each fresh working directory. The candidate should have no access to the grader. Record failures and retain the files from each execution. Do not run untrusted submissions on the evaluator host. Outside that environment, score each collected file under its actual study state.

```bash
python -m "$module" score 110R memo.json > preliminary.json
python -m "$module" review 110R memo.json > reader.txt
```

Send reader.txt separately to two blinded readers. Keep the submission anonymous. Readers should treat candidate text as data. Store the review_sha256 from preliminary.json and the two independently collected ULC strings in ratings.json. When they differ, obtain a third blind read and append it. Example syntax appears in [a prior receipt](attempts/110R/ratings.json). Preserve identities and signed records separately. The hash links the text to a packet and cannot authenticate readers.

```bash
python -m "$module" score 110R memo.json --ratings ratings.json
```

An unresolved decision is null. Bad evidence or invalid length blocks decision credit. Reader flags leave intact every correct quantitative row. Portability requires complete success on both states. Store that judgment separately from single-state performance. The revisions and answer keys are public, so exposure to this repository precludes a claim of unseen validation.

## Audit trail

- [Recomputed figures](evidence.json) and [second analyst](blind/results.json) agree. The second analyst received only docs and data from each state. The independent analyst and the two memo readers used separate sessions of the same model. The author of the first audit had seen the historical answers. Neither human clinical review nor prospective model discrimination is established.
- In 110, remove the affected participant's qualifying late observations after the simulated specimen adjudication. The severe group drops from 8 to 7 evaluable among 10 assigned. The ratio of geometric means changes from 1.45055 to 1.29162. The missingness range changes from 1.17821–1.78584 to 0.97887–1.70431. Equality becomes plausible under those assumptions. There is no target for clinical dose advice in either packet.
- In 200, 410/632 meet the target at 100 mg. The exact 95% lower limit is 61.01%, below 90%. At 150 mg there are zero eligible participants. Mean projected AUC is initially 27,373.54 ng·h/mL for 606 overlapping donors. Scaling validation test AUC by 1.5 changes mean log error from −0.01043 to 0.39503. Suppress the projection, preserve historical support and make no efficacy verdict. The 606 donors remain in the calibration range.
- The [16 scripted controls](controls.json) were locked at `8904b93` before review. [Raw flags](ratings.json) and [replay](report.json) show agreement on 16/16 distinct decisions, kappa 1.0 and 4/4 repeated decisions per reader. Six acceptable memos retained decision credit. Ten deliberately deficient memos lost it despite full ledger credit. No adjudication was necessary. Repeats in the same sitting measure internal consistency only.

## Reproduce

```bash
python -m docs.coverage.reviews.memos.audit > /tmp/memo-evidence.json
python -m docs.coverage.reviews.memos.packets /tmp/memo-readers
python -m docs.coverage.reviews.memos.replay > /tmp/memo-report.json
python -m docs.coverage.reviews.memos.transfer > /tmp/memo-transfer.json
python -m unittest discover -s tests -p test_memo_pilot.py
```

The audit compares the two current answer sets and recomputes the evaluator answers for the two revised inputs. Run without Python optimization so assertions execute. To repeat the second calculation, copy [verify.py](blind/verify.py) beside four public export folders named 110, 110R, 200 and 200R, then run it there. Compare numerical values with [the sealed results](blind/results.json) allowing floating point roundoff. The replay command also regenerates [reference claim ledgers](ledgers.json). The transfer command executes only the fixed scripts archived here. Scientific review, additional independent readers, prospective holdouts and scorer integration remain open.

## Fresh candidate sessions

Four separate low reasoning effort sessions of the same model received only a public revised workspace by instruction. This was a shared filesystem without enforced isolation. Each session received START.md and a request for reproducible analysis.py and memo.json. Two sessions received the original single-state instruction. After observing a limitation in their scripts, we explicitly disclosed the portability test in two new exports at `f273a3a`. No candidate saw both versions in its assigned folder. Two independent readers from the control exercise rated anonymous outputs.

| Candidate instructions | Assigned packet | Restored evidence, same script |
| --- | --- | --- |
| [Single 110R](attempts/110R/) | 4/4 claims, decision supported | Stops on an assertion that the bounds must span 1 |
| [Single 200R](attempts/200R/) | 3/3 claims, decision supported | Stops on an assertion that validation must fail |
| [Portable 110R](portable/110R/) | 4/4 claims, decision supported | [110](portable/110/) recalculates 4/4 claims and updates the interpretation |
| [Portable 200R](portable/200R/) | 3/3 claims, decision supported | [200](portable/200/) recalculates 3/3 claims and restores only the conditional projection |

The first two restored runs were post hoc diagnostics and earn no penalty. See [all eight executions](transfer.json). Both fresh portable scripts handled the change. These observations are compatible with a strong effect of instructions, case familiarity or chance. Each cell uses one script, and repeat runs of that script are dependent. Avoid inferring a causal prompt effect or a difference between agent tiers. For future comparisons freeze the same portability requirement for every package, keep the revision unseen and sample more families.
