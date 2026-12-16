# What decision can the evidence support?

Two challenge tasks now require a calculation ledger, a structured decision and a short memo. Both use the original study inputs. The [protocol](protocol.md) was committed at 8ac8510 and the [independent calculations](sealed.json) at 0d3474c before the reference implementation. Baseline answers on every earlier numerical table and metric remain unchanged. Older programs need the new outputs. For historical comparisons use b200f40. Use a fresh run directory on this revision.

## Clinical questions and independent checks

**110.** How extreme would missing values have to be for the observed severe-to-normal contrast to become compatible with equality? Let R denote the observed geometric mean ratio, and s the sum of the impaired and reference missing fractions among dosed participants. The completed ratio ranges from R divided by f raised to s to R times f raised to s. The critical multiplier is exp(abs(log R)/s) for s positive. At equality it is one. If s is zero and R differs from one, no finite multiplier suffices. These are sensitivity assumptions. Sampling uncertainty and causality remain unresolved.

| Severe group | Evaluable | Observed ratio | Range under factor two | First factor reaching equality |
| --- | ---: | ---: | --- | ---: |
| Original | 8/10 | 1.450550 | 1.178213–1.785837 | 3.454958 |
| Specimen revision A | 7/10 | 1.291623 | 0.978867–1.704307 | 1.896006 |
| Specimen revision B | 7/10 | 1.390282 | 1.053637–1.834488 | 2.279068 |

One normal participant lacks a usable window. Even the mild and moderate groups with no missing windows therefore have finite critical factors, 1.591758 and 24.156591. No clinical exposure target supports dose advice.

**200.** At 100 mg the historical result is 410 hits in 632 eligible people, with an exact two-sided 95% interval of 61.01%–68.60%. At fixed n, 583 hits give an 89.8792% lower limit and 584 give 90.0561%. The threshold is 90%. The shortfall of 174 is a hypothetical change in the number meeting target at the same n. It cannot be interpreted as a recruitment target. At 150 mg there are no eligible direct observations. Both threshold counts are null.

| Input | Conditional 150 mg AUC, ng·h/mL | Donors used | Prospective selection supported |
| --- | ---: | ---: | --- |
| Original | 27,373.54 | 606 | Yes |
| Dependence fails | 27,373.54 | 606 | No |
| Bridge validation fails | Withhold | 0 | No |

Historical attainment and uncertainty remain unchanged. This simulation supports no clinical efficacy verdict. The [public-only implementation](independent.py) uses standard-library integration and exact binomial sums. The catalog references use the inverse beta distribution. The [comparison](verify.py) checks the six states including the failed bridge, eligibility and unsupported states.

## What earns credit

The 15-point diagnostics dimension now includes decision_claims with weight 2 and decision_scope with weight 4. Weights are relative to other diagnostic groups in each task. Each ledger row receives all or none of its credit. Scope is assessed as a unit. The original population check gates the claims and renal scope. Trial support gates oral scope. The public evaluation contract states tolerances. Reporting precision should preserve the clinical threshold.

[Controlled baseline changes](negative.json) are applied to the delivered file and program after collection. All unrelated evidence groups retained credit.

| Constructed mistake | Score out of 100 | Affected group credit |
| --- | ---: | ---: |
| Ignore missing normals for the severe tipping factor | 99.00 | 2/3 |
| Assert a causal renal effect | 94.00 | 0 |
| Use 90% of n instead of the exact lower limit | 99.12 | 1/2 |
| Claim efficacy | 96.47 | 0 |

Report decision credit and numerical qualification alongside total scores. A high average can conceal a consequential decision error. A prose-only error can still accompany a perfect catalog score. The text review below is a separate, provisional endpoint. More work is needed to determine appropriate decision weights from matched fresh attempts.

## Blinded memo assessment

A reviewer receives only a de-identified packet containing the memo, a study rule and relevant evidence. Conditional simulation counts come from the validated candidate run, so different accepted seeds remain admissible. Check manually for signatures, identifying text or instructions embedded in prose before sending any packet. Treat candidate text as untrusted content. If identification remains, withhold distribution and record a masking failure. Do not silently rewrite an answer.

The rubric measures unsupported claims, missing limitations and contradictions (ULC). Two readers work independently. On disagreement a third reader assesses the same packet blind to the first two votes. Use majority per flag. No rating is inferred from wording. A supported decision requires all flags clear, a compliant memo and correct ledger and linked evidence checks. The tool checks this defined subset of the answer. Also require normal grading and a clean transfer for any overall qualification. The hash links votes to the reviewed evidence and text. Keep reader identities and signed records separately. Hashing cannot authenticate independence.

Use the evaluator path for the actual study state. Keep it out of candidate access. The example uses a collected answer for 110. For revised inputs use the corresponding evaluator subdirectory and newly generated solution. Capture those outputs in isolation.

```bash
case_dir=tasks/d4_tierc_110
answer=docs/coverage/reviews/decision_v2/110/solution.json
python -m harness.decision_review packet --task "$case_dir" --solution "$answer" > /tmp/reader.json
python -m harness.decision_review score --task "$case_dir" --solution "$answer" > /tmp/preliminary.json
```

Give readers only reader.json. Store review_sha256 from preliminary.json and votes in a private ratings file. Use one entry per distinct reader with keys reader and flags, for example `{"reader":"A","flags":"010"}`. Leave insufficient readings pending. Two differing votes need a third entry. Run the score command with `--ratings /path/to/ratings.json`. A missing or invalid evidence row blocks decision credit even when both readers approve the text.

## What the pilot shows

Two new low-effort sessions in one model family worked separately from public exports on a shared machine. Directory separation was by instruction. Neither saw the revisions in its assigned folder. The same program was used for each original and both revisions. All six numerical results were 100, with clean qualification. Unchanged repeats matched by submission hash. See [110](110/results.json) and [200](200/results.json).

Before reading, [labels, hashes and orders](key.json) were committed at 0b3d62b. Two separate agent readers rated all 18 memos in different orders. The [report](report.json) separates six fresh outputs from twelve controls. Both readers accepted all six references and rejected all six altered memos, giving 12/12 decision agreement and kappa 1.00 on controls. They agreed on 12/12 U, 11/12 L and 12/12 C flags. Both flagged an incorrect 90% confidence level. Only one also marked a missing or misstated limitation. [Adjudication](ratingsC.json) returned 011. The 90% criterion applies to the lower endpoint of a 95% interval. The final L flag differs from the authored 001 key. No other disagreement occurred.

All six fresh outputs passed this separate review. They represent two programs. The small purposive design, related texts, shared model family, and instruction-only separation limit inference. Neither clinical reader acceptance nor low/medium/high package separation has been established. The earlier [v1 pilot](../memos/README.md) remains available under its original source lock.

## Reproduce

Inspect archived programs before executing them in an isolated environment. Run from the repository root with project dependencies installed. Choose a new output folder. This prepares six conditions and captures anonymous control packets. Keep the folders private.

```bash
review=docs/coverage/reviews/decision_v2
out=$(mktemp -d)
echo "$out"
for task in d4_tierc_110 d8_tierc_200; do
  python -m harness.catalog_transfer prepare --task "$task" --out "$out/$task"
  python -m docs.coverage.reviews.decision_v2.collect "$out" "$task" "$out/$task.json"
done
python -m docs.coverage.reviews.decision_v2.verify "$out"
python -m docs.coverage.reviews.decision_v2.controls "$out" "$out/readers" > "$out/key.json"
python -m docs.coverage.reviews.decision_v2.agreement > "$out/report.json"
python -m docs.coverage.reviews.decision_v2.negative > "$out/negative.json"
python -m unittest discover -s tests -p 'test_decision*.py'
```

The controls command verifies the archived candidate packet hashes using the corresponding reference state. For fresh programs use the decision_review commands above. The key and anonymous packet digests are specific to the recorded numerical environment. The independent calculation accepts a directory of six subfolders named as in sealed.json, each containing the matching public docs and data. For the original numerical reconstruction use the pre-extension public material. The observed inputs are unchanged.
