# Trial simulation work order · 199 and 200

## Checkpoint 1 · Protect the observed estimands

Parent [fd18c72](https://github.com/SlowMorningBear/pmx-ai-eval/tree/fd18c72598cfd15ea5a35717eaf744d4c1530448). The [commission for job 11](../../study_briefs.md) requires two prospective designs. These checks establish the existing evidence boundary before simulation. No new clinical outcomes or operating characteristics have been generated.

| Task | Baseline bundle SHA-256 | First-dose window | Target in h·ng/mL |
| --- | --- | --- | ---: |
| 199 | b9ef4c41e0e8e9f079c9dc349c1b89caf72d98d6d9bc3431f7fe556b76d07eb7 | IV, 0–336 h | 8,400,000 |
| 200 | cccb03a8fb8d2a09c273c3c563f17ed77bad66942fcc20c7f898b042ed14ddce | Oral, 0–24 h | 12,000 |

The reconstruction reads the raw EDC export, the assignment and dose ledgers and confirmed exclusions. It integrates to the exact window boundary using the recorded hours and the analytic partial area of a declining exponential or increasing line. All 1,500 subject-specific window flags and all 39 primary metrics agree with the published answers. The independent source reviewer separately checked assigned and administered cohort sizes before window exclusions. The calculation author had seen the original benchmark summaries. This is a separate implementation, without blinded reference qualification for either future simulation.

| Task and mg | Assigned outside lead-in | Missing window | Dose deviation among evaluable windows | Eligible | At target | Exact lower 95% bound | Virtual successes / 2,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 199 · 160 | 229 | 4 | 2 | 223 | 56 | 19.56% | 498 |
| 199 · 240 | 233 | 3 | 1 | 229 | 169 | 67.60% | 1,448 |
| 199 · 360 | 228 | 3 | 2 | 223 | 216 | 93.64% | 1,921 |
| 200 · 100 | 750 | 115 | 3 | 632 | 410 | 61.01% | 1,284 |
| 200 · 150 | 0 | 0 | 0 | 0 | 0 | undefined | undefined |

For 199, exclude 60 exploratory participants from the randomized comparison. Before checking windows, 227, 232 and 226 randomized participants received the prescribed first dose. Only 360 mg clears the 90% lower-bound exercise rule. In 200 four first-dose reductions appear in the ledger. One already lacks an evaluable interval. Counting all four after excluding the missing windows would remove a participant twice. No one received 150 mg. Zero participants at target in an empty arm yields an undefined percentage. Preserve NO_SUPPORTED_DOSE irrespective of any hypothetical extrapolation.

### Review requirements for the next checkpoint

1. For 199, the simulator may resample within dose from directly supported first-dose records. Keep each participant's exposure and covariates together. Define a parallel randomized allocation with 160 mg as active reference. Review the horizon and avoid extrapolating first-dose exposures to later cycles without a separately qualified model.
2. For 200, supply independent synthetic calibration and validation at multiple dose levels before enabling a nonlinear exposure bridge. Separate observed, model-projected and hypothetical results. Removing bridge support must suppress the hypothetical 150 mg projection without changing direct 100 mg results. Distinguish discontinuation, adherence and outcome follow-up. Prespecify the estimand and missing-outcome sensitivity.
3. For both, require validation of efficacy and toxicity risks and their joint behavior before clinical selection can be simulated. Without this evidence preserve supported exposure summaries and withhold clinical operating characteristics. Do not treat an ancillary event column as a validated endpoint. Freeze sample size, horizon, multiplicity, failure and selection criteria, seeds, variability distributions, validation thresholds, Monte Carlo error and independent controls before generating the new cohorts.

### Reproduce the source checks

Run from the repository root with the package dependencies installed. The script is limited to these two source formats and fixed analysis plans. The [receipt](observed.json) uses proportions. The public benchmark metrics use percentages.

```sh
python docs/coverage/reviews/trials/observed.py > /tmp/pmx-d8-observed.json
diff -u docs/coverage/reviews/trials/observed.json /tmp/pmx-d8-observed.json
```

The script checks proportions against the shipped percentages within 0.0000001 percentage points. Last-place differences in interval endpoints may vary with SciPy version. No candidate test has been added to the coverage matrix in this checkpoint.

## Checkpoint 2 · Prospective design and independent review

[Protocol](protocol.md) · [Analytic checks](design_checks.py) · [Results](design_checks.json). Run `python docs/coverage/reviews/trials/design_checks.py` to reproduce the pre-generation calculations. No synthetic outcomes were sampled in these checks.

The independent design reviewer identified three weaknesses before generation. Independent binary endpoints with the correct marginal risks move any single joint probability by at most 0.00880. The original 0.08 screen could accept this shortcut. The revised protocol includes a pooled, within-exposure dependence statistic with nonoverlapping four-SE design bands. Both hypothetical oral arms now draw from the same supported 100 mg population. Exposure comparability and overlap are required. The dropout control tests cumulative loss and arm-level composite invariants. The probability of selecting no regimen is reported without forcing a particular direction.

Under the analytic exchangeable null, the probability of any significant higher-dose comparison before selection filters is 0.030588 in 199 and 0.036668 in 200. These probabilities account for the shared control. They are separate from the chance of selecting any particular dose. A second check compares every conditional rejection boundary to a direct one-sided Fisher test. External generalizability, prospective outcomes and candidate performance remain unverified.

## Checkpoint 3 · First-draw qualification inputs

The generator uses the frozen replicate 0 streams. Files are staged outside the candidate bank. Generate them in an empty directory and check the [hashes](panels.sha256) on the generation platform (NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0). Compressed bytes may differ across platforms. The [qualification receipt](qualification.json) includes the two hypothetical support lists. Reproduce from the checkout root with the project installed.

```sh
study=$(mktemp -d)
python - "$study" <<'PY'
import sys
from pathlib import Path
from synthetic_factory.trial_panels import write_panels
for task in ("d8_tierc_199", "d8_tierc_200"):
    write_panels(Path(sys.argv[1])/task, task)
PY
(cd "$study" && sha256sum -c -) < docs/coverage/reviews/trials/panels.sha256
python docs/coverage/reviews/trials/qualify.py "$study"
```

The first generated crossover panel supports the hypothetical projection on 606 of the 632 historical donors. Keep the other 26 in the observed analysis. Validation mean log error was −0.01043, log RMSE was 0.15099 and nominal 90% residual coverage was 89.375%. The two measured dependence statistics were 0.004025 and 0.005398. These are internal consistency checks against a specified synthetic mechanism. They provide no clinical validation of the hypothetical 150 mg regimen.

## Checkpoint 4 · Independent qualification

A separate agent used only the public historical plans, raw records, staged inputs and the new protocol. It sealed the [implementation](blind/independent.py) and [results](blind/independent.json) before comparison. Run `python docs/coverage/reviews/trials/blind/independent.py "$PWD" "$study" "$study/independent.json"` with the temporary input root from checkpoint 3. On the same platform the rerun reproduced the sealed file exactly.

Run `python -m unittest discover -s tests -p test_trial_qualification.py -v`. All 1,307 donor keys agreed and donor AUC values agreed within relative tolerance 1e-10. Separate quadrature and Gauss–Hermite evaluation agreed on both panel scores and design SEs within 1e-12. Bridge estimates, validation results and the common-support ID lists agreed. Preserving both marginal event counts while forcing their overlap to the nearest independent count passed all cell tolerances but failed the dependence check. A 50% validation-only exposure inflation failed without moving the fitted slope or donor set. Missing outcomes suppressed selection eligibility while preserving a supported bridge.

### Simulation comparison family, declared before execution

Compare author replicate 0 with blind replicate 1 and stability replicate 2, separately. Include all arm and NONE selection probabilities for each scenario, plus all latent selection probabilities for 200. This gives 23 comparisons per rerun. Include arm-level mean response and toxicity proportions used for selection in all scenarios (24), 200 arm-level proportions with missed dose and cumulative loss by 8 and 16 hours (18). Exclude redundant latent selection checks in the paired stress case because the underlying outcomes must be unchanged. This leaves 62 comparisons per rerun and 124 total. Use the protocol binomial SE for selection indicators. Use the sample SD across independent trials divided by sqrt(20,000) for arm-level averages, which can be correlated within a trial. Combine the two SEs in quadrature with the same simultaneous multiplier and absolute floor. Check the two exchangeable null simulations against their exact probabilities in both author and independent runs as four further comparisons, using the exact null variance for each simulated proportion. The 128-comparison limit includes those null checks. Record donor source, seed and scenario even for suppressed outputs.

## Checkpoint 5 · Simulated trials and a counting correction

The pre-run list at bf72f3a inadvertently subtracted the three duplicate latent outcomes twice. Each rerun actually includes 23 distinct selection probabilities after deduplication, 24 endpoint averages and 18 dosing and loss averages. Two comparisons per measurement plus four analytic null comparisons give **134**. The comparison script stopped on this count discrepancy. The original list and cap remain above for audit. All 134 entries were retained with the original per-comparison multiplier 3.95008. No tolerance was widened. The nominal Bonferroni allocation before the absolute floor sums to 1.046875% instead of 1%. These are approximate Monte Carlo consistency checks. Do not cite exact 99% simultaneous coverage. Freeze a corrected family before future confirmatory runs.

The [full comparison](comparisons.csv) passes all 134 checks. The largest error relative to its limit was 61.51% for cumulative loss at hour 16 in the hypothetical 150 mg arm under parameter uncertainty. The maximum binomial Monte Carlo SE for 20,000 trials was 0.003536. [Author and stability runs](simulation.json) · [Independent simulation](blind/trial.json) · [Paired checks](blind/trial_checks.json).

| Synthetic scenario, author replicate 0 | Reference selected | Next dose selected | Highest of three selected | None selected |
| --- | ---: | ---: | ---: | ---: |
| 199 fixed | 1.965% | 51.550% | 46.395% | 0.090% |
| 199 uncertain | 1.940% | 51.650% | 46.145% | 0.265% |
| 200 fixed | 40.615% | 58.785% | n/a | 0.600% |
| 200 uncertain | 40.800% | 57.685% | n/a | 1.515% |
| 200 higher loss | 8.770% | 2.215% | n/a | 89.015% |

In 199 the hypothetical rule compares 160, 240 and 360 mg. In 200 it compares 100 and 150 mg only within the overlap population. Under the paired loss perturbation, cumulative loss rose by 15.61 and 15.48 percentage points, respectively. The conservative rule counts missing outcomes as failure and toxicity. The 87.50 percentage point increase in NONE (paired Monte Carlo SE 0.234 points) reflects that rule and loss mechanism. Latent outcomes were unchanged. It does not establish a real increase in toxicity. Historical decisions remain 360 mg and NO_SUPPORTED_DOSE. Do not use simulated selection as observed dose support.

To reproduce with the staged inputs from checkpoint 3, run the following commands. Each simulator uses separate seed keys. Replicate 1 uses independently derived donor exposures and an independent statistical implementation. The null scenario uses purpose null. Keep the blind files sealed.

```sh
review=docs/coverage/reviews/trials
mkdir -p "$study/blind"
python "$review/simulate.py" "$study" "$study/simulation.json"
python "$review/blind/trial.py" "$review/blind/independent.json" "$study/blind"
cmp "$review/simulation.json" "$study/simulation.json"
cmp "$review/blind/trial.json" "$study/blind/trial.json"
python "$review/compare.py" | cmp - "$review/comparisons.csv"
python -m unittest discover -s tests -p 'test_trial*.py' -v
```

The same-platform replays reproduced both simulation files byte for byte. Cross-platform comparisons should account for floating-point and generator version differences. Before these studies can become graded tasks, define the candidate deliverables and stochastic equivalence policy, review the rubric with valid alternatives and negative controls, then integrate into the release builder and replay the changed sources.

## Checkpoint 7 · Candidate scoring preflight

[Proposed policy](scoring.md) · [Predeclared controls](controls.sha256) · [Results](score_controls.json). Run `python docs/coverage/reviews/trials/score_controls.py` and `python -m unittest discover -s tests -p 'test_trial*.py'`. The empty independent and stability lists mean no failed stochastic comparisons. These comparisons operate on normalized simulation receipts. They are not candidate grading runs.

For both designs, destroying dependence without changing the marginal event counts blocked clinical selection and retained the exposure evidence. Inflating the validation panel alone withheld the 150 mg projection while retaining all 632 observed 100 mg donors. The supported 100 mg conditional mean in this fallback population was 16,048.18 h·ng/mL. The bridge-qualified comparison uses 606 donors in each arm. The correct alternative simulations passed under both seed choices. A one-count imbalance was rejected even though the individual proportion remained within tolerance. A changed paired claim failed without changing the marginal simulation results.

The review does not yet test score loss in an actual submitted analysis. Installation still requires candidate documentation, public schemas, reference integration, score-group dependency checks and replay on altered inputs. Keep the original 200 task contracts active until those checks are complete.

## Checkpoint 8 · Candidate integration

[199 instructions](../../../../tasks/d8_tierc_199/docs/trial_plan.md) · [200 instructions](../../../../tasks/d8_tierc_200/docs/trial_plan.md) · [Scoring code](../../../../harness/scorers/trial.py). The released cases add seven scored tables to each of the five historical evidence tables. The derived historical metrics, actions, operational counts and original evidence remain unchanged. The earlier checkpoints document development before the candidate contracts were installed. The independent reviewer clarified the washout requirement, PRIMARY endpoint labels and derivation of observed proportions from the composite rates.

| Case | Bundle hash at 12eeb12 | Primary historical decision |
| --- | --- | --- |
| 199 | 9e2b6af5c294aa9e14fc255aef1a6ef68ceb985db65e23cdb01a5894c265344b | 360 mg |
| 200 | ccde6bf3b7050a6a881f757bc4bcb5b1cfe2bbba63c09436624bb17b2c0e867b | No supported dose |

The evaluator applies stochastic equivalence to three groups only. It checks self-replay separately at the tighter ordinary tolerances. The independent and stability streams, substituted into the complete evidence package in reverse row order, both received full credit on both tasks. Substituting the alternate stream for a candidate's own replay failed the consistency check. Changing one donor ID removed membership and selection credit while retaining the historical summaries. The [release tests](../../../../tests/test_trial_release.py) also exercise duplicated, empty and inconsistent evidence.

The two author-generated reference submissions and one fixed-output fixture per task were graded using [the complete transfer harness](replay_controls.py). Reproduce with `python docs/coverage/reviews/trials/replay_controls.py` in the installed checkout. Both types of submission scored 100 on the original input. On revised sources the updated reference retained 100 throughout. The following losses apply to the fixed-output fixture only.

| Case | Source correction | Score | Score loss |
| --- | --- | ---: | ---: |
| 199 | Break conditional dependence | 76.74 | 23.26 |
| 200 | Break conditional dependence | 76.32 | 23.68 |
| 200 | Inflate validation test AUC | 65.28 | 34.72 |

These public regression fixtures test the evaluator. Candidates with access to the repository can inspect them. They provide no evidence of discrimination among three real agent configurations. The scientific review and independent simulations are agent work, without human clinical approval. The new scorer files change the suite fingerprint even for selections that omit these cases. Use the original commit for historical scores and a new run directory for this revision.

### Cross-platform source controls

The first CI run for PR 10 found a one-ULP difference in the projected mean AUC (27373.541899241416 versus 27373.541899241412). It compared a newly calculated value with a stored result from another environment. The controlled revision now recomputes the baseline and altered inputs in the same numerical environment before requiring exact equality. The published reference, candidate tolerances and transfer scores did not change.
