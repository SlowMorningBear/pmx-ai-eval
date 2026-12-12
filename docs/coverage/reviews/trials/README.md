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
