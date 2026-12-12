# 174 · Individual model evaluation

Parent e18b7bf, d7_tierc_174, SHA-256 e57b69507a3da1f01931174847944baf8a4445f17035dd603212478fd6cbfe64. Job 09. Preserve the original aggregate diagnostic and its scientific limits.

## Checkpoint 1 · Historical evidence

Run `python docs/coverage/reviews/174/support.py` and `python docs/coverage/reviews/174/refit.py`. The [source census](support.json) reconstructs the first-period population, dose and weight restrictions, split, median clocks and censoring from raw CSV ledgers. The [alternative fit](refit.json) uses matrix exponentials and L-BFGS-B from six prescribed starts. Five recalculated fit metrics agreed within 0.00000004. The implementation author had seen the historical answers. A separate agent checked dose and bin support from the public inputs.

| First-period population | Subjects | Post-dose samples | BLQ |
| --- | ---: | ---: | ---: |
| Before dose and weight restrictions, after adjudication | 220 assigned | 1,540 | 261 |
| Restricted training | 51 | 346 | 64 |
| Restricted holdout | 17 | 118 | 15 |

Four samples were excluded by adjudication. Eight participants received reduced doses. The holdout includes only four observations at each of 0.5, 8, 12 and 36 hours. Only three of 17 measurements at 48 hours are quantifiable. The 346 training and 118 holdout observations each have unique subject/nominal-time keys. They cannot establish same-time assay variability.

For the first-order oral model let k = (CL/F)/(V/F). Exchanging k and ka while setting V/F to (CL/F)/ka leaves the curve unchanged at the same apparent clearance. At 480 positive times the maximum absolute log difference was below 2e-14. The alternative fit found V/F around 74.34 L with ka near 1.05/h in the candidate and V/F around 8.84 L with ka near 0.125/h in the unrestricted comparator. Both score about 0.963 log RMSE on holdout. A single isolated occasion cannot identify induction.

Preserve the original split. Use a controlled companion for testing residual model repair. Never grade an unidentifiable parameter branch as unique or condition population predictions for new participants on held-out outcomes.

## Checkpoint 2 · Controlled experiment

The [frozen plan](plan.md) precedes generation. Regenerate via synthetic_factory.diagnostic_sources.write_diagnostic and verify [source hashes](source.sha256) in the resulting task. Three independent panels of 160 each use a typical 74 L volume and 0.12/h elimination rate close to the locally supported oral branch. The source generator sets a 0.32 log-scale subject SD. A uses constant 0.21 measurement SD, B uses 0.12 then 0.40, C has no late support. No subject-level estimate transfers to the historical analysis. These controlled experiments test error handling and qualification, not external clinical calibration.

## Checkpoint 3 · Independent computation

An agent with only the locked plan, field list and public CSV used [dense covariance and conditional prediction](blind/check.py). The deposited [digests](blind/SHA256SUMS) refer to the script and decompressed JSON. Run the script from a disposable copy of the public task. Compare the archived output to the posterior-precision implementation with `python -m docs.coverage.reviews.174.compare` at repository root. [All 26,556 cells](comparison.json) were compared by key including nulls. Maximum absolute log likelihood difference was below 6e-13 on the author platform. Both implementations share the specified random stream and numerical libraries. Agreement does not establish external scientific validity.

## Checkpoint 4 · Plot and error review

Recreate the [profiles](profiles.png) with `python docs/coverage/reviews/174/profiles.py profiles.png`. The original first-period source has pronounced late upward excursions. It includes adjudicated records here for source inspection only. BLQ values break lines. The three controlled panels use measured clocks and replicate draws with less structural variation. They do not attempt to recreate every source error.

With matplotlib installed, run `python docs/coverage/reviews/174/render.py tasks/d7_tierc_174/grader/gold_solution/solution.json diagnostics.png` or substitute a candidate solution. The [review sheet](diagnostics.png) uses the submitted values. In B, spread increases beyond the early window. The split fit gains 392.91 calibration AIC units and 1.671 validation log score units per subject. A shows a small validation gain of 0.018 despite a calibration AIC disadvantage of 1.73. Choosing split on A solely for this gain uses the evaluation sample for selection. C lacks late observations. At 36 hours, only 32 and 34 of 120 samples in A and B are quantified. The positive residuals there reflect selection above the limit. The censoring counts fall inside both models' simulation bands. These counts alone cannot establish a superior fit.

Run `python -m unittest discover -s tests -p 'test_diagnostic_174.py'` and `python -m harness.catalog_transfer prepare --task d7_tierc_174 --out /tmp/diag174` with a fresh destination.

| Source change | Records | Recomputed reference | Unchanged baseline evidence |
| --- | ---: | ---: | ---: |
| Increase quantified validation concentrations by 50% | 737 | 100 | 86.10 |
| Correct reduced calibration doses from 65 to 80 mg | 568 | 100 | 78.60 |

The last column is a controlled rubric comparison with other fields correct, not an agent result. Calibration fits, residuals, pcVPC bands and decisions stayed fixed under the validation change. Training dose correction invalidated every residual and pcVPC row. A deliberately leaked validation-only fit lowers validation loss but fails its fit row. An isolated wrong fit still earns credit on other rows. No code provenance or plot interpretation claim follows from a numerical pass. The independent check passes through the same JSON boundary as submissions. The initial test accidentally passed NumPy scalars directly to a scorer that expects JSON types. Fixing the fixture required no tolerance or grading change.

## Checkpoint 5 · End-to-end controls and independent review

Run `python -m docs.coverage.reviews.174.controls` from the repository root. [Recorded scripts, source fingerprints, scores and group failures](controls.json) cover all three complete workflows. The leakage mutation uses validation data for the B split fit including its fit objective. It retains 94.95 overall, despite losing credit on fit, choice, residuals and bands. The constant-output mutation copies only the five new arrays. It passes baseline but fails both transfers. The joint diagnostic check in [catalog transfer](../../../calibration/catalog_transfer.md) distinguishes these failures while leaving the whole-task score intact. It is a numerical check and carries no claim about the behavior of any actual agent.

An independent premerge reviewer found one untested direction of missing support. The original panels include a missing late band. The complement, an entirely late calibration panel, must also suppress the split. Commit de01640 adds this guard and a specific test, with no change in the data or expected answers. The [original blind input hashes](blind/public.sha256) preserve the earlier wording at 41c76e2. Seven targeted tests include both missing-band directions and the joint check.

| Review on 2026-12-12 | Evidence | Decision |
| --- | --- | --- |
| Inputs and support | bfb4485, 41c76e2, de01640 | Verified for the published split, common replicate grid and at most one censored sample per subject |
| Calculation | 92c0029, separate blinded analyst | Agreement on published panels within specified tolerances |
| External applicability | Oral branch equivalence and profile review | Restricted to a synthetic diagnostic exercise with fixed shape. External qualification remains open |
| Scoring and replay | cce6c5e and linked controls | Verified for stated mutations. Require new candidate evidence before claims of discrimination |
