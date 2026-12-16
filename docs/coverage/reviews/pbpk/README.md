# Qualification of reduced PBPK models in 179 and 180

[Work order and scoring defect](protocol.md) · [Original control](control_before.json) · [Numerical comparison](review.json)

## Source review

The original 179 induction study has 13 accepted calibration assays. The 180 recycling study has nine. All primary inputs and the first holdout are usable. Both second holdouts lack an essential input. The source revisions are hypothetical results supplied to an evaluator. The 179 revision retains the existing liver partition correction of 1.90. The 180 revision supplies 16.25 h for the second meal in the second holdout. These values are exercise inputs. They have no role in fitting the model.

An independent analyst worked from the public plans and CSV files for the initial fit and the first holdout. The two corrective inputs were supplied for a second calculation after that result was sealed. This was directory separation by instruction on a shared machine. The analyst did not receive reference values. The additional event table uses the resulting independent code, with a second integrator for checking state interpolation.

## Numerical results and interpretation

| Model | Baseline fit from independent code | Calibration log RMSE | Grid rows for two holdouts | Accepted holdout events |
| --- | --- | ---: | ---: | ---: |
| 179 induction | CL 5.7300 L/h, Emax 5.1562, turnover 0.02633/h | 0.05725 | 42 | 10 |
| 180 recycling | CL 15.5065 L/h, biliary fraction 0.67440 | 0.06468 | 44 | 12 |

[179 ensemble](independent/ensemble_179.json) and [180 ensemble](independent/ensemble_180.json) include 18 total conditional fits across the flow and partition grids. The largest absolute mass residual across all reported training and evaluation times was below 1.2e-11 mg. Independent implementations share SciPy least squares and the LSODA and matrix exponential algorithms. The independent induction calculation uses tighter tolerances. DOP853 checks nominal state interpolation for calibration and both holdouts. A first adaptive run differed by 0.00000416 mg in blood at 6.7 h on 180, above the 0.000001 cross-check limit. Bounding integration steps to 0.025 h and tightening tolerances reduced the maximum absolute discrepancy across every nominal state and time in both studies below 5e-10 without relaxing acceptance.

Both supplied models are reduced, synthetic exercises. The assay quantiles are conditional on the declared nine scenarios. The hepatic range is a sensitivity envelope. Neither estimates individual variability or qualifies a population for clinical dosing.

## Reproduction

From the repository root with the package installed, run the following in a disposable checkout to regenerate the independent numerical records. These files are evaluator evidence.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
review=docs/coverage/reviews/pbpk
python "$review/independent/nominal.py"
python "$review/independent/ensemble.py"
python "$review/review.py"
python "$review/control.py"
```

## Scoring and event evidence

The [same control after revision](control_after.json) receives zero prediction group credit on each case. A percentage tolerance alone allowed a reported zero residual beside a nonzero deficit. The revised rule sums dose-adjusted mass with compensated summation. It tests the sum, reported residual, difference between them and cumulative dose. The historical per-field comparisons still apply. The upper mass bound is cumulative dose plus the allowed residual. Bile counts only in recycling. Neither integrated exposure nor the induction enzyme state is a drug amount.

An independent reviewer found that duplicate keys could skip the physical check and that ordinary subtraction at exactly 0.0002 mg could reject a valid answer. Prediction keys now have to be complete and unique. The two calculated comparisons allow four units in the last place of the dose for roundoff. The submitted residual must meet the unchanged 0.0002 mg limit directly. Tests exercise the exact limit, just above it, duplicated, missing and extra rows, six-decimal solutions and false doses. These checks apply only to the two versioned tier C PBPK prediction tables.

The design was extended after a diagnostic substitution of 16 for 16.25 elapsed hours on the second meal. Only one of 44 prediction rows fell outside the former numerical tolerances. A separate event table now checks exact clocks and amounts transferred, including meals between forecast grid times. The independent computation supplies ten events for 179 and twelve for 180 after source restoration. Maximum absolute event differences were below 0.000005 mg in liver amount and 0.000116 mg in meal transfers. All accepted actual timestamps agreed. The first holdout and fitted parameters remain invariant. The new tests preserve null dispositions for the original unsupported forecast.

The physical check does not detect every possible wrong program. Compensating errors can conserve total mass. A missing or wrong event, an inconsistent amount or a failed holdout fit appears in the separate joint qualification even when the parent clinical workflow earns substantial credit. The 180 actual time correction is a synthetic scenario, distinct from the food crossover in 113.

## Whole-task attempts and reproducibility

Two separate low-effort sessions from the same model family each received one public export, with instructions to use only that directory. This was a shared host with directory restrictions by instruction. The scripts were collected before revealing the restored value. The final public wording clarified key completeness and the upper mass bound during the pilot. Data and required output schemas were unchanged. These are retrospective checks of the unedited submissions with the final grader, outside the matched package experiment.

| Case | Baseline | Replayed source revision | Score on revision | Joint qualification |
| --- | ---: | --- | ---: | --- |
| 179 | 100 | Liver partition supplied | 100 | Pass |
| 180 | 100 | Second meal time supplied | 100 | Pass |

Each attempt passed all 11 evidence groups in both states. Reference scripts also passed both states. This leaves a ceiling concern even at low effort. The deliberate failures above demonstrate specific scoring sensitivity. They give no estimate of the frequency of those mistakes in independent agents.

The [receipts](trial/results.json) include script hashes and group outcomes. After reviewing the archived programs, reproduce in a disposable environment with project dependencies from the repository root. Compare scores, qualifications and group outcomes. Fingerprints can change with a grader revision.

```bash
python -m docs.coverage.reviews.pbpk.trial.check > /tmp/pbpk-attempts.json
```
