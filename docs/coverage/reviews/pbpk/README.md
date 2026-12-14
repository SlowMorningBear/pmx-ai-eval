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
