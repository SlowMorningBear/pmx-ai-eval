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
