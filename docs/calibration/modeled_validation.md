# Matched PopPK, QSP, and PBPK validation

The [fixed selection](v3_modeled_validation_selection.json) covers three
challenge tasks and three different modeling decisions. Each case was
selected before authoring. It has a revised input bundle that reuses the
submission with the original analysis plan.

| Case | Original analysis | Revised source information | Expected response |
| --- | --- | --- | --- |
| `d2_tierc_056` | Covariate PopPK with subject-marginal likelihood and two clock scenarios | Scale 64 eligible quantified holdout concentrations by 1.30 | Keep training fits, sample predictions and BLQ probabilities. Recalculate 24 validation likelihood and log RMSE summaries. |
| `d3_tierc_082` | Fictional biomarker feedback QSP with a finite profile grid | Mark five downstream calibration samples as not collected | The downstream endpoint has one distinct positive quantified time. Report insufficient calibration and retain all 22 prediction rows with null estimates and ranges. |
| `d7_tierc_179` | Hepatic-induction PBPK with conditional physiology and assay uncertainty | Receive the missing liver partition ratio of 1.90 for `HOLDOUT_02` | Preserve the calibration and first holdout fit outputs. Forecast all 21 times for `HOLDOUT_02` and check the amount ledger and intervals. |

All three revised reference scripts scored 100. Independent checks
recomputed the PopPK mean of subject-level log RMSE, counted quantified
QSP calibration times from the source ledger, and reconciled the PBPK
amount states and cumulative administered doses over the new forecast grid.

## Reproduce the case selection

```bash
python -m harness.manual_suite prepare \
  --selection docs/calibration/v3_modeled_validation_selection.json \
  --out ./results/modeled-agent --agent YOUR_AGENT --revision YOUR_REVISION
# Run one fresh agent session per exported case, then replay its submission.
python -m harness.manual_suite grade --out ./results/modeled-agent --execute-script
python -m harness.catalog_transfer prepare --task d2_tierc_056 --out ./results/poppk-transfer
python -m harness.catalog_transfer grade --bundle ./results/poppk-transfer \
  --submission ./results/modeled-agent/d2_tierc_056 \
  --out ./results/poppk-transfer-report.json --execute-script
```

The Pi runner accepts the same selection file. The evaluator can use the
other task IDs in the transfer commands. Give authoring agents their public
case files and retain the revised input bundles with the evaluator.
