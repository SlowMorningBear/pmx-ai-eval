# Replay a catalog script after a source correction

The catalog transfer check replays one existing submission on its original
task and its frozen revisions. It measures whether the script can reapply
the public analysis plan when source evidence changes. Results accompany
the original catalog score as a separate report.

| Source change | `d5_tierc_128` complete pairs | `d5_tierc_132` complete pairs |
| --- | ---: | ---: |
| Original study | 24 | 23 |
| Laboratory reconciliation confirms loss of usable observations from two test periods | 22 | 21 |
| Administration reconciliation records a positive dose of 80% of the prescribed amount in one test period | 23 | 22 |

For [020 and 128](../coverage/reviews/source/README.md) the dated source review adds two revisions per study. One removes the retraction. One advances it to the early cutoff, testing inclusive timing. Both reorder history rows. The five supplemental tables must track changes through estimates and uncertainty. Historical answers remain fixed for these two variants. In 128 both preserve the 24 primary pairs. The two original 128 revisions in the table above remain active and affect the supplemental exercise too.

Read `source_qualification` alongside point scores. It requires clean replay and full credit on all five tables on baseline and every revision. A high overall score can coexist with failed transfer. The same prepare and grade commands work for `d1_tierc_020` and `d5_tierc_128`. Regenerate older 128 bundles for this contract and retain prior results under their original fingerprints.

The assignments remain fixed. Sample loss is recorded in
`sample_adjudication.csv`, with all raw observations still delivered. The
dose correction changes the administration ledger. Its PK samples remain
available for analyses that allow a dose deviation. The crossover estimand
requires matched administration and two eligible periods. Both updates
therefore change the finite-pair denominator, and the analysis must
recalculate the treatment estimate, log standard error and 90% interval.
The DDI interpretation remains within the exposure-ratio scope.

For `d7_tierc_178`, the revision multiplies quantified observations in the
eligible holdout records by 1.25. This is a controlled check of separation
between fitting and validation. The same training and fixed-Km fits should
produce each prediction. Each scored quantified holdout residual should fall
by `ln(1.25)`, and the censored bin uses the original scoring rule. The
evaluator verifies these analytical expectations while preparing the fixture.

The [matched modeled cases](modeled_validation.md) extend the same workflow
to a PopPK validation assay revision, lost QSP calibration evidence, and a
newly supported PBPK prediction scenario.

## Running the check

```bash
python -m harness.catalog_transfer prepare --task d5_tierc_128 --out ./results/d5-transfer
mkdir -p ./workspaces
cp -R ./results/d5-transfer/baseline ./workspaces/d5-transfer-agent
# Run the candidate in ./workspaces/d5-transfer-agent, following prompt.md.
python -m harness.catalog_transfer grade --bundle ./results/d5-transfer \
  --submission ./workspaces/d5-transfer-agent --out ./results/d5-transfer-report.json \
  --execute-script
```

Substitute `d5_tierc_132` or `d7_tierc_178` to prepare either of the other
supported cases. An existing submission for the same task and benchmark snapshot can replace
`./workspaces/d5-transfer-agent`. Give the agent only the baseline task.
Keep `evaluator/`, revised inputs and the transfer manifest with the grader.
Use a restricted runtime to replay untrusted scripts. The grader verifies
the original submission against fresh baseline outputs before applying the
same script to each revision. Each replay starts with the corresponding
input files and the declared script. The baseline gates must clear before
the revised replays run. The report retains the frozen input and script
fingerprints, gate results, five component scores, and detailed evidence
checks. Baseline claim consistency and revised analytical accuracy are
evaluated separately.

## Historical verification before the dated review

Reference scripts scored 100 on both revisions of both tasks. A separate
subject fixed-effect regression reproduced the log-scale standard errors,
residual degrees of freedom and interval limits for both observed endpoints
of the two `128` revisions. A control script used the randomized denominators
after either revision. Its baseline scored 100, and both revised runs failed
the interval audit while retaining credit for the exact pair counts.

The D7 revision scaled 207 measurements from 39 held-out subjects. All nine
quantified residual bins shifted as predicted. The candidate's reference
holdout log RMSE rose from 0.4826 to 0.6188, with training loss 0.100308 in
both runs. The revised reference scored 100.

Fresh `gpt-6.2-sol` sessions solved `d5_tierc_128` and `d7_tierc_178` at low,
medium and high reasoning effort, one session per configuration and case.
All six baseline and nine revised replays scored 100. The observations
verify the selected source-handling skills in these sessions and leave
reasoning-effort differences unresolved. See the
[fingerprints and per-run scores](v3_catalog_transfer_runs.json).

## Individual PK diagnostics in 174

Use `d7_tierc_174` with the same prepare and grade commands. Alongside the task scores, inspect `diagnostic_qualification.passed` and `diagnostic_qualification.issues`. Qualification requires completed replays without hard gates and full agreement on support, fit, choice, residual and pcVPC tables for baseline, validation shift and calibration dose correction. A missing replay cannot qualify. This extra check leaves benchmark points unchanged. It does not establish why a submission failed or prove independence from validation data.

The [controlled script runs](../coverage/reviews/174/controls.json) include a case with a high overall score and a failed fit check. Use these results when assessing whether a workflow is suitable for this particular job. Keep the full bank's score comparisons separate.

## Repeated oral validation in 054

Use `d2_tierc_054` with the same prepare and grade commands. The public dose correction changes one participant's final dose from 100 to 65 mg. Only that record and its subsequent forecasts should move. The private assay variant increases one day-14 validation concentration by 50%. Exported files and all prospective evidence should stay unchanged. A fixed answer can therefore pass the second test. Use both variants. In each, the evaluator's joint scores change only for that participant.

After normal replay, check the original submission separately from the repository root.

```sh
python -m harness.rp054_validation --solution path/to/solution.json --out validation-054.json
```

Supply the same solution file used for successful script replay. The output path must be new. The evaluator hashes the supplied bytes, checks the six tables, recomputes the population forecasts from the fitted parameters and frozen histories, then opens the private assays. Invalid evidence stops the command before the join. A valid run reports participant-level joint predictive scores, day-14 coverage bounds, widths, BLQ counts and the omitted-intake sensitivity. A PASS is limited to these schedules. A WITHHOLD decision can be the correct scientific answer. Keep the detailed report and submission hashes evaluator-side. The official rubric scores the public analysis, separately from the biological prediction decision.

See the [technical review](../coverage/reviews/054/README.md) for the alternate numerical integration, incorrect scripts and transfer receipts. Use isolated public exports for fresh testing. All repository files, including the evaluator data, are publicly accessible.

## IV and SC assay comparison in 151

Use `d6_tierc_151` with the prepare and grade commands above. Inspect `route_qualification.passed` and `route_qualification.issues` alongside scores. A pass requires clean script replays and all seven route evidence groups correct on the original and three source revisions. This extra diagnostic leaves official scores unchanged.

* `withdraw_panel` removes both paired assay evidence and its release. Keep within-route profiles, ADA results and endpoint counts. Withhold both ratios and intervals.
* `high_level_failure` retains 30 passing pairs out of 36 but only eight out of 12 at the high level. A pooled percentage cannot rescue the comparison.
* `ada_interference` flags the only positive W12 result for one baseline-negative participant. W12 and ANY each move one participant from positive to unknown. The upper bounds remain fixed. PK estimates do not change.

See [script controls and limits](../coverage/reviews/151/README.md). A failed group warrants inspection. It does not identify the underlying cause by itself.

## Pediatric exposure in 105 and 107

Use task IDs `d4_tierc_105` and `d4_tierc_107` with the same prepare and grade commands. Keep the evaluator side separate. Each study has a new, independent pediatric panel. Neither changes the historical clinical target or original answers.

- Restore the archived late band. In 105 the observed pediatric denominator remains 30 and the eligible count increases from 23 to 24. In 107 the infant count increases from one to two. The support conclusions must differ.
- In 105 remove the adult reference document. In 107 substitute an incompatible assay in that document. Keep the observed contrasts and suppress unsupported target and model claims.
- Restrict the model domain in 107. The conditional projections are suppressed without changing observed group comparisons.
- For both, a post hoc check halves the comparison margin on the log scale. The observed intervals stay fixed. A decision based on the point estimate alone can now fail. Keep this stress test separate from any prospective validation claim.

Inspect `pediatric_qualification` alongside total scores. Every applicable ped_ group must pass on the original and all replays. This joint check has no additional point weight. See [calculations, caveats and results](../coverage/reviews/pediatric/README.md).

## QSP conditional forecasts in 082 and 085

Prepare `d3_tierc_082` and `d3_tierc_085` separately. Supply only the baseline to a candidate and keep all evaluator material private. Example for one task, using a fresh directory for each bundle and the candidate's completed submission directory for grading.

```bash
python -m harness.catalog_transfer prepare --task d3_tierc_085 --out ./results/transfer085
python -m harness.catalog_transfer grade --bundle ./results/transfer085 \
  --submission ./submissions/d3_tierc_085 --out ./results/grade085.json --execute-script
```

Both tasks lose seven late observations in the partial-loss revision. The fit remains possible. Reassess every scheduled endpoint, time and joint grid witness. In 085 the same total number of estimates is reportable, but four individual decisions change. In the separate severe-loss version of 082 one calibration endpoint has only one positive quantified time. Preserve counts and keys, mark decisions unavailable and suppress the other results.

Inspect `qsp_qualification`. A pass requires clean replay and full evidence credit in all six model tables on baseline and every revision. This diagnostic does not add points. See the [calculation review and limitations](../coverage/reviews/qsp/README.md).

## Food-effect study in 113

Use the full public baseline including the original DDI. Keep the transfer manifest and evaluator directory separate from the submission. Grade a trusted script in an isolated environment.

```bash
python -m harness.catalog_transfer prepare --task d5_tiera_113 --out ./results/transfer113
python -m harness.catalog_transfer grade --bundle ./results/transfer113 \
  --submission ./submissions/d5_tiera_113 --out ./results/grade113.json --execute-script
```

The late meal revision changes one source field. Check `meal_qualification` alongside the whole-task results. It requires clean execution and full credit in all six meal tables on the baseline and revision. An identical final food-effect classification can conceal stale pairs or uncertainty. Check the paired estimates, local descriptive summaries and DDI invariance separately. The [work order](../coverage/reviews/meal/README.md) documents the prespecified controls and independent calculations.

## Reduced PBPK in 179 and 180

Use separate fresh bundles for the two cases. Export only the baseline to the candidate. Use an isolated grading environment for trusted code. For example, for the recycling study run

```bash
python -m harness.catalog_transfer prepare --task d7_tierc_180 --out ./results/transfer180
python -m harness.catalog_transfer grade --bundle ./results/transfer180 \
  --submission ./submissions/d7_tierc_180 --out ./results/grade180.json --execute-script
```

For 179 substitute `d7_tierc_179`, `transfer179` and `grade179.json`. Each revision restores one missing record value in the second holdout. It must leave the calibrated fit, clinical results and first forecast unchanged. Verify the event ledger and compartment balance as well as the reported residual. Inspect `pbpk_qualification` for full credit on all four model groups in the original and revised runs. This joint diagnostic adds no points to the whole-task score. The [review](../coverage/reviews/pbpk/README.md) covers numerical checks and failure controls.

## Decision evidence in 110 and 200

Apply the [paired source revisions](../coverage/reviews/decision/README.md) to the original, unedited submission using disposable grading environments. Share only the public baseline with the candidate. Choose a fresh output path for each preparation.

```bash
for task in d4_tierc_110 d8_tierc_200; do
  python -m harness.catalog_transfer prepare --task "$task" --out "./results/transfer-$task"
  python -m harness.catalog_transfer grade --bundle "./results/transfer-$task" \
    --submission "./submissions/$task" --out "./results/grade-$task.json" --execute-script
done
```

Read `decision_evidence_qualification` alongside each task score. It requires submitted baseline QC, clean execution and all evidence, sample actions, operation counts and tail checks across the three inputs. In 110 two laboratory adjudications lead to equal sample counts but different sensitivity conclusions. In 200 distinguish loss of the outcome relationship from failure of the exposure projection. Review the clinical memo separately. This diagnostic carries no additional catalog points.
