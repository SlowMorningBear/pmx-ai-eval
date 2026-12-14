# Matched PopPK, QSP, and PBPK validation

The matched results below use the historical contract. The current [082 and 085 protocol](../coverage/reviews/qsp/README.md) adds two schedules per model, three evidence tables and a partial calibration loss replay. Re-run the current task before comparing scores.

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

## Matched results

Each configuration used a fresh session for each task in the same export
format. The three configurations were GPT-6 Luna at low effort, GPT-6.2 Sol
at medium effort, and GPT-6.2 Astra at high effort. The sessions shared a
host and received the same approximate time guidance. Authoring time and
token budgets were uncontrolled. The comparison measures the configurations
as a whole, with one session per task and configuration.

| Case | Low original | Medium original | High original | Completed revised-input replays on the original grader |
| --- | ---: | ---: | ---: | --- |
| PopPK | 0 | 0 | 85 | High 85 |
| QSP | 0 | 100 | 100 | Medium 100, high 100 |
| PBPK | 0 | 0 | 100 | High 100 after retrying the interrupted first replay |

The low PopPK submission failed schema validation, the low QSP submission
produced no JSON, and the low PBPK submission recorded its entry point
relative to the wrong directory. The medium PopPK and PBPK scripts imported
local modules that the original replay omitted. The high PopPK calculated
the fit and predictions correctly. It filled two optional count fields
with `2` where the contract requested null, which cost all 15 points for
its model scope group under the original exact rule.

The revised grader accepts explicitly declared Python or R helper files.
The PopPK scope check still requires the exact keys, dispositions, and
required counts. Rows with an incorrect value in a count field expected
to be null now lose their own credit. The evaluator tested these changes
by retaining the authored scripts byte for byte and changing only the
scoring revision and, where needed, the execution metadata.

| Evaluator-controlled replay | Original inputs | Revised inputs |
| --- | ---: | ---: |
| Medium PopPK with its existing helper declared | 100 | 100 |
| High PopPK with proportional null-field scoring | 99.75 | 99.75 |
| Medium PBPK with its existing helper declared | 100 | 100 |
| Low PBPK with its entry-point path corrected | 43.91 | 43.91 |

The low PBPK submission earned no model-scope, fit, or prediction credit
in either evaluator-controlled replay. Medium and high both preserved the
QSP and PBPK decisions when evidence changed. The remaining PopPK score
gap between medium and high reflects its two count fields. The evidence
supports a specific PBPK performance difference and leaves the overall
configuration ordering open. Both the original and evaluator-controlled
results are in the [per-run receipts](v3_modeled_validation_runs.json).

## Final replay on the revised grader

The [unchanged-submission receipt](v3_unchanged_submission_replays.json)
records a second grading of the same nine submissions on their original
case inputs. The authored scripts and execution metadata were preserved.
The high PopPK score rose from 85 to 99.75 under the revised count-field
rule. The other eight scores were unchanged. The medium PopPK and PBPK
submissions still scored zero with their original helper declarations.
Their evaluator-adjusted scores appear in the preceding table.

The [shipped-reference receipt](v3_final_reference_replays.csv) covers
every catalog task. All 200 references completed replay with rubric 3,
scored 100, and triggered zero hard gates. The 18 rows flagged in
`included_in_modeled_replay` also passed a separate modeled-only run.
Each of those 18 reports matched its full-catalog counterpart exactly.
The grader and task files correspond to commit `3cabeef`, also present
in the documentation-only commit `b5d43e5`.

To repeat the full reference check, run
`python -m harness.replay_references --require-rubric-3 --out results/all-references.json`.
For the modeled subset, add
`--selection docs/calibration/v3_modeled_validation_selection.json --include-modeled`
and choose a separate output file. This starts with the three matched cases
and adds all remaining modeled tasks. A fresh 200-case replay at the plan checkpoint reproduced the original report byte for byte. The [historical reference diagnostics](https://github.com/SlowMorningBear/pmx-ai-eval/blob/4114bcc9a9d6c0ce6ed2a47f27a835bb2307a91e/docs/calibration/v3_full_reference_report.json.gz) are distributed as gzip JSON. The uncompressed report SHA-256 was
`9794e3c9ddef9cfa6148ab05020e1d6ef9ddfc189e4c114e5725dec9b28d302c`.
The modeled-only report SHA-256 was
`e8c7a0de4c7adaee4f3fe621f6c8923829a833e517c6258813634e653a2bcfa6`.


### Phase 4 update

The [006 reference report](https://github.com/SlowMorningBear/pmx-ai-eval/blob/fd18c72598cfd15ea5a35717eaf744d4c1530448/docs/calibration/v3_full_reference_report.json.gz) contains the new 006 scoring groups. The 200-task run passed. The final 006 replay after the scoring review supersedes its earlier entry. The other 199 reports, including all 18 modeled cases, are unchanged. The compact receipt columns remain identical. Uncompressed SHA-256 is `936ab3d84677eb86d10edd95504cd3930f807b66ccfaf412891f0a83823312c8`. See the [review](../coverage/reviews/d1_tiera_006.md) before comparing candidate scores.

### Prospective trial update

The [D8 report](https://github.com/SlowMorningBear/pmx-ai-eval/blob/ccdd9216ad20ad43eb342036a0c008a273190d83/docs/calibration/v3_full_reference_report.json.gz) was regenerated across all 200 tasks with the shared stochastic scoring extension. Only 199 and 200 diagnostics changed relative to 006. The other 198 results, including all 18 modeled cases, matched exactly. All 200 references scored 100. The uncompressed SHA-256 is `1386c7d53c2ef538e45b01de314f9f80053525ac4420054161af4d71c847de76`. See [D8 comparison controls](../coverage/reviews/trials/README.md) and preserve older agent results on their original fingerprint.

### Day-14 landmark update

The [088 report](https://github.com/SlowMorningBear/pmx-ai-eval/blob/e18b7bff4098c7f18d7aa545313a199ec7e21ea7/docs/calibration/v3_full_reference_report.json.gz) includes the 088 longitudinal cohort. All 200 references passed a fresh execution. The other 199 diagnostics matched the D8 report exactly. Uncompressed SHA-256 is `c2e69f4d7d271e2d9a7c31da94b4698b3de1bf324d3ec431b2b55ac0c19c8bba`. The [independent review](../coverage/reviews/088/README.md) separates single-record corrections from leakage affecting both models.

### Individual residual model qualification

The [174 report](https://github.com/SlowMorningBear/pmx-ai-eval/blob/e9639edad8131f9a27789043785fdb7ec672685d/docs/calibration/v3_full_reference_report.json.gz) includes the separate 174 diagnostic panels. All 200 reference replays passed, with 199 results identical to the 088 report. Uncompressed SHA-256 is `9a6b2c98e77c2123c5ada4e38afa78eb1566d6f21a9580327ca7a0b8c862c586`. See [independent checks and scope](../coverage/reviews/174/README.md).

### Repeated oral population model

The [054 report](https://github.com/SlowMorningBear/pmx-ai-eval/blob/cee0f66bd4955a3b87b2f2619502cd3e791947ef/docs/calibration/v3_full_reference_report.json.gz) includes the repeated oral experiment in 054. All 200 references passed with 199 results unchanged from the 174 report. Replaying 054 after the source guard change reproduced its updated receipt exactly. Uncompressed SHA-256 is `500ba9b851c0d9a708d5a509b1365d4af92332ae4198adcbbd8856fe7234303f`. The [separate prospective evaluation](../coverage/reviews/054/README.md) uses a frozen forecast and withheld assays.

### IV and SC exposure and timed ADA

The [current report](v3_full_reference_report.json.gz) includes the new comparison in 151. All 200 references passed. Only 151 changed from the 054 report, with identical results after the adverse-panel guards. Uncompressed SHA-256 is `52d590c1c6f35017c2523339e583962e6ba5866cad9c7ea9d9eaa0f3a3e9e10f`. See the [individual checks](../coverage/reviews/151/README.md).
