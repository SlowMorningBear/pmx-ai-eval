# Rubric 3 evaluation and verification

The branch starts from `63b34c0` (v2.2.0-rc.2). The 200 task IDs and public split labels carry forward. The original study records and ledgers are preserved alongside the separately scoped modeled substudies. The
[upgrade inventory](v3_upgrade_inventory.csv) assigns 40 foundational,
64 standard, 72 advanced, and 24 challenge tasks. The proposed challenge
level and the data-quality tier describe different properties. The inventory
records the intended capability upgrades. The active public contract and
schema specify the graded evidence in each task. Some task-specific ideas
in the inventory remain candidates for further development.

## Calibration tasks

Each domain has one calibration task at each data quality tier A, B, and C.
The [calibration matrix](v3_calibration_matrix.json) records all 24 cases and
their matching features. D1, D2, D7, and D8 have design archetype differences
across tiers. The table lists each domain's Tier C example.

| Domain | Tier C example | New evidence |
| --- | --- | --- |
| D1 | `d1_tierc_026` | Endpoint eligibility, subject-period NCA outputs, and terminal fits |
| D2 | `d2_tierc_056` | Complete-case exposure regression cohort |
| D3 | `d3_tierc_086` | PD baseline and lag cohort, with scope-checked response metrics |
| D4 | `d4_tierc_107` | Raw strata and exposure-comparison eligibility |
| D5 | `d5_tierc_131` | Subject pairs, period exposure, and 90% crossover intervals |
| D6 | `d6_tierc_158` | Baseline and post-baseline ADA cohort membership |
| D7 | `d7_tierc_176` | Actual-dose cohort, holdout-bin predictions, and signed residual interpretation |
| D8 | `d8_tierc_197` | Subject-level membership in each directly observed scenario |

Rubric 3 requires replay. The five components are execution (15), data QC (25),
analysis population (20), calculation (25), and diagnostics (15). The public
instructions and schemas describe the required artifacts. Score reports give
each group's assessment, limited examples of row disagreements, and any
population dependency. A failed dependency leaves that group's weight in the
denominator and preserves credit for independent checks. Numeric tolerances
and row keys are task-specific. Reordering keyed rows preserves the replay
result. A cleanly reproduced partial evidence submission receives credit for
the groups it completes. Each omitted group receives zero credit. The schema
describes the complete output and the grader validates the shape of each
submitted table. Reference scores and agent scores should be reported separately.

The [baseline QC revision](../coverage/reviews/submitted_qc/README.md) applies the existing QC checks to the delivered and regenerated records. It uses the lower of the two scores. Keep earlier pilot results tied to their archived grader.

```bash
pmx-eval init-workspace d7_tierc_176 --out ./workspaces/v3-d7
# Run your agent in ./workspaces/v3-d7 using the supplied prompt.md.
pmx-eval grade d7_tierc_176 --workspace ./workspaces/v3-d7 --execute-script --rubric 3
python -m harness.replay_references --selection docs/calibration/v3_calibration_matrix.json --include-modeled --require-rubric-3 --out ./reports/calibration-and-models.json --jobs 2
python -m harness.replay_references --require-rubric-3 --out ./reports/release.json --jobs 2
python -m synthetic_factory.verify_release --release-root . --out ./reports/independent.csv --jobs 2
```

Use `--rubric 3` for the evidence contract. Rubric 2 remains available for legacy callers. Use the base commit to reproduce the prior
task prompts and results. For agent comparison, use the same task IDs,
benchmark fingerprint, rubric version, budgets, tool settings, and run
environment. `pmx-eval run-suite` accepts repeated `--task` options across
public split labels. Its score manifest records the selected rubric version.

The 22 public D7 plans make the actual-dose rule explicit. Each subject-period
must match the diagnostic dose in the administration ledger before the model
split is assigned. The unrestricted BLQ calculation, sample dispositions, and
operational summaries follow their own published populations.


### External CLI batch

Export the 24 public tasks once per agent configuration. Use one clean agent
session per task, starting in that task's directory. Save the analysis and
the two JSON outputs there. Point each agent at its own task inputs and keep
the benchmark checkout outside agent access.

```bash
python -m harness.manual_suite prepare --selection docs/calibration/v3_calibration_matrix.json \
  --out ./results/devin-flash --agent devin --revision swe-2-flash
# Run Devin in each exported task directory.
python -m harness.manual_suite grade --out ./results/devin-flash --execute-script
```

Use `--selection catalog.json` with a fresh output directory for the full
200-task batch. Report each configuration against the manifest for that run.

The results directory contains `run_manifest.json`, per-task
`diagnostics.json` files, and `eval_summary.json`. The batch grader checks
the checkout fingerprint before replay. Keep one results directory per
configuration to compare paired runs. The summary counts missing submissions
and submissions that could not replay. It also reports the mean score among
completed replays alongside the mean over all assigned cases.

## Exploratory agent runs

Three internal configurations ran the same two Tier C case exports from the earlier pilot. The
following results are exploratory. The agents shared a host, and the D7
low-effort run resumed after interruption.

| Task | Low | Medium | High |
| --- | ---: | ---: | ---: |
| `d1_tierc_026` | 83.85 | 100.00 | 100.00 |
| `d7_tierc_176` | 91.46 | 100.00 | 100.00 |

For D1, the low-effort implementation used the preceding segment to
approximate fixed-window concentrations. Its cohort flags matched, but
26 subject-level fixed-window AUCs failed. For D7, it fit with ordinary
least squares and calculated the soft-L1 objective afterward. Its
population and direction of bias matched, but the required refitted
predictions and residuals had discrepancies. See the
[exploratory score evidence](v3_exploratory_results.json). Run the
full calibration matrix before making a cross-agent ranking.

### Frozen 24-case batch

A subsequent matched batch used the `be65efd` snapshot. The medium and
high configurations each submitted and replayed 24 cases with full scores.
The low configuration submitted three cases. Its Tier A submission replayed
at full score, while Tier B and C lacked the required tail-review field.
The other 21 cases had no submission. These results show a completion and
output-coverage gap. The completed items in this snapshot show a score ceiling.
The [per-task batch record](v3_batch_calibration.json) preserves both outcomes.

### Low-configuration supplement

Four smaller domain sessions submitted all 23 cases without a successful
low-configuration replay in the original batch. This supplement used the
same frozen study inputs and rubric. Its first grading attempts yielded 10
completed replays, with a median score of 76.25 and a range of 49.38 to
100. Six submissions used absolute script paths in the JSON metadata. Five
scripts tried to use the original batch directory. Two replays reached the
120-second limit.

Both timed-out D6 submissions completed when replayed one at a time under
the same limit. In a separate control, correcting just the metadata path
allowed all six D7 and D8 submissions to replay, with scores between
63.96 and 85.00. Confining batch input and output to the current case also
allowed both D1 and all three D2 submissions to replay. The three D2
controls required serial evaluation to finish within the replay limit.
The evaluator made these narrow corrections on copies. All 23 now have
replay results across the original and control attempts. Two control runs
still had submitted claims that disagreed with their replayed calculations.
The [supplementary record](v3_low_supplement.json) preserves the first
grading attempts and control results.

The D5 case `d5_tierc_131` illustrates a scientific error in a submission
that replayed. The script used nominal time and included 23 pairs. For
subject `PMX-D5-TIERC-131-0003`, the nominal 24 h sample in period 2 was
collected at 22.970 h. Subsequent samples were BLQ. The protocol uses recorded
time and requires quantified coverage through 24 h, so this pair is
ineligible and the reference includes 22 pairs.

The supplement measures performance under four smaller sessions. Treat the
original 24-case scores and the evaluator-assisted controls as distinct
experiments when comparing configurations.

### Modeled task checks

The [matched model validation](modeled_validation.md) follows the same
PopPK, QSP, and PBPK cases across three agent configurations. It includes
a controlled source revision for each model and records delivery, replay,
and model evidence separately.

The QSP challenge `d3_tiera_070` scored 61.99, 100, and 100 for the low,
medium, and high configurations. The low configuration missed the observed
exposure calculation and could not complete the QSP fit. On the PopPK
challenge `d2_tierc_052`, the medium and high configurations both scored 100,
including the two clock scenarios and their holdout outputs. Both configurations
also scored 100 on the PBPK challenge `d7_tierc_180`. They completed the
supported calibration and prediction and identified the missing meal time
for the other scenario. These exploratory cases show a low-to-higher
capability difference and a ceiling between the two higher configurations. Record the task snapshot when interpreting the
[per-case evidence](v3_model_agent_runs.json).

### Oral and IV identifiability pilot

The [oral and IV evidence challenge](route_bridge_pilot.md) tests which
PK parameters and dose-time predictions survive alternative explanations
of the same observed data. The low configuration missed an estimable
apparent clearance in the sparse case. The medium and high configurations
both scored 100 on the two original cases. Their scripts also passed both
input transfers. These two cases are outside the 200-task catalog and retain
a ceiling between the two higher configurations.

### Combined fit, diagnostic and prediction pilot

Four [model selection studies](model_selection_pilot.md) join record
reconciliation, competing clinical IV or biomarker models, diagnostic
residual tables, and predictions for a new regimen. Independent
recalculations supported the four references. Each higher configuration
scored 100 on all four studies and both preselected fresh repeats. The low
configuration scored 100 on one studied case and 85 on the other because it
omitted training diagnostics. The pilot sits outside the catalog and the
medium-to-high ceiling remains.

### Open-method clinical interaction dossier

The [interaction dossier](interaction_dossier.md) leaves the model and
uncertainty method to the candidate. It evaluates source decisions,
observationally equivalent explanations, and intervals on independent
new-participant outcomes. An alternate NCA and mixed-effects implementation
passed the same rubric. The lower configuration missed predictions
enabled by a qualified bridge and made unstable predictions in a second
study. Each higher configuration scored 100 in both studies and the
designated repeat. Paired continuous forecast loss also gave no consistent
ordering. The dossier remains outside the 200-task catalog.

### Controlled source changes

The [transfer evaluator](pilot_transfer.md) packages a frozen baseline and
revised input bundle. It replays the same submission on both and checks
forecast scope, calibration uncertainty and incomplete crossover evidence.
Both medium scripts and one high script stopped when a whole interaction
profile became unusable. The other high script replayed and earned 100 on
the numerical rubric, and a clinical code audit found that it used 24
instead of 20 in the paired standard-error denominator. An independent
NCA and mixed-effects analysis handled the missing period records and
passed. Transfer evidence complements the original case scores.

## Scientific challenge revision

The [36-task revision](v3_scientific_revision.json) adds graded evidence in
all eight domains. It preserves the delivered clinical data, assignment
and adjudication records, and prespecified primary metrics. The grading
follows the public per-task plans. All 24 challenge tasks now include
either a graded model substudy or a challenge-specific clinical audit.

| Domain | Revised evidence | Result from the delivered data |
| --- | --- | --- |
| D1 | Clock-order alternative with sample-row trace. Alternative terminal fits in a sustained-release study. | `020` changes one secondary-peak classification and spans up to 986 h·ng/mL in AUC0–24. In `024`, 12 profiles qualify for extrapolation with the last three samples and 10 with the last four. |
| D2 | Dose and covariate support for alternative exposure regressions. | `043` has one prescribed dose. Sparse actual-dose deviations do not support a separate dose slope. Neither weight cell with CrCl below 30 mL/min reaches 10 evaluable subjects in `060`. |
| D3 | Clock, tied extrema, common visit schedule, and adjacent-sample timing brackets. | `064` has pooled median sampled lag of 7 h on the full visit grid and 5 h on the common grid. Nineteen of 120 profiles lack an interior bracket. |
| D4 | Bounds on exposure ratios under explicit missing-AUC scenarios. | The mild-to-normal range in `110` crosses a ratio of 1, approximately 0.98–1.12. The task supplies no clinical target for a dose decision. |
| D5 | Finite pairs by sequence, pooled residual variance, log standard errors, 90% intervals, and two challenge cases with alternative pair sets. | In `128`, 24 of 29 randomized subjects contribute observed pairs. The smallest sensitivity set has 22. In `132`, the corresponding counts are 23 of 29 and 20. Both are exposure-ratio studies. |
| D6 | Subject-level baseline and exact-visit ADA status, with missingness bounds by cohort and assigned arm. | At the final visit in `154` randomized ARM_1, 22 of 230 baseline-negative subjects are observed positive and 18 lack a usable visit record. The bounds are 9.6–17.4%. |
| D7 | Fixed-Km grid, multistart fit and held-out predictions. | `178` has similar training loss and holdout RMSE across the fixed grid, with conditional Vmax from 8.85 to 25.07 mg/h. The single-dose data support that sensitivity comparison. |
| D8 | Joint missing-AUC and target scenarios, with explicit direct-dose support. | `199` selects 360 mg in the observed scenario and no dose in the pessimistic scenario. `200` keeps the unobserved 150 mg scenario's bounds null. |

Individual crossover intervals were cross-checked with fixed-subject least
squares, the D7 results with an independent ODE solve, and selected NCA
calculations with the source rows and separate trapezoid and regression
implementations. The scenario ranges express the declared synthetic exercise
assumptions. They support descriptive inference about these inputs.

The initial revision passed 200 clean reference replays and 116 unit
and audit tests. Three fresh `gpt-6.2-sol` sessions with low, medium, and
high reasoning effort each scored 100 across all five components on
`d5_tierc_128`. They received the same exported inputs in separate
workspaces. This one-task result leaves the configuration ranking open.

The [catalog transfer check](catalog_transfer.md) adds four crossover
source revisions and a structural PK holdout revision. It replays a single
submission on the original and each revised input set. Every observed low,
medium and high submission for `128` and `178` stayed at 100 through its
revisions. The D5 audit detected a controlled reuse of randomized
denominators. The D7 reference confirmed the expected holdout residual
change under new validation concentrations. Wider matched runs and repeated
sessions are needed to assess performance differences across configurations.

## Modeled substudies

Eighteen task bundles include a separately scoped model analysis, with its own
`docs/model_plan.json` and source tables under `data/model/`. These are
runnable from the agent export and scored as part of rubric 3. The original
clinical endpoint analysis remains part of the same task. The screening
outputs and the model outputs describe their respective source populations.

| Domain | Families | New evidence |
| --- | --- | --- |
| D2 | One-compartment covariate PopPK and two-compartment absorption-lag PopPK | Subject-marginal likelihood, censored assay handling, parameter uncertainty, new-subject predictions, and clock sensitivity |
| D3 | Biomarker feedback and fictional heterogeneous tumor response | Multi-schedule calibration, held-back time points and schedules, and conditional finite-grid parameter support |
| D7 | Hepatic enzyme induction and enterohepatic recirculation | Conserved amounts, repeat regimens, physiological sensitivity, and support for held-out simulations |

Each family has A/B/C source variants. The PBPK tasks include cases where
training remains supported while a missing holdout input blocks certification
of that projection. The QSP Tier C examples report parameter support reaching
a profile-grid boundary. The modeled records are synthetic. Their numerics
test the declared model, applicable input evidence, and prediction workflow.

The two D2 calibration cases `d2_tierb_046` and `d2_tierc_056` now include
modeled substudies. Results from the earlier 24-case snapshot identify that
snapshot and require a new task fingerprint for comparison with the expanded
case contracts.

### Release checks

- `python -m unittest discover -s tests -v` checks clinical endpoints, schemas, and model methods.
- The full reference check requires rubric 3 clean replay for every task, including all model evidence.
  It compares fresh reference answers with the frozen rubric and its task tolerances.
  Agent grading additionally checks submitted claims against the fresh replay.
- The regular CI check runs 73 references across the calibration matrix,
  modeled tasks, and scientific challenge revision.
- The historical `synthetic_factory.build_release` reconstructs the v2 study data. Use `synthetic_factory.rubric_release` to stage clinical contract migrations or modeled substudies from a corpus checkout. Each staging build recomputes its references from the public inputs and tests them before installation.

### Separate model development fixtures

The earlier six model prototypes remain available as lightweight fixtures for
testing a model agent independently from the 200-task suite.

```bash
python -m synthetic_factory.model_pilot_bundles ./results/model-trial
```

Give each agent one directory under `public/` in a fresh session. Keep
`grader/` with the evaluator. Each manifest records clean replay requirements,
keyed reference checks, and provisional numerical tolerances.
