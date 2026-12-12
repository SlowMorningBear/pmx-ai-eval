# 054 · Repeat-dose population PK work order

Parent e9639ed, d2_tierc_054, D2, Tier C, hard. Baseline bundle `5d4096c862910c2695349b3946ed292a2bc81d89d33d2fbfb469cf1987144bea`. Preserve job 03.screen. Commission a separate job 03.fit under the [PopPK brief](../../study_briefs.md).

## Source and historical answer check · 2026-12-12

Run `python docs/coverage/reviews/054/support.py` from the repository root. The [source audit](support.json) joins 13,600 unique subject-period assignments and administrations. The source extract has 13,420 dosing events and 94,180 observation rows. Twelve participants appear in the extract only in period 1. The missing 180 later occasions do not establish missed doses. The dosing ledger has 67 reductions. Treatment disagreements affect 448 observations. Four confirmed sample exclusions are applied after counting discrepancies.

The first period contains 68 rich and 782 sparse participants. All 850 have a positive quantified postdose concentration. Four positive predoses are retained under the D2 plan. The oral BE rule does not apply. Only 794 subjects support 24-hour AUC, including 786 at prescribed dose. The adjusted log renal coefficient is −0.290913 and geometric mean AUC per mg is 116.495745 h·ng/mL/mg.

A second analyst with only public task materials saved [independent calculations](blind/screen.py), [850 keyed records](blind/screen.json) and [digests](blind/SHA256SUMS). Reproduce the analyst's original relative paths in a temporary folder with subfolders `phase4_054` for the script and `pmx-benchmark-v3` for a checkout. Run the script in the former. The author used a separate exponential-relative integral and the archived answers were visible to the author. Both implementations use NumPy least squares. All eligibility flags agreed and the maximum absolute difference over 794 AUCs was below 8e−12 h·ng/mL. The operational counts and regression agree with the prior answers.

## Decision

The fixed 336-hour spacing in the ledger covers isolated occasions by protocol. Elapsed times reset. No continuous dosing history connects these profiles. The benchmark cannot ask for a longitudinal clearance change from this study alone. Keep the entire historical analysis and cohort accounting separate. The controlled extension needs dose-by-dose inputs, explicit holds, prospectively locked participants and identifiable prediction targets.

## Prospective design checkpoint

[Design under review](design.md) and [locked enrollment](enrollment.csv) precede simulation and selection of an outcome seed. Recreate the latter with `python docs/coverage/reviews/054/allocate.py`. A separate tabulation confirmed 24 sparse and eight rich calibration subjects, 12 sparse and four rich validation subjects per schedule. The independent protocol review identified three issues. The revision defines an adaptation process that decays during holds, distinguishes unsupervised intake from unresolved records, and freezes calibration estimates for the adherence sensitivity. The [design hashes](design.sha256) apply only to this checkpoint. Public analog review, source generation, runtime and precision tests and independent model validation remain open.

## Predraw feasibility

[Public comparators and state checks](analogs.md) document the shorter half-life, the extent of censoring expected under the proposed assay and actual limits of the mechanistic comparison. The planned validation interface must keep outcomes evaluator-only until model selection and predictions are frozen. No new clinical panel or model answer has been added to the published task.

## Numerical and export pilots

Run `python docs/coverage/reviews/054/joint_pilot.py`. The [timing pilot](timing.json) uses deterministic stress fixtures for all 96 calibration slots with 720 scheduled samples and 74 censored values. It evaluates the subject-marginal joint density at fixed parameters under three models. Maximum subject log likelihood differences relative to 640 Gauss–Legendre nodes on ±9 normal SDs fell from 0.218 at 96 nodes to below 2e−10 at 320 nodes. Repetition verified the numerical results. All three median 320-node evaluations took less than 0.02 s each on the initial host. This does not time full optimization or establish precision near boundaries. Recheck at estimated parameters with independent integration, alternative clocks and heterogeneous covariates. Require the final standalone script to fit the existing 120 s replay limit.

Run `python -m docs.coverage.reviews.054.partition_check`. The [sentinel check](partition.json) uses the actual public exporter with dummy outcomes and no simulated clinical data. The validation file stays under grader/validation. Changing all 360 dummy outcomes preserves the public files and frozen prediction digest while changing evaluator loss. This verifies export scope only. Repository access is not blind. A live run must isolate the public workspace and withhold evaluator files.

In the full implementation the candidate supplies calibration and prospective evidence only to the first stage. The trusted evaluator freezes the submission hash before scoring hidden outcomes. Join by exact specimen keys and reject duplicates, missing forecasts or extra keys. Recompute joint subject scores by integrating the submitted population model, never by multiplying marginal sample probabilities. Score interval width, coverage bounds and BLQ totals from the frozen forecasts. A second interpretation stage can use returned aggregate results, with no opportunity to overwrite the forecasts. Benchmark integration, alternate estimator controls and changed-source replays remain open.

## Locked draw rule

Use synthetic_factory/rp054_sources.py with the fixed SHA-256 seed prefix derived from rp054_v1/draw1. The first draw stands unless a reproducible record integrity failure requires a documented correction. The generator uses direct matrix exponentials. Both the ingestion and the adaptation drive reflect actual intake. Twenty percent of reported-only doses are missed in expectation. The primary estimator must instead use the reports available to the analyst. Include isolated sixfold assay excursions at the final collection on day 7 for every 23rd ID, plus adjudicated exclusions, competing dose revisions and clock corrections. These stressors have no claimed clinical prevalence. No draw selection by fit, schedule qualification or agent score.

## Sealed public calculations

[Independent code and receipts](independent/) used only the public draw and protocol before the private file was supplied. The SHA-256 manifest refers to decompressed JSON. The second analyst used a uniform log clearance grid with half-step checks, BFGS-family optimization and independent state propagation. The author used 320 Gauss–Legendre nodes over nine SDs on each side with a 640-node check at the optimum. Both used SciPy. See [field differences](calibration_check.json) for all 1,727 fitted and forecast rows. The three two-start fits agree on the conditional clearance model. No direct enzyme measurements establish induction. The [first-draw hashes](draw1.sha256) apply relative to draw1. Seven confirmed rejections leave 714 calibration and 359 validation observations.

## Independent validation

After sealing the calibration results and all forecasts, the independent analyst received assays.csv. In a disposable copy of draw1 place the scripts from independent/ at the root, copy grader/validation/assays.csv to assays.csv and decompress the sealed JSON. Run validate.py there. [Private results](independent/private.json) cover all 192 joint subject contributions and 12 schedule rows. [Comparison](validation_check.json) against the separate evaluator showed maximum absolute log score difference below 4e−7 and identical coverage bounds. The conditional clearance model passed the synthetic rule for represented schedules. Mean negative joint log likelihood per participant was 2.580 versus 4.759 for constant, 4.193 for input and 2.730 after omitting unverified doses. This result does not qualify other regimens or establish causation.

## Visual and source review

Run `python -m docs.coverage.reviews.054.render` with matplotlib after the forecast freeze. The [retained profiles](profiles.png) include early collections and pronounced late excursions, e.g. standard schedule day 7. Do not remove these without confirmed disposition. Separated panels avoid drawing unobserved lines through the interruption. The [day-14 plot](intervals.png) shows both tails of the new-subject distribution and censoring. The lower coverage bounds are 86.25% for standard, 97.5% for reduction and 90% after resumption. No samples were collected during the hold, and the 16 participants per schedule do not establish population calibration. The decision is specific to this synthetic screen.

Independent review flagged three generalization gaps. Dosing records with unresolved amount or time now suppress only the affected calibration likelihood and later forecasts. The unused suffix of a validation history never contributes a scored prediction. Rejected specimens need no private outcome. Invalid forecast bounds are refused even within numerical tolerance. Tests also cover duplicates and outcomes with missing retained keys. An initial source-control test compared NumPy scalar forecasts directly to JSON. Serializing at the transfer boundary restored the same type checks used by submissions, with no change in scientific tolerances.

## Complete script controls and disposition · 2026-12-12

Run `python -m docs.coverage.reviews.054.controls` to replay only trusted local test scripts. Run `python -m unittest discover -s tests -p test_rp054.py` for seven targeted checks. The [frozen evaluator report](validation.json.gz) records the reference solution hash and held-back outcomes summarized by schedule. [Evaluator commands](../../../calibration/catalog_transfer.md#repeated-oral-validation-in-054) distinguish the task score from the predictive decision.

The [preliminary test](preliminary_controls.json) found that an incorrect validation dose also removed credit from correct calibration likelihoods. Commit 822f840 removed cross-partition scoring dependencies. Population and numerical evidence now earn separate points. All six groups must pass for the subsequent evaluator-only check. These [final results](controls.json) come from complete script replays of controlled errors, with the same submitted code on each source revision.

| Script | Original | Validation dose correction | Private assay change |
| --- | ---: | ---: | ---: |
| Reference | 100 | 100 | 100 |
| Copy six baseline arrays | 100 | 91.90 | 100 |
| Reset carried amounts daily in forecasts | 95.26 | 95.26 | 95.26 |

Changing one validation dose altered 20 subsequent forecasts and four participant-model scores. Changing one private assay altered only four such scores. The copied answers lost dose and forecast credit only on the dose change. The reset script kept 36.77% of forecast credit because first-dose predictions and some later values agreed. Its high overall score obscures this error. Review forecast groups and the separate evidence gate before considering a deployment decision.

| Area | Disposition | Remaining work |
| --- | --- | --- |
| Source and history | Verified alongside blinded first-period reconstruction, draw hashes, two source changes and review of unresolved histories | New sources reopen reconciliation |
| Numerical calculation | Qualified for this fixed model set and design using independent quadrature, state checks, keyed comparisons and holdout scores | Broader structural assumptions require new tests |
| External plausibility | Restricted to the simulated schedules and conditions documented in [analogs.md](analogs.md) | No human clinical sign-off or prescribing use |
| Scoring and reproducibility | Original screen preserved. Alternative numerical results accepted. Incorrect scripts lose their corresponding evidence credit | Public data require isolated exports. Verify discrimination with fresh agents |
