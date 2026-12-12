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
