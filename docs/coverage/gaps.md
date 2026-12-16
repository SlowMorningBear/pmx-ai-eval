# Scored work in the 200-task bank

**Decision on 12 December 2026.** Accept the inventory of work currently scored on [350fb26](https://github.com/SlowMorningBear/pmx-ai-eval/tree/350fb2649f83226abb6609dda73287b841286014). Keep scientific qualification, validation on fresh agent packages and the new study designs open. A scored field establishes the existence of a check. A correct answer, an adequate clinical design and a sensitive check each require their own evidence.

**Phase 4 revision.** The [006 review](reviews/d1_tiera_006.md) adds a graded seven-day oral comparison to the baseline below. The [trial review](reviews/trials/README.md) adds two prospective substudies in 199 and 200. The [088 review](reviews/088/README.md) adds a separate longitudinal cohort analysis. The [174 review](reviews/174/README.md) adds individual residual diagnostics and simulation controls. The [054 review](reviews/054/README.md) adds a new oral population model and a withheld-assay evaluation. The [151 study](reviews/151/README.md) adds route comparisons and ADA bounds. The [dated review](reviews/source/README.md) adds specimen-to-estimate traceability in 020 and 128. The [pediatric study](reviews/pediatric/README.md) adds two exposure comparisons with explicit evidence limits. The [QSP review](reviews/qsp/README.md) adds joint parameter witnesses and pointwise forecast decisions in 082 and 085. The [food crossover](reviews/meal/README.md) adds a distinct paired study in 113. The [PBPK audit](reviews/pbpk/README.md) verifies holdout dose and meal events plus independent amount closure in 179 and 180. All primary assignments and task counts are unchanged.

## What an agent actually has to deliver

[Register of task versions and jobs](register.csv) · [Design by source tier and difficulty](matrix.csv) · [Job definitions and proposed controls](jobs.csv) · [Case work order](../BANK_WORK_ORDER.md)

| Master plan job and observed scope | Easy | Standard | Hard | Tasks | Design groups |
| --- | ---: | ---: | ---: | ---: | ---: |
| 01 Source and cohort accounting | 40 | 64 | 96 | 200 | 4 |
| 01.history Versioned source review | 0 | 0 | 2 | 2 | 2 |
| 02 Period-one NCA as primary work | 10 | 9 | 9 | 28 | 2 |
| 02.repeat Observed paired day-7 vs day-1 AUC | 1 | 0 | 0 | 1 | 1 |
| 03.screen Descriptive exposure screen | 5 | 10 | 17 | 32 | 1 |
| 03.fit Population PK substudy | 0 | 0 | 7 | 7 | 3 |
| 04 Sampled longitudinal response | 4 | 8 | 16 | 28 | 1 |
| 04.landmark Adjusted response and incident safety | 0 | 1 | 0 | 1 | 1 |
| 05 QSP substudy | 0 | 0 | 6 | 6 | 2 |
| 06 Observed special-population contrast | 5 | 7 | 10 | 22 | 3 |
| 06.bridge Pediatric exposure comparison | 0 | 0 | 2 | 2 | 2 |
| 07 Paired BE or DDI | 5 | 8 | 9 | 22 | 2 |
| 07.food Food effect | 1 | 0 | 0 | 1 | 1 |
| 08 Exposure and ADA follow-up | 5 | 8 | 13 | 26 | 1 |
| 08.route IV and SC exposure and timed ADA | 0 | 0 | 1 | 1 | 1 |
| 09 Structural PK diagnostic on aggregate bins | 3 | 7 | 12 | 22 | 5 |
| 09.individual Residual model qualification | 0 | 0 | 1 | 1 | 1 |
| 10 Reduced PBPK substudy | 0 | 0 | 6 | 6 | 2 |
| 11 Observed cohort attainment | 3 | 7 | 10 | 20 | 2 |
| 11.trial Synthetic prospective regimen selection | 0 | 0 | 2 | 2 | 2 |
| 12.claims Decision ledger and supported scope | 0 | 0 | 2 | 2 | 2 |
| 12 Prose interpretation within official 100 points | 0 | 0 | 0 | 0 | 0 |

The 432 records cover 200 primary jobs, two structured decision reviews, 200 cross-cutting reconciliation checks, two dated reviews of the same study inputs, two pediatric comparisons, one meal comparison, 19 modeling substudies, one repeat-dose NCA substudy, one longitudinal landmark study, one individual diagnostic exercise, one IV and SC assay comparison and two prospective trial exercises. Filter to primary rows for task totals. Each subject-marginal fit, QSP calibration and PBPK projection belongs to a hard task. A comparison of easy versus hard therefore mixes scientific work and difficulty. Report task-matched job contrasts separately. There are ten Classic/A hard cases and nine B/C easy cases, including only one C easy case. Tier C accounts for 58 of 96 hard tasks.

Design groups pool seeds and quality variants. For 01 they use source study design, for 02 route, for 06 population, for 07 comparison purpose, for 09 the structural identifiability constraint and for 11 regimen. Model groups use their specific model ID. Other primary tasks share the indicated analysis template. A group is a candidate for review of common lineage. Independent design qualification remains open, particularly where only route or regimen differs. Do not use the group count as statistical sample size.

## Decisions from inspecting sources and scores

- All cases check eight operations counts. Only 62 include a nonempty set of confirmed sample actions. All 133 B/C tasks also grade retained-tail review. Separate the ability to avoid erroneous exclusions from the ability to find a confirmed error.
- The independent inventory found 179 cases with some numerical exposure metric or evidence table and 194 including retained-tail AUC. A D2 exposure regression or a sensitivity calculation contributes a narrower endpoint. Count 28 primary D1 NCA tasks, of which 20 explicitly grade individual exposure and terminal-diagnostic arrays. Verify full methods separately.
- Ten pediatric cases record administered amounts in mg. Joining all 480 prescribed records to subject weight reproduced the capped rule min(100, 100 × weight in kg / 70) to within 0.0005 mg. The primary dose-basis label alone misses this. Only d8_tiera_183 labels the basis mg/kg. Check the adequacy of the bridge, not merely presence of weight. [Dose generator](../../synthetic_factory/core_simulators/multiphase_engine.py)
- D4 includes ten pediatric, nine renal and three hepatic comparisons. All 22 withhold a dose decision for lack of a clinical target. D5 has 16 DDI and six BE cases. Four BE studies meet the stated bounds. D6 has 26 repeat-IV designs and no comparative benefit-risk endpoint. The sole primary SC design is d8_tierb_191.
- In D7 cases 161, 171 and 176 the training and holdout counts enter through the population group's required metrics. A search restricted to arithmetic metric groups misses these checks. For PBPK, 179 and 180 each withhold one unsupported prediction while retaining fitting. Three of six QSP profiles reach a grid boundary.
- Eight D8 decisions support an exercise dose and 12 withhold selection. Resampling observed cohorts cannot estimate a new trial design's performance. Across the bank, 199 reference conclusions share one text. Structured decisions receive credit, but the evaluator lacks a semantic check of the narrative's source citations and scientific reasoning.

## Assigned development queue

The [study commissions](study_briefs.md) specify the work products and independent tests for all 17 slots below. All 17 assigned slots now have a technically implemented scored exercise. [110 and 200](reviews/decision_v2/README.md) assess structured claims and the limits of inference. The separate blinded prose assessment is provisional. The [earlier supplemental pilot](reviews/memos/README.md) is archived. Independent clinical acceptance and comparative calibration remain open. Preserve current primary outputs or document a migration. First address missing decisions with high consequences, then diversify designs and perform independent qualification. Owners are accountable roles for future work. Each row requires a public study brief, a separate answer, a valid alternative, the listed failure test and a source revision under the [review procedure](../BANK_MASTER_PLAN.md). Only implemented scoring groups enter the current matrix.

| Priority and job | Candidate slots | Owner and study brief | Failure or reversal to demonstrate |
| --- | --- | --- | --- |
| 1 · 12 | d4_tierc_110, d8_tierc_200 | Clinical review lead. Grade two memos with row-linked numbers and uncertainty, one on a renal comparison and one on an unsupported dose. | Contradict a correct table in prose. Penalize the claim and retain the table credit. |
| 1 · 11 | d8_tierc_199, d8_tierc_200 | Trial simulation lead. [Two synthetic trial designs](reviews/trials/README.md) installed. A fresh whole-task attempt is recorded for 200. Matched tests remain pending. | Remove outcome dependence or invalidate oral extrapolation. Preserve observed results. |
| 1 · 04 | d3_tierc_088 | PKPD lead. [Landmark exercise implemented](reviews/088/README.md). Time-varying models and candidate testing remain open. | Detect future exposure leakage and compare with an appropriate pre-landmark analysis. |
| 1 · 09 | d7_tierc_174 | Model evaluation lead. [Individual diagnostics implemented](reviews/174/README.md). Wider structural variation and candidate testing remain open. | Distinguish improved residual behavior from an apparent gain on reused validation data. |
| 1 · 03.fit | d2_tierc_054 | PopPK lead. [Repeat-dose experiment implemented](reviews/054/README.md). Fresh agent testing and wider predictive support remain open. | Change a dose record, then require corresponding predictions to move without conditioning on held-out assays. |
| 1 · 08 | d6_tierc_151 | Biologics lead. [IV and SC exercise implemented](reviews/151/README.md). Additional assay and agent tests remain open. | Remove the route bridge. Preserve descriptive ADA findings and withhold unsupported exposure transfer. |
| 2 · 02 | d1_tiera_006 | NCA lead. [Implemented and checked](reviews/d1_tiera_006.md). Fresh agent testing pending. | Omit the last dose. Do not treat the isolated occasions as steady state. |
| 2 · 06 | d4_tierc_105, d4_tierc_107 | Special populations lead. [Oral and IV exercise implemented](reviews/pediatric/README.md). Clinical review and matched package trials remain open. | Restore coverage for an age stratum, then assess target support anew. |
| 2 · 07 | d5_tiera_113 | Crossover lead. [Separate food crossover implemented](reviews/meal/README.md). Independent package trials remain open. | A late meal changes eligibility. Applying a generic BE decision must lose decision credit. |
| 2 · 01 | d1_tierc_020, d5_tierc_128 | Clinical data lead. [Dated adjudications implemented](reviews/source/README.md). Review further source histories and assess clinical realism. | Withdraw one correction. Preserve the unresolved observation and unrelated periods. |
| 2 · 05 | d3_tierc_082, d3_tierc_085 | QSP lead. [Independent calibration and keyed forecasts implemented](reviews/qsp/README.md). Further package trials remain open. | Compare a valid alternate parameterization and an unjustifiably narrow trajectory. |
| 2 · 10 | d7_tierc_179, d7_tierc_180 | PBPK lead. [Both models checked independently](reviews/pbpk/README.md). Event and mass checks implemented. Clinical review and package replication remain open. | Restore a missing source. Require only affected projections to change. |

For the model-only hard cells, add supported standard-level interpretation tasks before claiming difficulty coverage. Commission a restricted diagnostic or scope decision first. Avoid grading a toy fit as full model development. The existing A/B/C variants exercise source quality within a family.

## Reproduction and review record

Run `python -m harness.bank_inventory` followed by `python -m harness.bank_coverage` from the checkout. The latter checks 64 distinct evidence table names across the bank, public schemas, inline or linked rubric rows, required metric dependencies, replay credit and model source presence. Use `--write` only after reconciling changed contracts, version, receipts and classifications. The evidence commit identifies the scientific baseline reviewed. The contract_version column follows the current bundle hash, including the [subsequent public replay instructions](../calibration/phase2/README.md). Resolve paths relative to the task unless they begin with tasks/ or docs/coverage/. Route, regimen, population and dose basis refer to the primary study. The model, trial, landmark or repeat plan controls the corresponding substudy. The matrix omits empty design/tier rows. Proposed controls and action owners describe future qualification.

| Review responsibility | Recorded decision on 12 December 2026 |
| --- | --- |
| Coverage author, Codex | Accepted the 200-ID roster and gradeable scope. Counted only primary NCA under 02 and split D2 screens from full fits. |
| Independent inventory agent, bank_plan_baseline | Reconstructed keys from public schema, evaluator, scripts, solutions and archived replay. All 200 IDs reconciled for operations, metric sets, table groups, family, tier and retained-tail check. The broader exposure count is reported above. |
| Independent scientific scope agent, bank_plan_science | Reviewed domain and model boundaries and candidate slots. Flagged 19 cases with prompt/schema instructions in place of a separate evaluation contract. Preserved 085's QSP work by selecting 088 for the clinical extension. |
| Maintainer disposition, Codex | Approved this phase's mapping and proposed assignments. Reconciled the pediatric dose interpretation from the ledger. These are agent reviews of scored scope. Further independent estimation and human domain sign-off remain open. |
