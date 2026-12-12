# 088 · Longitudinal exposure and clinical endpoints

## Design lock

Parent ccdd921, task d3_tierc_088, bundle 9bb5478b332b4193f38549d2cc7ec33817aa5c76322d7475e4729bcfeaef43c4, job 04. [Public plan](plan.md). Preserve the historical response and peak timing analysis. Follow all 220 subjects after washout, with 202 randomized participants in original arms of 41, 43, 41, 40 and 37, and 18 exploratory participants. Keep Tier C and the current standard reporting band pending calibration.

Use PCG64 with the first eight SHA-256 bytes of landmark_088_v1 as an unsigned big-endian seed. Calibrate typical daily interval AUC to the original geometric mean near 80 h·ng/mL/mg. For the follow-up use lognormal between-person clearance variability (log SD 0.42), a linear effective compartment with 6-hour half-life, daily proportional assay scatter (log SD 0.12), residual exposure through holds and conservative rounding. Supply interval summaries only. Simulate baseline severity, early stops, later reductions, missing exposure, incomplete safety follow-up, missing responses, low-grade and recurrent events and delayed reports. The synthetic outcome links are illustrative. No treatment recommendation is supported.

Lock two revisions before generating data. Shift a post-landmark dose reduction by one treated day without altering either model or either risk set. Move an incident event from day 15 to day 14, removing one incident-safety participant while preserving response and exposure. Include controls for a late confirmed correction followed by an unconfirmed revision, a missing outcome coded as zero, a treatment hold, separated and rank-deficient fits. Preserve credit for the unaffected endpoint. Reference and independent analyst must reconstruct all rows from public sources using different fitting algorithms. Keep the new case outside the catalog until checks pass.

The independent design reviewer checked the two risk sets and requested explicit fields, dates and fixed transfer IDs. Reserve randomized subject 0001 for an uninterrupted full course with the first reduction at day 21. In the audit correction move the start of the reduction to day 22, changing the reported daily amount at day 21 only. Preserve the supplied interval estimates and the pre-landmark total. Reserve randomized subject 0003 with uninterrupted follow-up, a first grade 3 onset on day 15 reported later, and no earlier qualifying event. Reconcile that onset to day 14. Check both dates and retain the unchanged reporting date. Reserve 0004 for missing response and incomplete event-free follow-up, 0006 for an early hold and 0007 for competing revisions. Verify the original assignment ledger before use.

Use six arrays. Give treatment history calculation weight 2, each endpoint population weight 1 with exact scoring, each endpoint model calculation weight 2 dependent on its own population, and arm summaries diagnostic weight 2. Historical checks retain their original weights. Separate the independent eligibility decision from reporting a non-eligible participant's event details when assessing failures. The reference analyst will use direct likelihood iteration and a linear-program separation check. The independent analyst should use another fit and direct date arithmetic. Test the original input and both changed sources before acceptance.

## Frozen inputs and independent answer

The generator created 8,385 daily records, 21 keys with competing revisions, nine missing interval summaries, 57 holds with residual exposure and 178 event records. The first draw and a second build matched. The independent agent saw the public follow-up package and historical ledgers. The sealed output includes all six tables in the original and both modified sources. Use `python docs/coverage/reviews/088/blind/independent.py tasks/d3_tierc_088 /tmp/088-independent.json` after installation. The historical input hashes in [source.sha256](source.sha256) refer to the isolated analysis workspace in which the new plan was the only document. Use the sealed [analyst receipts](blind/SHA256SUMS) for exact comparison on the originating platform and field tests for numerical reproducibility.

## Profile and independent calculation review

[Linear concentrations](linear.png) · [Log concentrations](log.png) · [Daily interval exposure](intervals.png) · [Plot script](profiles.py). Review covered 220 panels per figure. The first two show the historical plasma series on recorded elapsed hours, labeling the original assignment. Late rises in 0143, 0179 and 0194 remain visible. No new exclusion was applied. The log view omits zero and places BLQ markers at 0.5 ng/mL. The interval plot displays adjudicated exposure summaries, not raw samples or newly measured PK. Notice the late reduction for 0001, residual exposure during the day-7 hold of 0006, and early treatment endings. Individual axes vary. Use the original data for comparisons across panels. Median AUC per administered mg on unmodified days was 81.82 h·ng/mL/mg. The follow-up is scaled to the existing fictional compound. It has no external efficacy or safety calibration.

The author used dictionary joins and logistic Fisher scoring. The independent agent used pandas joins and a least-squares solution of the likelihood score. Both used SciPy for linear programming, so the separation algorithm has shared dependencies. Hand-built complete and quasi-complete separation cases, a rank-deficient fit and insufficient counts returned the intended nulls. All six arrays matched in the baseline and both changed sources (2,016 rows in total, absolute differences below 1e-8). Run `python -m unittest discover -s tests -p 'test_landmark*.py' -v`.

| Outcome | Eligible | Complete | Positive | Adjusted odds ratio per doubling | 95% Wald limits |
| --- | ---: | ---: | ---: | ---: | --- |
| Day-42 response | 182 | 163 | 67 | 1.3681 | 1.1743–1.5939 |
| First qualifying event | 155 | 129 | 41 | 1.3742 | 1.1411–1.6549 |

Of 202 randomized participants, 11 stopped before day 14 and nine lacked complete exposure. A further 11 had inadequate safety history and 16 had an earlier qualifying event. The safety risk set therefore differs from the response set. Four off-window responses are not day-42 results. Moving the reduction changed the treatment audit only. Reassigning E0006 to day 14 reduced complete safety observations to 128 and events to 40. Original arm summaries and eligible-outcome bounds answer different questions from the adjusted complete-case models. Selection, changing treatment and missingness preclude causal dose recommendations.

## Grading and transfer controls

The updated case at f11a30e has bundle SHA-256 `8f971b5bd6ac671d844e70d2ef6a6fb2a9c55202a96b9fb57e8cbd235f47350f`. The original three tables and four summary metrics remain unchanged. The six new arrays map to seven scoring groups. The event trace is scored as a separate per-subject diagnostic of weight 1, avoiding loss of association credit for a transcription error in an event identifier. Each model depends on its own exact eligibility and outcome check. This extension does not fit a time-varying hazard or causal model.

| Executable control | Score | Interpretation |
| --- | ---: | --- |
| Regenerated reference on baseline and both revisions | 100 on each | Adapts to both source changes |
| Fixed baseline on changed post-landmark reduction | 99.97 | One incorrect history row among 220, both associations preserved |
| Fixed baseline on changed onset | 87.01 | Stale safety population and model, response credit preserved |
| Full-course exposure substituted for day-14 exposure | 83.86 | Both association fits lost credit despite correct outcome populations |

The small 0.03-point loss is deliberate proportional scoring of a single treatment audit row. Check the affected row count when testing sensitivity to a source update. Rounding the total to an integer hides this difference. The three independent answer sets also passed all evidence checks after reversing row order. Those tests supply the unchanged original study components from the reference. They do not constitute an independent full-candidate run.

[Transfer receipts](transfers.json) · [Leakage control](leakage.json). From the installed repo run `python docs/coverage/reviews/088/controls.py` and `python docs/coverage/reviews/088/leakage.py`. Run `python -m harness.catalog_transfer prepare --task d3_tierc_088 --out results/088` to prepare a controlled test. Expose only the baseline directory to the candidate. With the frozen submission run `python -m harness.catalog_transfer grade --bundle results/088 --submission PATH --out results/088-grade.json --execute-script`. Public controls can be inspected in this repository. Fresh blind variants and real-agent calibration remain open.
