# Pediatric bridge • source feasibility before design lock

The 105 oral and 107 one-hour IV exercises remain historical, generic, isolated-dose comparisons at a2723f1. No clinical target has been supplied. This initial review of job 06 introduces no answer changes. Preserve their current [bundle fingerprints](../../../calibration/bank_inventory.csv). The [commission](../../study_briefs.md) requires support for extrapolation and separate comparisons of absolute and dose-normalized exposure. The actual products, formulations and efficacy and safety relationships needed to set clinical limits are unknown.

## Reproduction and independent arithmetic

From the repository root run the following.

```bash
python -m docs.coverage.reviews.pediatric.preflight
python -m docs.coverage.reviews.pediatric.check
```

[Preflight](preflight.py) uses the independent fixed-window audit integrator. [Cross-check](check.py) uses a second implementation with CSV records, linear interpolation on increasing segments and a logarithmic mean on falling segments. Both were written in this review, without blinding. [Results](preflight.json) reproduce the historical per-mg pediatric/adult exposure ratios of 1.855638 in 105 (29 pediatric, 15 adult) and 2.106878 in 107 (28 pediatric, 13 adult). These use the full evaluable adult population. All 96 prescribed amounts match min(100 mg, weight in kg × 100/70 mg/kg) rounded to 0.001 mg. Do not conflate actual and prescribed doses.

An initial second calculation dropped leading BLQ records. The original plans require zeros before the first quantified postdose result. Correcting this restored agreement. Keep the mistake as an explicit test. Dropping those records changes 19 of 44 historical AUC0–24 values in 105, with up to 3.9986% relative error. None of 41 evaluable windows change in 107. Grading only the pooled statistic could miss this error.

## Exploratory sampling screen

The proposed primary target population includes all assigned pediatric participants within each age stratum and only adults prescribed 100 mg in the reference denominator. Adult recipients of other amounts remain available descriptively. Age groups use recorded strata, verified against ages below 2, 2 to under 12, 12 to under 18 and 18 or older. Apply existing sample adjudication before exposure integration. Examine positive quantifiable actual times in [0.25, 4] h for oral uptake or [0.75, 2] h around infusion end and [8, 24] h for the late profile. A usable profile meets both checks, matches the assigned dose and has non-extrapolated AUC through 24 hours. These are exploratory windows for feasibility. Neither observation density nor time windows have been qualified clinically.

| Case and stratum | Assigned | Matched dose | Window calculable | Early | Late | All checks | Coverage |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 105 adult reference | 10 | 10 | 10 | 10 | 10 | 10 | 100% |
| 105 adolescent | 14 | 13 | 11 | 14 | 6 | 6 | 42.9% |
| 105 child | 18 | 15 | 18 | 18 | 11 | 9 | 50.0% |
| 107 adult reference | 8 | 7 | 7 | 8 | 7 | 6 | 75.0% |
| 107 adolescent | 13 | 12 | 11 | 13 | 6 | 4 | 30.8% |
| 107 child | 17 | 15 | 15 | 17 | 10 | 8 | 47.1% |
| 107 infant | 2 | 2 | 2 | 2 | 1 | 1 | 50.0% |

Columns show overlapping criteria. Under the draft minimum of eight participants and 80% coverage no pediatric comparison passes. The IV adult denominator also fails, and restoring one sample can never bring its matched count above seven. There are only two infants. The output field gm_ci90_fold is exp(t0.95,n−1 × SD(log AUC)/sqrt(n)), the multiplicative margin for one stratum mean on the log scale. It is undefined for a single profile. A comparison needs its own uncertainty calculation incorporating both cohorts.

## Clinical limitations

- [FDA, ICH E11A Pediatric Extrapolation, December 2024](https://www.fda.gov/media/161190/download), section IV.B.1, printed pages 21–23, discusses selecting target metrics and ranges using reference evidence, variability, sample size, age and maturation. The study-specific counts, timing checks and support rules above are benchmark design proposals only. A blanket BE interval would need separate justification. The reviewed PDF has SHA-256 `fcdd1af239e1a8cc72bbe0f9267fd85d828c63276431c3252a95ef11cafddd2a`.
- The 107 context names Duchenne muscular dystrophy. Of 32 pediatric participants, 16 are recorded female, and 5 of 16 adult records are female. [MedlinePlus Genetics](https://medlineplus.gov/genetics/condition/duchenne-and-becker-muscular-dystrophy/) describes the predominant male occurrence and X-linked inheritance. There is no diagnosis or genotype evidence establishing individual disease status here. Preserve the records. Do not label this mixture a representative DMD cohort or remove women from the existing analysis. Mark the generic cohort explicitly in future candidate instructions. Review the 6.4 kg observation at 2.7 years as an unresolved anthropometric extreme. Weight or sex alone cannot justify exclusion.
- The 105 malignancy context likewise provides no product-specific adult or pediatric therapeutic target. No dose recommendation or extrapolation to actual treatment follows from this comparison.

## Next build decisions

1. Preserve both historical tasks and their answers. Keep 107 as a limited-support generic PK exercise. Distinguish a clinical indication used for context from evidence of representativeness. Before adding a new reference, qualify route, formulation, analyte, assay, sample clock, dose basis and relevant covariate overlap separately in each setting.
2. Require contrasts with adequate coverage as well as cases with insufficient support. The present cohorts alone would reward a blanket withholding strategy. Commission separately identified supporting records under a frozen sampling and enrollment plan. For example, 105 children would need at least 15 of 18 usable profiles. Six currently matched but poorly covered children need traceable additional samples to reach 15. In 105 the matched child IDs ending 0022, 0027, 0031, 0034, 0037 and 0045 have no nominal 8 or 12 hour sample. Their nominal 24 hour specimens were drawn at 27.780, 29.645, 24.136, 24.744, 27.329 and 27.258 hours respectively. Those later samples can support interpolation through 24 hours without meeting the proposed actual-time coverage rule. Do not invent observations in the original extract or choose outcomes to force a comparison. If using a prospective independent cohort, give it a separate population and denominator.
3. Prespecify log-scale precision, uncertainty, missingness bounds, applicability of each model and dose rounding. Set exercise limits from independently justified synthetic exposure and safety assumptions before viewing the new draw. Distinguish an unsupported comparison from a supported estimate that misses its target. Retain counts, underlying exposures and dispersion where appropriate.
4. For IV 107, distinguish the observed AUC0–24 ratio from extrapolated exposure. Require a documented age and weight domain, units and maturation sensitivity. Clearance scaling alone cannot identify a finite-window two-compartment AUC without additional structural assumptions. Limit inference when evidence is absent. Keep a residual count deficit after restoring a late specimen in the infant group.
5. Before grading, obtain blinded second calculations, verify profiles and source provenance, implement the public schema, preserve independent score groups and replay valid and deliberately wrong solutions. Test early BLQ handling, denominators, adult dose selection, a missing support source and a controlled recovery. Keep clinical review and matched-agent tests open.

## Implemented comparison and limits

The sections above document feasibility on the original cohorts. Both contracts now include the [independent comparison](protocol.md) and [locked design](work_order.md). The original metrics, sample decisions, exposure tables and absence of a clinical target are preserved. No new participant was added to the historical denominators. The supplied sponsor limits are exercise settings. No exposure match establishes clinical efficacy, safety or disease-specific dosing.

[First-draw profiles](profiles.png) include every new participant with measurements. Of 186 assigned, six had no observations. The evaluator retains 12 supplemental measurements outside public exports. Applying the recorded sample decisions keeps unexplained rises. The record-level answer distinguishes computable exposure from eligibility.

| Study and group | Usable / assigned | Absolute AUC ratio and 90% interval | Ratio per mg | Exercise decision |
| --- | --- | --- | --- | --- |
| Oral 105 adolescent | 28/30 | 1.067 (0.915–1.245) | 1.425 | Match shown |
| Oral 105 child | 23/30 | 1.013 (0.855–1.200) | 2.648 | Below 80% coverage |
| IV 107 adolescent | 28/30 | 1.007 (0.875–1.159) | 1.199 | Match shown |
| IV 107 child | 28/30 | 0.899 (0.778–1.040) | 2.377 | Match shown |
| IV 107 infant | 1/2 | 0.787, no interval | 6.118 | Insufficient participants |

Each reference has 30 usable of 32 assigned adults. Restoring an archived band gives 105 children 24/30 and permits a comparison. In 107 it gives infants 2/2 while leaving the count insufficient. One infant is inside the IV model domain for three conditional projections. The other is outside. The [second computation](blind/solve.py) used numerical ODE integration independently of the reference matrix exponential. All [3,380 baseline fields](comparison.json) agreed within absolute error 0.000001. Independent computations also agreed on all seven source variants.

### What the agents actually did

Two low-reasoning-effort sessions each solved just the new tables from a single public export. Both passed baseline and all their revisions. The [nine checks](attempts.json) give no whole-task score. Two separate fresh low-effort sessions then received the complete public task each, starting with prompt.md. We recovered their original files after a session interruption, verified the public folders against the task bundles and graded unchanged scripts with the catalog transfer harness.

| Complete submission | Original | Restore band | Adult source absent or incompatible | Narrow margin | Restrict model domain |
| --- | ---: | ---: | ---: | ---: | ---: |
| [105](full/d4_tierc_105/) | 100 | 100 | 100 | 100 | Outside scope |
| [107](full/d4_tierc_107/) | 100 | 100 | 100 | 100 | 100 |

[Receipts](full.json) include the script hashes, score components and qualification. Every run passed the applicable joint check. Each row is one independent submission with dependent replays. Sessions used the same underlying model with low reasoning effort, a shared filesystem and explicit restrictions to their own folders. There was no enforced external sandbox or matched comparison across model tiers. These are ceiling results. They cannot establish package separation or populate the final 3 × 3 matrix.

The [27 control executions](controls.json) test specific scoring failures. Substituting the independent computation retained all points. A point-only script earned 100 on both originals and fell to 90 and 88 on the narrower limits. Assuming reference release earned 100 on both originals and fell to 90 and 77.29 after removing or invalidating evidence. The margin test was added after inspecting the draw. Keep it out of claims of prospective validation. No threshold was altered in the base study. The next calibration should test unfamiliar workflows and different packages under frozen settings, with error attribution by group.

### Reproduction

Use a separate checkout at this revision and preserve original reports. Only replay reviewed code. Temporary directories do not isolate untrusted submissions.

```bash
python -m docs.coverage.reviews.pediatric.compare tasks
python -m unittest discover -s tests -p test_pediatric.py
python -m docs.coverage.reviews.pediatric.controls /tmp/pediatric-revisions
python -m docs.coverage.reviews.pediatric.attempts /tmp/pediatric-revisions
python -m docs.coverage.reviews.pediatric.full /tmp/pediatric-revisions
```

The last three commands regenerate their respective reports. Use a fresh directory for controls. For general submissions follow the [transfer guide](../../../calibration/catalog_transfer.md#pediatric-exposure-in-105-and-107).
