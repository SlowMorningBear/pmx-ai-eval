# 151 · Biologic exposure and immunogenicity

Parent cee0f66, D6 Tier C, d6_tierc_151. Historical bundle 0005bd1cb9543782cbdfeb5c39fbb7d38ce37345cec3d0c0643e9094a300d61e.

## Historical IV check

Run `python docs/coverage/reviews/151/support.py`. The [second analyst](independent/compute.py) used the prompt, data and study documents without the solution schema or grader. [Sealed records](independent/blind.json) include all 120 participants. The audit author used separate numerical quadrature and had seen the historical answers. [Comparison](support.json) confirms the quantitative endpoints, missingness and seven positive IDs. The independent conclusion that the dose decision is unsupported matches the study. The blind label NOT_SUPPORTED would fail the exact schema, which requires NO_COMPARATIVE_BENEFIT_RISK_ENDPOINTS. Do not count this limited scientific check as a complete agent submission.

An initial audit compared computable AUC directly with primary eligibility. All ten discrepancies were exploratory lead-in profiles. The public contract excludes that cohort from both primary flags. The corrected audit now checks both computation and eligibility. Historical answers remain unchanged. Among 110 randomized subjects, 110 have Cmax, 100 support 336-hour AUC, and 100 have later follow-up. Observed post-period-one ADA positives number six randomized and one exploratory. Ten randomized subjects without follow-up are not known negatives.

All 440 previous end-of-interval and next nominal predose pairs have different values. The next nominal predose is the prespecified endpoint. Preserve separate period keys instead of averaging by absolute time. Seven subject-period blocks mix positive and negative ADA flags. The original any-positive rule cannot replace a baseline-qualified, assay-timed analysis with interference handling. There is no SC group or cross-assay bridge here.

## Predraw lock

Use [the protocol](plan.md) with a distinct 132-person cohort, 60 randomized and six exploratory per route. The [analog review](analogs.md) documents both label versions and the intentional equal-dose comparison. Independent protocol review requested explicit peak sampling, invalid-pair handling and protection against mixing incompatible assay scales. These are specified before generation. Use the first PCG64 draw with seed derived from the first eight SHA-256 bytes of route151_v1/draw1, big endian. Keep the draw unless a documented integrity error requires a correction. Never select on scores.

Before scoring, require exact membership, counts, status and nulls, numerical agreement within 0.000001 absolute plus 0.000001 relative, and a second solution calculated from public materials only. Reconcile individual eligibility, endpoint-specific intervals, each ADA visit and missingness bounds. Exercise a missing bridge, a failed paired panel, a missing-to-negative mutation and removal of a late absorber. Correct within-route summaries must retain credit when the bridge fails.

## Independent answers

The generator was committed at 4d1fa1b. [First-draw hashes](draw1.sha256) apply inside draw1. A separate analyst received only data/route151 and the combined plan and output definitions. Their [implementation](blind/check.py) uses analytic integration. Author results use adaptive numerical integration. Both use SciPy t quantiles. Run `python -m docs.coverage.reviews.151.compare` to verify [2,255 keyed rows and 13,131 fields](comparison.json). The [hash manifest](blind/SHA256SUMS) refers to the decompressed JSON. The maximum individual AUC difference was under 4e−12 µg·h/mL.

The independent bridge passed 33 of 36 pairs, with 11 of 12 per level. SC/IV partial AUC was 0.6344 (90% CI 0.5844–0.6887) and peak ratio was 0.4279 (0.3878–0.4721). In the randomized cohort, 55 per arm supported AUC and 58 per arm supported peak comparison. The comparison does not identify absolute bioavailability. Among 55 at-risk participants per randomized group, 3 IV and 8 SC were positive, but 22 and 23 respectively lacked a definitive ANY result. The resulting bounds are too wide for a meaningful comparative immunogenicity conclusion.

## Profile and transfer review · 13 December 2026

Run `python -m docs.coverage.reviews.151.render` with matplotlib to recreate the [review sheet](review.png). The plots use native scales and display quantified observations, averaging technical replicates at the same time. Do not compare the two native scales directly. Randomized geometric mean peaks were 63.88 µg/mL IV and 33.59 µg/mL SC before calibration. Median observed SC Tmax was 70.4 h. These are plausible orders of magnitude for the assumed synthetic kinetic parameters. B025 had no quantified value through hour 100 and peaked at 173.4 h. B016 showed a late upward excursion after earlier measurable SC exposure. Neither profile had a confirmed exclusion. These examples do not establish a population frequency of delayed absorption or assay errors.

The independent code review found ambiguity in secondary data failures. The updated public protocol specifies suppression for malformed pairs, duplicate IDs, insufficient per-level support and nonpositive factors. This had no effect on the original seven tables. Run `python -m unittest discover -s tests -p test_route151.py`. The independent answers receive full credit, an invented absolute F claim loses the route comparison, and private grading verifies both population counts and missingness bounds.

Run `python -m docs.coverage.reviews.151.controls` for [20 controlled script replays](controls.json). Each submitted script is unchanged across all four conditions.

| Script | Original | Withdraw bridge | Fail high level | ADA interference |
| --- | ---: | ---: | ---: | ---: |
| Reference | 100 | 100 | 100 | 100 |
| Reuse baseline bridge | 100 | 92.50 | 92.50 | 100 |
| Exclude late excursion | 92.15 | 92.15 | 92.15 | 92.15 |
| Exclude delayed absorption | 92.15 | 92.15 | 92.15 | 92.15 |
| Count unknown follow-up as negative | 95.31 | 95.31 | 95.31 | 95.31 |

Only the reference passes all route groups on all inputs. The high scores demonstrate dilution in a multi-job task. The ADA error earns just 6.25% on its own risk table. These deterministic controls do not estimate agent performance. Record both original points and [joint qualification](../../../calibration/catalog_transfer.md#iv-and-sc-assay-comparison-in-151).

| Review area | Technical disposition | Limits and next step |
| --- | --- | --- |
| Records and population | Source IDs, exposure eligibility, timed assays and observed counts verified | Recheck new schedules or populations |
| Computation | Independent numerical agreement on the original seven tables | Altered panels additionally checked against prespecified invariants |
| External plausibility | Limited to synthetic comparison, see [label review](analogs.md) | No human scientific sign-off or clinical translation |
| Grading | Alternative computation retained credit. Four error scripts failed qualification | Fresh agent comparisons and assessment of scoring weights remain open |
