# 151 · Biologic exposure and immunogenicity

Parent cee0f66, D6 Tier C, d6_tierc_151. Historical bundle 0005bd1cb9543782cbdfeb5c39fbb7d38ce37345cec3d0c0643e9094a300d61e.

## Historical IV check

Run `python docs/coverage/reviews/151/support.py`. The [second analyst](independent/compute.py) used the prompt, data and study documents without the solution schema or grader. [Sealed records](independent/blind.json) include all 120 participants. The audit author used separate numerical quadrature and had seen the historical answers. [Comparison](support.json) confirms the quantitative endpoints, missingness and seven positive IDs. The independent conclusion that the dose decision is unsupported matches the study. The blind label NOT_SUPPORTED would fail the exact schema, which requires NO_COMPARATIVE_BENEFIT_RISK_ENDPOINTS. Do not count this limited scientific check as a complete agent submission.

An initial audit compared computable AUC directly with primary eligibility. All ten discrepancies were exploratory lead-in profiles. The public contract excludes that cohort from both primary flags. The corrected audit now checks both computation and eligibility. Historical answers remain unchanged. Among 110 randomized subjects, 110 have Cmax, 100 support 336-hour AUC, and 100 have later follow-up. Observed post-period-one ADA positives number six randomized and one exploratory. Ten randomized subjects without follow-up are not known negatives.

All 440 previous end-of-interval and next nominal predose pairs have different values. The next nominal predose is the prespecified endpoint. Preserve separate period keys instead of averaging by absolute time. Seven subject-period blocks mix positive and negative ADA flags. The original any-positive rule cannot replace a baseline-qualified, assay-timed analysis with interference handling. There is no SC group or cross-assay bridge here.

## Predraw lock

Use [the protocol](plan.md) with a distinct 132-person cohort, 60 randomized and six exploratory per route. The [analog review](analogs.md) documents both label versions and the intentional equal-dose comparison. Independent protocol review requested explicit peak sampling, invalid-pair handling and protection against mixing incompatible assay scales. These are specified before generation. Use the first PCG64 draw with seed derived from the first eight SHA-256 bytes of route151_v1/draw1, big endian. Keep the draw unless a documented integrity error requires a correction. Never select on scores.

Before scoring, require exact membership, counts, status and nulls, numerical agreement within 0.000001 absolute plus 0.000001 relative, and a second solution calculated from public materials only. Reconcile individual eligibility, endpoint-specific intervals, each ADA visit and missingness bounds. Exercise a missing bridge, a failed paired panel, a missing-to-negative mutation and removal of a late absorber. Correct within-route summaries must retain credit when the bridge fails.
