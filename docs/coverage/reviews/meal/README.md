# Case 113 · Work order and original crossover audit

[Prospective design and pre-draw review](protocol.md) · [Paired PK panels](ddi.png) · [Independent calculations](ddi.json)

## Original data

Use `OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/meal/ddi_preflight.py` from the repository root. The program integrates observed concentrations with linear-up/log-down trapezoids and fits subject fixed effects, period and inhibitor treatment by least squares. It opens the existing reference only after reconstructing both contrasts. The 32 complete randomized pairs comprise 16 RT and 16 TR sequences. All 64 administered oral doses matched 100 mg and all periods reached a quantified 24 h. The residual degrees of freedom equal 30.

| Original DDI contrast | With inhibitor / alone | 90% interval |
| --- | --- | --- |
| AUClast | 1.563087 | 1.506399–1.621907 |
| Cmax | 1.098709 | 1.072294–1.125775 |
| Exploratory AUC through 24 h | 1.425778 | 1.378194–1.475005 |

The first two match the current scoring contract. All 32 panels show higher late concentrations under the inhibitor. Seven victim-alone periods have a terminal BLQ at 48 h. Triangles mark the reporting limit without substituting a concentration. Reproduce the figure with `python docs/coverage/reviews/meal/plot_ddi.py ddi.png` using Matplotlib.

The 24 h requirement is an eligibility check on both periods. AUClast still ends at each period's last quantified concentration. The common-window sensitivity uses the 24 h measurement for every period. Different terminal durations as well as treatment-specific elimination can affect the contrast. This sensitivity was added after inspecting the profiles. Retain the specified AUClast reference and identify the different estimands in the candidate documentation.

Four people are always fed, and 28 are always fasted. The subject, period and inhibitor design has rank 34. Appending the meal indicator leaves the rank at 34. A between-person food association would not recover the requested randomized within-person contrast. The new work therefore requires an independent cohort.

## Status

The first review used the FDA source cited in the protocol. A second agent checked scientific scope, timing, dose conversion and interval logic before generation. Its requests on missing-interval precedence, endpoint-specific denominators, tail failure and imbalance controls are incorporated. Neither review substitutes for human clinical or regulatory review. No original observation or reference was changed by this preflight. Keep new work outside the scored bank until independent numerical, grading and source-replay checks are complete.

## Locked first draw

The first draw under [draw1](draw1/) is staged evaluator material. Never export latent.csv to the candidate. Rebuild with `python docs/coverage/reviews/meal/draw.py /tmp/new-meal-draw` to a fresh destination. Two generations produced identical ledgers and [hashes](draw1/SHA256SUMS). Run `python docs/coverage/reviews/meal/inspect_draw.py` for the [source check](draw_review.json) or pass an output PNG path to regenerate the paired [panels](meal.png).

All 24 participants have two periods and all 816 records are linked. Forty-eight predose zeros precede 768 quantified samples. The base absorption bound was active for two participants, four periods. No final absorption or availability bound was active. An ODE solver independently checked gut, central and eliminated mass balance and integrated concentration against analytic total exposure for all periods. By 48 hours the model captures 98.02% to 99.81% of each noiseless AUC. The observed natural-log error SD is 0.04443.

Across the 24 panels peaks frequently overlap despite the slower fed absorption. The late profiles are roughly parallel within participants, consistent with the shared elimination rate. MEAL016 and MEAL021 illustrate close overlap. This clean tier intentionally has no uncertain dosing or random assay excursions. Use the paired timing revision and separate negative controls to test interpretation. There is no claim of empirical agent difficulty.

## Independent numerical check

An independent analyst received the five observed ledgers and analysis rules. The instruction excluded the repository, latent trajectories and answer files. This was directory separation on shared storage. The [subject fixed effects analysis](independent/independent.py) and [both receipts](independent/SHA256SUMS) were sealed at fbc66df before implementing the release calculation. Run `python docs/coverage/reviews/meal/compare.py` with the package installed. From the independent directory run `python checks.py` for the analyst's additional controls.

| Endpoint | Fed / fasted, original 90% interval | Revised 90% interval |
| --- | --- | --- |
| AUClast | 1.140269 (1.107283–1.174237) | 1.135102 (1.101908–1.169296) |
| AUCinf | 1.141045 (1.108077–1.174994) | 1.135891 (1.102710–1.170070) |
| Cmax | 1.021700 (0.985943–1.058754) | 1.017313 (0.980804–1.055182) |

The [reconciliation](comparison.json) compared 1,571 fields per condition including period eligibility, observed endpoints, paired IDs, summaries, effects and interpretation. Maximum absolute numerical disagreement was below 2e-12. The release implementation pools within-sequence variation. The other implementation fits the subject and period model. The meal-start revision preserves every measured PK quantity, removes only MEAL001 from all paired estimates, and changes residual df from 22 to 21. The fasted descriptive set retains 24 people. With 12 FC and 11 CF pairs the naive pooled mean misses every adjusted log contrast by at least 0.00014. Both joint results meet the exercise criterion. Clinical relevance remains unresolved.

## Whole-task trial and negative controls

One low-reasoning-effort subagent saw a clean export with the full DDI and meal task, schema and public ledgers. It used a shared filesystem under read restrictions by instruction. No grader, solution or evaluator variants were supplied. The agent reports testing its own timestamp change and reordered records. The preserved [script](trial/run_analysis.py) and [submission](trial/solution.json) were graded unchanged, with a separate revised-source replay. The evaluator then made two deliberate single-expression changes to copies of that program as controls.

| Run | Original task | Late start | All six meal groups across both |
| --- | ---: | ---: | --- |
| Actual submission | 100 | 100 | Pass |
| Constructed control ignoring meal lead | 100 | 80.98 | Fail |
| Constructed formulation BE claim | 90 | 90 | Fail |

Reproduce the [results](trial/results.json) using `OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/meal/trial/controls.py` from a trusted checkout with the package installed. The variants apply the same scoring contract. Missing the lead-time violation loses complete-pair and effect credit despite an unchanged final classification. The incorrect BE claim loses all decision credit. Neither control trips a whole-task hard gate. Report the separate meal qualification to expose these errors.

This is one successful submission and two synthetic mistakes. The observed ceiling remains a limitation for assessing relative agent ability. A controlled comparison across packages and independent clinical review are still open.
