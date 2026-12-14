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
