# Open-method clinical interaction dossier

The dossier tests whether an agent can estimate an IV drug interaction when
treatment and laboratory pipeline are associated. The agent sees source
records, the analysis target and the study's decision limits. It chooses its
model and uncertainty method. Two matched fictional studies vary the evidence
that connects the deployed assay pipeline to the reference method. The
dossier is outside the 200-task catalog.

A ratio observed with the deployed pipeline can be estimable in a stratum
whose reference-method interaction is unidentified. In that stratum, an
unknown treatment-specific recovery multiplier can offset a change in clinical
exposure. Verified comparisons on the same qualified aliquot can identify a
method multiplier for an applicable population. Scope must be checked for each
contrast and prospective query. The paired trials test when an agent preserves
what the study does support while recognizing the unresolved conclusion.

## Frozen evaluation plan

The two case-level public exports, reference calculations, withheld outcomes
and scoring rules are fixed before grading agents. Two higher configurations
each receive both studies in fresh, directory-separated sessions. A repeat on
RX_715 is designated in advance for each higher configuration. The lower
configuration receives both studies for exploratory comparison. All agents use
the same task instructions and packages. Replay has a common 120-second limit.
Internal authoring token counts are unavailable. The experiment can reveal
specific differences on these studies. A broader ordering would require more
families and controlled authoring budgets.

| Criterion | Points |
| --- | ---: |
| Source sample dispositions and harmonized values | 15 |
| Eligibility of the assay bridge records | 10 |
| Supported and unsupported decisions by estimand and query | 15 |
| Clinical effect and confidence interval | 20 |
| Prediction and predictive interval on independent observations | 30 |
| Two compatible explanations when the effect is unidentified | 10 |

The effect score gives 65% to log-ratio accuracy and 35% to the confidence
interval. Absolute log error through 0.06 earns full point-estimate credit
and decreases linearly to zero at 0.20. Interval credit allows widths from
0.5 to 2.5 times the paired reference interval on the log scale and checks
whether the interval reaches the simulated ratio within a 0.03 log margin.
This width check allows analytic and resampling approaches. It does not
estimate repeated-sample confidence coverage.

The forecast score uses the mean log-scale weighted interval score (WIS) for
the median and central 90% interval. The interval score adds its width and
twenty times the distance outside its limits. WIS weights the absolute median
error by 0.5 and the interval score by 0.05, then divides by 0.55. Each missing
prediction contributes the zero-credit loss. Full credit allows the larger
of 1.15 times the reference loss and the reference loss plus 0.01 log units.
Credit declines linearly to zero at the larger of 3 times reference loss and
reference loss plus 0.25. Report raw WIS and coverage as well as the score.
An exploratory paired bootstrap of per-person loss differences reports
uncertainty in the comparison of the two higher configurations.

The script must regenerate its structured outputs. The scientific narrative
is reviewed separately for the link between assay evidence and conclusions.
Alternative fitting and uncertainty methods can earn full numerical credit.
