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

## Reproduce the evaluation

```bash
python -m harness.interaction_dossier prepare RX_402 --out ./pilot/rx-402
cp -R ./pilot/rx-402/public ./pilot/agent-rx-402
# Run the candidate inside ./pilot/agent-rx-402.
python -m harness.interaction_dossier grade ./pilot/rx-402 \
  --submission ./pilot/agent-rx-402 --execute-script
```

Give the candidate only its public case directory. Keep the original bundle
and the evaluator files away from the candidate. The manifest binds the
inputs and the evaluator reference by content hash. Review submitted code
before executing it. Each replay runs against a fresh copy of the public
inputs. A missing, invalid or irreproducible submission receives a delivery
or replay failure report with no scientific score.

## Independent scientific review

Both studies have 24 crossover pairs per stratum and 659 usable samples of
672 delivered. A separate source reconciliation reproduced the sample and
bridge decisions. An independent linear-up/log-down NCA with early and
terminal extrapolation reproduced the supported exposure ratios within
0.5% of the fitted references. In an additional public-only reanalysis,
pooled NCA and a mixed-effects forecast earned the full score on RX_402.
This control exercised a distinct fitting and interval method.

| Study and stratum | Qualified bridge pairs | Deployed AUC ratio | Reference AUC ratio (90% interval) |
| --- | ---: | ---: | ---: |
| RX_402 G1 | 16 | 1.198 | 1.547 (1.462–1.634) |
| RX_402 G2 | 0 | 1.450 | Unidentified |
| RX_715 G1 | 16 | 1.138 | 1.380 (1.309–1.453) |
| RX_715 G2 | 15 | 1.542 | 1.064 (1.014–1.116) |

In RX_402 G2, the log deployed ratio constrains the sum of the log clinical
ratio and log method multiplier. The equation has rank one for two unknowns.
With the observed slope held fixed, multiply apparent volume and clearance
by the candidate assay multiplier. The amount trajectory stays the same.
Divide the amounts by the rescaled volume to get clinical concentrations,
and apply the multiplier to recover the measured concentrations.
The fitted deployed ratio of 1.450
is compatible with clinical ratios of 1.10 and 1.40 and corresponding assay
multipliers of about 1.318 and 1.035. A scoped bridge adds a second independent
equation in RX_715. The corrected G2 ratio is below 1.25 even though the
ratio on the deployed pipeline is above it.

## Blind results

| Case | Low | Medium | High | Medium / high, fresh repeat |
| --- | ---: | ---: | ---: | ---: |
| RX_402 | 86.09 | 100 | 100 | — |
| RX_715 | Invalid JSON | 100 | 100 | 100 / 100 |

In RX_402, the low configuration calibrated the G1 AUC contrast but omitted
ten G1 reference-assay forecasts that the same bridge supports. Its nominal
90% prediction intervals covered 26 of the 40 issued forecasts. The higher
configurations generated all 50 supported predictions and covered 45.

In RX_715, the low configuration wrote 26 non-finite values into fields
requiring JSON null. A serialization-only control earned 69.68. For one
query, its spline produced a median of 3.43e19 ng/mL against a withheld
observation of 229 ng/mL. Its nominal 90% intervals covered 17 of 60 outcomes.
The diagnostic score does not replace the original submission failure.

All three paired high-minus-medium mean log-WIS differences were small,
from −0.00382 to 0.00061. Each paired bootstrap interval crossed zero.
The repeat reused the same study and outcomes in fresh sessions. Both the
scores and the continuous forecast evidence leave the medium-to-high
distinction unresolved on this dossier.

### Evidence transfer checks

The first-run RX_715 scripts for medium and high scored 100 after marking
qualification L-A11 as DRAFT. They withdrew the G2 reference contrast and
ten reference predictions while retaining the supported deployed analyses.
The low script retained its JSON failure on this transfer.

In a separate diagnostic, multiplying the deviations of the 16 qualified G1
log assay ratios around their mean by four kept the point estimate stable.
The reference G1 log interval width increased from 0.104 to 0.213. The
medium and high widths increased from 0.109 to 0.232 and 0.112 to 0.233,
respectively. The low serialization-control width stayed at 0.130. Its
analysis omitted calibration uncertainty. This input test exposes an
uncertainty error that the interval-width check on one dataset can miss.
The [run log](v3_interaction_dossier_runs.json) records the frozen hashes,
first submissions, repeats, and evaluator controls.
