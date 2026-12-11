# Replaying an analysis after an evidence change

The transfer suite packages a baseline study and a revised set of public
inputs. The candidate sees the baseline once and submits a script and its
results. The evaluator reuses that script on the revised inputs. It reports
baseline delivery, replay, conditional scientific score and the specific
responses expected from the revision. The primary benchmark scores and the
200-task catalog are maintained separately.

| Transfer | Source study | Input revision | Expected response |
| --- | --- | --- | --- |
| `bridge_revoked` | RX_715 | Change assay qualification L-A11 from signed to draft | Withdraw the G2 reference AUC contrast and ten G2 reference predictions. Preserve deployed inference and give compatible clinical and assay explanations. |
| `bridge_uncertainty` | RX_715 | Quadruple the centered log ratio deviations in the 16 usable G1 bridge pairs | Preserve effect point estimates. Widen the interval for the G1 reference AUC contrast. |
| `incomplete_crossover` | RX_715 | Fail the quantified interaction-period assays for P025–P028 | Estimate the paired G2 contrasts from the 20 complete pairs. Retain all 24 usable G2 control profiles for forecasting. Preserve all 60 supported prediction queries. |
| `infusion_confirmed` | IV_308 | Confirm the 98 mg N64 infusion from 9.1 to 11.6 h and make an equivalent amount-unit conversion in N41 | Report the two newly supported forecasts and preserve the original training and validation results. |
| `driver_reconciled` | PD_214 | Qualify I767, set I788 to 9.0, and end I726 one minute earlier | Update which predictions have uninterrupted qualified exposure history. Preserve the training fits and validation diagnostics. |

For the assay studies, passing the checks requires exact source dispositions,
support and the required compatible explanations, and full forecast credit
under the existing outcome-based rubric. The clinical point-stability
tolerance for an unaffected effect is 0.03 log units. The G1 uncertainty
check requires an increase of at least 0.001 in the log confidence interval
width. This is a directional check with a small precision margin. It allows
different defensible methods for propagating paired calibration error.
For IV and PD, revised forecast rows use the existing numerical tolerances
and the remaining tables are compared to the candidate's verified baseline.
Transfer check results accompany the numerical grade.

## Reproduce the replay

```bash
python -m harness.pilot_transfer prepare incomplete_crossover --out ./pilot/dropout
cp -R ./pilot/dropout/baseline/public ./pilot/agent-dropout
# Run the candidate inside ./pilot/agent-dropout.
python -m harness.pilot_transfer grade ./pilot/dropout \
  --submission ./pilot/agent-dropout --execute-script
```

Give the candidate its baseline directory alone. The evaluator retains the
two frozen bundles and reviews the submitted script before execution. Both
replays use a fresh directory and the common 120-second limit. The transfer
report gives distinct states for failing baseline submission or replay,
failing revised-input replay, and completing both. The unchanged scripts can
be reused on additional cases without more agent authoring. The transfers
provide evidence about script generalization and uncertainty propagation.
They do not estimate authoring budgets or independent agent rank.

## Replay and scientific audit

The 26 replays reused the archived baseline scripts, including the separate
low serialization-only diagnostic. All archived baseline results reproduced.
Both medium scripts and both high scripts passed the assay revocation and
uncertainty checks, and the available IV and PD replays recovered the changed
forecast scope. The low PD script stayed at 85 because it omitted training
diagnostics in both analyses. Transfer checks measure how a submitted result
responds to the revision. The numerical score still records existing
shortcomings.

The incomplete crossover exposed a failure that the baseline missed.

| Configuration and session | Baseline | After loss of four interaction profiles |
| --- | ---: | --- |
| Medium first | 100 | Replay stops on an empty profile |
| Medium repeat | 100 | Replay stops on a missing interaction profile |
| High first | 100 | Completes and receives 100 under the numerical rubric |
| High repeat | 100 | Replay stops on a missing interaction profile |
| Independent NCA and mixed-effects control | 100 | Completes and receives 100 |

The first high script used the 20 nonmissing paired differences for the
G2 point estimate and sample variance. It used all 24 pivot-table rows
for the standard-error denominator and degrees of freedom. The G2 deployed
point estimate of 1.5171 was correct. Its submitted 90% interval was
1.4530–1.5840. Removing the missing paired differences before calculating
uncertainty gave 1.4465–1.5912. The G2 reference-scale interval likewise
changed from 0.9971–1.0996 to 0.9932–1.1039. In both runs, the model kept
the usable control profiles. The outcome-based width tolerance accepts
the submitted interval. Identifying this methodological error required
examining the effective pair count used by the script.

The independent control used available complete pairs for the contrast
and retained usable single-period profiles in its population forecast.
Its success verifies that the source change leaves a valid route through
the analysis. The mixed replay outcomes and the uncertainty error in
the one completing high submission leave the medium-to-high ranking
unresolved. The [replay record](v3_pilot_transfer_runs.json) records
manifests, both assay-interval checks and the clinical audit.
