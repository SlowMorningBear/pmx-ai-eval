## Retained PK records and sensitivity analysis

The work is an agent evaluation. Keep the delivered concentrations and recorded
times as reported for the primary analysis unless separate source evidence
supports a correction or an exclusion. A terminal rise alone cannot confirm a
sample mix-up, assay failure, or physiologic rebound. Report unresolved findings
in `pk_tail_review`, separately from `data_exclusion_log`. Give a brief
data-based rationale and use `RETAIN_AND_REVIEW`. Analyze all periods for
this supplemental screen, even if the main analysis uses period 1.

Use quantifiable, positive post-dose samples with positive recorded and nominal
elapsed times, grouped by subject and period. Report these benchmark signals:

- `SAMPLE_ORDER_INVERSION`: consecutive eligible samples sorted by nominal
  time (recorded time breaks ties) where nominal time increases but recorded
  time goes backward.
- `POST_PEAK_RISE`: consecutive eligible samples sorted by recorded time
  (nominal time breaks ties). Require positive elapsed duration, the earlier
  sample strictly after the earliest recorded maximum, a later concentration
  at least 1.5 times the earlier value, and an increase of at least the
  larger of the LLOQ and 2% of that profile's maximum. Use the nominal times to
  identify the earlier and later records in the order used by the signal.

For profiles with a `POST_PEAK_RISE`, calculate linear-up/log-down tail AUC
over the same recorded window from the earliest observed maximum to the last
quantifiable sample. In the sensitivity copy only, cap each flagged later
concentration at its observed preceding concentration. Use the original
preceding value when more than one consecutive interval is flagged. Report
the number of paired profiles and the two geometric means in h·ng/mL.
Use null AUC means when no profiles qualify. This fixed comparison measures
the impact of a scenario and leaves the primary data and estimates intact.

Apply the adjudicated exclusions in `data/sample_adjudication.csv` before screening unresolved observations or computing the tail sensitivity. The reported source records remain unchanged.

Assay LLOQ: 0.5 ng/mL.
