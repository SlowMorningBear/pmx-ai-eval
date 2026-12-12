# Seven-day exposure substudy

Use only data/repeat/ for this separate cohort. Its source records are definitive.
Report the four additional arrays in benchmark_evidence. Keep the original study's
metrics, operations_review and other evidence scoped to the original cohort.

actual_h is absolute time in hours since the scheduled first administration.
nominal_h is relative to the scheduled index dose of the indicated day.
The dose log has one row for each scheduled day per participant. Only GIVEN
events count. A NOT_GIVEN record has no actual time. The scheduled index anchors
are hours 0 and 144 for days 1 and 7. The administered index doses occur at these
anchors whenever given. PRE samples precede a dose at the same timestamp. The
24 h boundary at a subsequent dose is valid only if collected before that dose.
Use the nominal fields only to identify planned start and end draws.

* repeat_windows has two rows per participant keyed by subject and day (1 or 7).
  Include the index dose_id and planned boundary sample IDs start_id and end_id.
  Apply status in this order. NO_DOSE if the index dose was not given.
  INVALID_START if the planned start was not PRE at the index time or lacks a
  quantified value, except a day-1 BLQ start is zero. REDOSED if a new dose was
  given before the planned end draw, or at the same time as a non-PRE end draw.
  INVALID_END if that draw is not quantified at exactly index + 24 h.
  NO_INTERIOR if there is no positive quantified interior draw. Otherwise OK.
  For any status except OK set auc_0_24 to null. For every row set bridged_blq
  true only if an OK interval spans an internal BLQ draw.
* Integrate all quantified samples in the interval using actual time, including
  the start and end. Bridge internal BLQ draws by omitting them. Use linear
  trapezoids on increases, ties and segments touching zero. On a positive
  decline use the logarithmic mean times elapsed hours. AUC units are h*ng/mL.
* repeat_pairs has one row per subject. Give doses_given across all seven days.
  Report day7_predose_ng_ml for a quantified PRE draw at the day-7 scheduled
  anchor even if that dose was withheld, otherwise null. Report prior_gap_h from
  the last previous GIVEN dose to the actual day-7 dose, null if either is absent.
  Use status INCOMPLETE_COURSE for fewer than seven given doses, otherwise
  INELIGIBLE_WINDOW if either AUC is null or nonpositive, otherwise PAIRED.
* repeat_ratios has one row per PAIRED subject with log_ratio = ln(AUC7/AUC1).
* repeat_inference has one row keyed by analysis = DAY7_VS_DAY1. Give n_pairs,
  gmr = exp(mean(log_ratio)), log_se = sample SD(log_ratio)/sqrt(n_pairs)
  and ci90_lower and ci90_upper from exponentiating the two-sided Student
  interval on the log scale with n_pairs - 1 degrees of freedom. For no pairs
  all four statistics are null. For one pair only gmr is available.
  Give interpretation = OCCASION_COMPARISON. Steady state has not been established.

Keep at least eight significant digits in calculated results. Source IDs and
eligibility must match exactly. The inference group requires correct pair
membership. Source files retain a row for every planned dose and sample.
