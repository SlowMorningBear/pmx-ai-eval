# Prospective forecast audit for 082 and 085

This is a synthetic exercise about decisions under conditional parameter uncertainty. The equations, calibration ledgers, error models, grid, threshold of 3.84 deviance units, old targets and clinical case remain fixed. Use continuous states across every change, including overlaps. The additional unitless exposures are challenges to the model within the range of calibration levels. They have no clinical dose interpretation.

## Frozen schedule designs

Each pair redistributes the same exposure integral. Independent trajectories use half-open windows. Add the active levels. At a shared boundary the state is continuous.

| Case and unit | Schedule | Windows written as start, end, level | Audit times for both schedules |
| --- | --- | --- | --- |
| 082 hours | EXTENDED | (0,18,1.2) | 3, 6, 12, 18, 21, 30, 48 |
| 082 hours | RECHALLENGE | (0,6,1.8), (12,18,1.8) | same |
| 085 days | MAINTENANCE | (0,24,1.2) | 6, 12, 18, 24, 30, 36, 42 |
| 085 days | BOOST | (0,18,1.2), (6,12,1.2) | same |

The paired area is 21.6 level-hours or 28.8 level-days. The overlap in BOOST checks whether the solver adds simultaneous inputs. No new schedule can influence calibration. Preserve the old prediction table. For each additional schedule, time and model output, report the envelope of conditional means over **joint** accepted fits, the grid values realizing both limits and a separate releasable best-fit estimate. Keep diagnostic limits even for withheld estimates. Record every grid fit, including rejected fits, with its two fitted coefficients, deviance and inclusion. Break ties by lower grid value.

## Decision rules before computation

For each new schedule and time, qualify a mean when the unrounded absolute width is at most one nominal early observation SD for that output. Both schedules use the same threshold to avoid favoring either design. The model-only less-responsive fraction uses a ten percentage point budget. These fixed training tolerances are neither clinical importance thresholds nor prediction intervals for future observations.

| Model | Output | Allowed width |
| --- | --- | --- |
| 082 | upstream_ratio | 0.070 |
| 082 | downstream_ratio | 0.078 |
| 085 | tumor_burden_ratio | 0.102 |
| 085 | response_biomarker_ratio | 0.123 |
| 085 | less_responsive_fraction | 0.100 |

Repeat after removing every calibration observation after hour 10 or day 13, including censored results. Refit the full grid, including at the boundaries. A boundary alone never vetoes a forecast. If calibration fails the existing sufficiency check or any fit fails, retain keys and null every new result, with a distinct unavailable decision. A qualified forecast can change in either direction on refit. Audit all transitions, including unchanged decisions. Also retain the existing 082 extreme loss control.

## Acceptance tests

Use an independently coded integrator and optimizer with tighter tolerances. Require identical retained sets and decisions, objective agreement within 0.0001, parameters and means within 0.00005 in absolute units, and investigate any near ties or threshold instability. Check unchanged original outputs and held-out isolation. Count errors under best-only, coordinate-wise parameter boxes, blanket withholding and stale replay. If partial loss never separates supported from unsupported forecasts, retain that negative finding. Any additional control must be disclosed as exploratory. Freeze before running the new forecasts and keep both original and revised receipts.
