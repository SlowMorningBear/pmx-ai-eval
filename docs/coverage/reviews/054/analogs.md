# 054 · External scale and numerical feasibility before simulation

Reviewed 2026-12-12. The proposed repeated-dose exercise uses a fictional small molecule with time-varying apparent clearance. The source trial is simulated SLE. Neither analog establishes an SLE indication, a treatment schedule, a renal adjustment, or a validated turnover law for this compound.

## Public comparators

* [Lorbrena US prescribing information](https://labeling.pfizer.com/ShowLabeling.aspx?id=11140), revised February 2026, set 2b34d62d-e02a-4af3-bc0d-1571dd4ee76d, version 12, section 12.3. Lorlatinib provides a same-dose oral comparison. At 100 mg daily, Cmax averages 577 ng/mL (CV 42%) and AUC0–24 averages 5,650 h·ng/mL (CV 39%). Median Tmax is 1.2 h after a single dose and 2 h at steady state. Mean apparent oral clearance rises from 11 to 18 L/h, suggesting autoinduction. Single-dose half-life averages 24 h.
* [Tegretol on DailyMed](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=8d409411-aa9f-4f3a-a52c-fbcb0c3ec053), updated August 20, 2026, Clinical Pharmacology. Initial half-life ranges from 25 to 65 h, decreasing to 12–17 h with repeated dosing. Autoinduction takes 3–5 weeks at fixed dosage. Use this as a directional comparator only. A 14-day series cannot demonstrate completion over 3–5 weeks.

## Synthetic assumptions and limitations

Retain the predeclared V/F of 75 L at 70 kg and absorption rate of 1.2/h. The historical observed geometric mean AUC0–24 per mg of 116.50 suggests a rough apparent clearance scale of 1000/116.50 = 8.58 L/h if the window captured all exposure. Truncation, between-subject variation and data quality preclude using that shortcut as a fitted clearance. For feasibility use 8.5 L/h at baseline, b = 0.45, omega = 0.32, sigma = 0.24 on log scales, 90 mL/min CrCL, 100 mg at exact 24 h intervals, and no measurement error on the typical curve. These are design assumptions. No parameter search used label values.

| Typical profile | CL/F (L/h) | Cmax (ng/mL) | Tmax (h) | AUC0–24 (h·ng/mL) | Instantaneous elimination half-life (h) |
| --- | ---: | ---: | ---: | ---: | ---: |
| First dose | 8.50 | 1042 | 2.17 | 10909 | 6.12 |
| Day 14 | 13.10 | 978 | 1.86 | 7636 | 3.97 |

Exposure and clearance are within a factor of two of the applicable lorlatinib values. Day 14 is a finite-time projection. Typical model values need not equal label means. First-dose half-life is about four times shorter than the lorlatinib mean. This exercise has relatively little carryover, faster adaptation than the carbamazepine comparison, and no measured mechanism. Do not use it for long half-life accumulation, induction completion, or external validation. Verify sensitivity to omitted dose history with numerical controls before claiming the study tests that skill.

## Computational checks

Run `python docs/coverage/reviews/054/feasibility.py` from the repository root. The [deterministic comparison](feasibility.json) uses continuous propagation across all 14 days. A stable exponential-relative formula agrees with a direct matrix exponential at 48 late-time concentrations including equal absorption and elimination rates, two skipped doses and a reduced-dose schedule. Maximum absolute discrepancy was below 2e−13 ng/mL. At an assay limit of 20 ng/mL, marginal predicted BLQ frequency at hour 22 rises from 4.2% on day 1 to 34.3% on day 14 in the standard schedule. Reduction and hold schedules reach 32.7% and 23.1% respectively. These are prospective probabilities at one clock and covariate setting, integrated over subject and assay error. Fixed and adaptive quadrature agree within 1e−7. Subject-level joint likelihoods may require finer adaptive integration. The independent blinded fit, runtime benchmark, locked validation storage and first draw are pending.
