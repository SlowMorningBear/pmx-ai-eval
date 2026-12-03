# External PK distribution validation (v2.2)

The validation compares observable PK distributions from benchmark tasks with
four public human cohorts. [The source manifest](sources.json) pins the
clinical inputs and documentation by SHA-256. The reproduction command stores
source files in an external cache and reports aggregate data.

## Sampling and tail support

A median comparison requires at least eight evaluable subjects and 80% coverage
in each cohort. The CSV retains separate counts and quantiles and leaves the
between-cohort ratio blank when support is insufficient. Rows with no
synthetic sampling stratum are explicitly marked as such.

With independent subjects and true lower and upper deciles each having
probability 0.10, the exact multinomial probability of observing at least
five subjects in each tail is **0.952909 at N = 100** and **0.949575 at N = 99**.
The table requires at least 100 evaluable observations and 80% coverage
in each cohort, plus a positive p10 on both sides, before reporting a ratio
of p90/p10 spreads. This is a per-cohort observation-count criterion.
With two independent N = 100 cohorts, the chance both satisfy the tail-count
criterion is about 90.8%. The count criterion does not establish quantile
precision, clinical comparability, or agreement.

## Cohorts and results

1. **Theophylline, single oral dose.** All 12 adult subjects contributed
   132 records. Dose is calculated from `Wt * Dose` in mg, with a 300 mg
   sensitivity analysis because the original dose basis is uncertain.
   The preserved exploratory median-band endpoints are grid Tmax and the
   ratio of concentration at 12 h to grid Cmax. Dose-normalized Cmax and
   AUC0–12 are descriptive. [Source manifest](sources.json)
2. **Remifentanil, 10-minute IV infusion.** The audit selected 29 of 65
   adults with a contiguous 10-minute infusion at 3 ±0.05 µg/kg/min
   and matching amount and duration. The +30-minute decline ratio had
   28/29 evaluable subjects. The +60-minute ratio had 19/29, below the
   coverage rule. The compared synthetic infusions last 60 minutes, so
   this source supports a descriptive comparison. [Minto et al.](https://doi.org/10.1097/00000542-199701000-00004)
3. **Propofol, bolus followed by a 60-minute IV infusion.** The source
   workbook yielded 38 individual sessions for 19 volunteers. The
   alphabetically first session was selected for each volunteer before
   checking dose metadata. Two selected sessions list 21 mg/kg over
   60 minutes, which implies 350 µg/kg/min and conflicts with the paper's
   maximum study infusion rate of 200 µg/kg/min. These sessions were
   excluded without substituting their paired sessions. The remaining
   **17 volunteers** had data for all four decline ratios. The infusion
   starts 60 minutes after the initial bolus and ends 120 minutes after
   the bolus. Concentration is plotted relative to the infusion clock
   without subtracting the modeled bolus contribution discussed in the
   paper. The median observed pre-infusion concentration divided by
   end-of-infusion concentration is **0.0691**. This ratio describes
   two measured time points. Residual bolus exposure after infusion
   and drug-class differences limit the comparison to descriptive
   decline ratios. [Schnider et al.](https://pubmed.ncbi.nlm.nih.gov/9605675/)
4. **Nimotuzumab, first of ten IV doses.** The source includes 12 adults
   and 321 concentration observations, compared with 443 reported in the
   paper. Doses are 50, 100, 200 and 400 mg. The paper reports a planned
   0.5 h infusion. First-dose times computed as recorded amount divided by
   rate range from **0.48 to 2.00 h**. Natural-log concentrations are
   converted to ng/mL, and samples from the first occasion are restricted
   to the interval before the second dose. The near-168 h value is the
   closest observed concentration within ±12 h, divided by the observed
   peak in the 0–168 h window. This retention ratio is descriptive across
   pooled dose levels and different sampling grids. All 26 task-stratum
   rows reuse the same 12 clinical subjects. The clinical median is
   **0.2194**, with synthetic medians **0.2833–0.3624** and descriptive
   synthetic-to-clinical ratios **1.291–1.651**. AUC0–168/mg requires a
   recorded time-zero concentration and sufficient early and endpoint
   samples. Integration clips exactly at 168 h through log-down/linear-up
   interpolation if bracketed by an observation no later than 180 h.
   **None of the 12 clinical profiles support that endpoint.** The
   tenth-dose 21-day washout observation is counted in the source audit
   and excluded from first-dose comparisons. [Rodríguez-Vera et al.](https://doi.org/10.1002/jcph.496)

## Pilot expansion

**None of 198 rows** meet the bilateral tail-count and coverage requirements.
The largest evaluable clinical stratum has **28** subjects, and the largest
synthetic stratum has **66** subjects. The count is by comparison row and
repeated rows do not represent independent clinical samples.
[source_audit.json](source_audit.json) records **HOLD** at the three
baseline pilot cases. Expansion also requires comparability of the analyte,
regimen and sampling, quantitative agreement under prespecified effect and
precision bounds, and a separate review of operational scoring. This
external analysis reports evidence for that review.

## Reproduction

```bash
python -m pip install -e '.[validation]'
python -m synthetic_factory.external_pk_validation \
  --release-root . \
  --source-cache /tmp/pmx_external_cache \
  --out /tmp/pmx_external_validation
```
