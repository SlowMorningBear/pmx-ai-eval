# External PK distribution validation (v2.2)

This validation compares observable individual PK distributions from `pmx-ai-eval`
tasks against four pinned public human clinical cohorts. Raw third-party clinical
files are never committed to this repository; `sources.json` pins exact public
URLs and SHA-256 checksums, and `synthetic_factory/external_pk_validation.py`
verifies hashes against a local cache outside the release.

## Tail-distribution sample-size gate (`N >= 100`)

Evaluating outer-decile spread (`p90 / p10`) requires observing enough subjects
in both tails. Under the exact multinomial distribution `(0.10, 0.80, 0.10)`,
the smallest cohort size achieving at least 95% joint probability of observing
at least 5 evaluable subjects in both the lower decile and the upper decile is
**`N = 100`** (`P = 0.952909`; `N = 99` gives `0.949576`; the earlier pilot
placeholder `N = 20` gave `0.00077`). Every comparison in `comparisons.csv`
therefore requires `n_evaluable >= 100` and `>= 80%` coverage in both cohorts
before `both_tails_n_ge_100` is true.

## Pinned external cohorts and prespecified inclusion rules

1. **Oral small molecule (`medicaldata::theoph`)** — 12 adult subjects (132 rows).
   Primary dose computed as `Wt * Dose` (mg), with a fixed 300 mg sensitivity
   check because the original clinical dose basis is uncertain. Supports
   exploratory median-band shape checks (`grid_tmax_h`, `c12_over_grid_cmax`)
   for `D1` `1cpt_linear_oral` tasks; scale metrics (`grid_cmax_per_mg`,
   `grid_auc_0_12_per_mg`) are descriptive only.
2. **Short IV infusion (`nlme::Remifentanil`, Minto et al. 1997)** — 29 of 65
   adults selected (1,016 rows) with contiguous 10-minute constant-rate IV
   infusions at `3 +/- 0.05 ug/kg/min` whose `Amt` and `Rate` reconcile within
   0.01 min. Compared against `D1` `2cpt_iv_infusion` (60-min infusion) tasks:
   `+30 min` post-EOI (`28/29` evaluable) is descriptive only due to the
   10-min vs. 60-min infusion mismatch; `+60 min` post-EOI (`19/29 = 65.5%`)
   fails the 80% coverage gate (`INSUFFICIENT_SAMPLING_OR_N`).
3. **Matched 60-minute IV infusion (`Schnider 1998`, Open Systems Pharmacology
   `ObsDataPK_OSP.xlsx`)** — `Study == 'Schnider 1998'`, `AvgType == 'individual'`,
   `Route == 'IV'`, `Infusion duration [min] == '0.33 + 60'`, deduplicated to
   1 profile per unique subject (lexicographically first session `'a'`, `N = 19`
   independent adults, 436 rows). Isolating the 60-minute constant-rate infusion
   segment (`Time >= 60 min`, EOI at `120 min`) achieves `19/19 (100%)` coverage
   across `+30`, `+60`, `+120`, and `+180 min` post-EOI decline ratios,
   eliminating the infusion-duration mismatch (`c30min_over_c_eoi` ratio drops
   from `31.5x` on Remifentanil to `4.75x` on Schnider 1998). Endpoints remain
   `DESCRIPTIVE_COMPARISON` because the 60-min infusion follows a 20-second
   bolus (median pre-infusion carryover `6.57%` of `C_EOI`) and propofol is a
   fast-distributing 3-compartment anesthetic.
4. **Human monoclonal antibody longitudinal cohort (`nlmixr2data::nimoData`,
   Rodriguez-Vera et al. 2015)** — all `N = 12` adult breast cancer patients
   (3 each at 50, 100, 200, and 400 mg weekly IV infusions over 10 occasions;
   120 doses, 321 concentration observations up to 2,252.34 h; natural-log
   concentrations converted via `exp(DV) * 1000` to ng/mL). Compared against
   all 13 `D6` `mab_tmdd_time_varying_cl` IV tasks (`RICH` and `SPARSE`):
   - `c168_over_cmax` (7-day retention ratio, Occasion 1, `12/12 = 100%`
     evaluable): **26/26** comparisons fall `WITHIN_PILOT_MEDIAN_BAND`
     (`0.5-2.0x`; synthetic median `~0.294-0.312` vs. clinical `0.2194`,
     ratio `~1.34-1.42x`).
   - `cmax_per_mg` and `auc_0_168_per_mg`: `DESCRIPTIVE_COMPARISON` because
     nimotuzumab exhibits nonlinear EGFR-mediated TMDD across 50-400 mg,
     uses ~0.5 h weekly infusions, and the distributed table contains 321 of
     443 observations reported in the original publication.
   - `c504_over_cmax` (21-day washout on Occasion 10 within `504 +/- 24 h`):
     only `1/12` clinical subjects meets the window (`INSUFFICIENT_SAMPLING_OR_N`).

## Pilot-expansion gate status (`HOLD`)

Across all **224** external comparisons (`theophylline`, `remifentanil`,
`schnider_propofol_60min`, and `nimotuzumab`), **0/224** meet the prespecified
`N >= 100` tail-distribution threshold (maximum external evaluable `N = 28`).
Per the prespecified gating rule, `source_audit.json` records
`pilot_expansion_gate.decision = "HOLD_AT_3_BASELINE_CASES"`, and the
operational reconciliation pilot remains at its 3 baseline cases until
publicly downloadable `N >= 100` human cohorts are verified.

## Reproduction

```bash
python3 -m synthetic_factory.external_pk_validation \
  --release-root . \
  --source-cache /tmp/pmx_external_cache \
  --out docs/calibration/external_v22
```
