"""Standalone reference. Run with the exported task inputs."""

from __future__ import annotations
import numpy as np
import pandas as pd
import math
from dataclasses import asdict, dataclass
from typing import Iterable, Literal, Mapping
from scipy.stats import t
from hashlib import sha256
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.stats import binomtest
import json
from pathlib import Path
from scipy.special import log_ndtr

def standardize_records(frame):
    mapping = {
        "Subj_Identifier": "USUBJID", "Period_Num": "PERIOD",
        "Trt_Arm_Raw": "TRT", "Nom_Hr": "NOMTIME", "Act_Time_hr": "TIME",
        "Dose_mg_Raw": "AMT", "Ev_Flag": "EVID", "Mdv_Flag": "MDV",
        "CONC_ng_mL": "DV", "LLOQ_Flag_Raw": "BLOQ",
        "BodyWt_kg": "WT", "CrCL_mL_min": "CRCL", "Age_Yrs": "AGE",
    }
    data = frame.rename(columns=mapping).copy()
    token = data["DV"].astype("string").str.strip().str.upper()
    token_blq = token.isin(["BLQ", "BQL", "ND", "-99", "-99.0"]) | token.str.startswith("<", na=False)
    data["BLOQ"] = (data["BLOQ"].eq(1) | token_blq).astype(int)
    data["DV"] = pd.to_numeric(data["DV"], errors="coerce").where(data["BLOQ"].eq(0))
    return data

def log_auc(times, values):
    first, last = values[:-1], values[1:]
    decreasing = (last < first) & (last > 0)
    means = (first + last) / 2
    means[decreasing] = (first[decreasing] - last[decreasing]) / np.log(first[decreasing] / last[decreasing])
    return float(np.dot(np.diff(times), means))

def _until_window(times, values, window):
    if len(times) < 2 or times[-1] < window or times[0] != 0:
        return np.nan
    j = int(np.searchsorted(times, window))
    if times[j] == window:
        return log_auc(times[:j + 1], values[:j + 1])
    delta = (window - times[j - 1]) / (times[j] - times[j - 1])
    first, last = values[j - 1], values[j]
    c_window = first * (last / first) ** delta if 0 < last < first else first + delta * (last - first)
    return log_auc(np.r_[times[:j], window], np.r_[values[:j], c_window])

def summarize_exposure(profile, window, follow_up):
    # Tied analysis times are averaged explicitly, with raw row count retained.
    x = profile[["TIME", "DV", "BLOQ"]].copy()
    x = x.loc[x["TIME"].ge(0) & np.isfinite(x["TIME"])]
    first_positive = x.loc[x["DV"].gt(0) & x["TIME"].gt(0), "TIME"].min()
    x.loc[x["BLOQ"].eq(1) & x["TIME"].lt(first_positive), "DV"] = 0
    sample = x.dropna(subset=["DV"]).groupby("TIME", sort=True)["DV"].mean()
    if not follow_up and 0 not in sample.index:
        sample.loc[0] = 0.0
        sample = sample.sort_index()
    post = sample.loc[sample.index > 0]
    times = sample.index.to_numpy(float)
    concentrations = sample.to_numpy(float)
    peak = float(post.max()) if len(post) and post.max() > 0 else np.nan
    last_auc = log_auc(times, concentrations) if len(times) >= 2 and times[0] == 0 else np.nan
    aft = _until_window(times, concentrations, window)
    terminal = post.loc[(post.index > post.idxmax()) & post.gt(0)].iloc[-3:] if np.isfinite(peak) else post.iloc[:0]
    extrapolated = np.nan
    rate = np.nan
    frac = np.nan
    if len(terminal) == 3 and np.isfinite(last_auc):
        ts = terminal.index.to_numpy(float)
        log_cs = np.log(terminal.to_numpy(float))
        centered = ts - ts.mean()
        slope = np.dot(centered, log_cs - log_cs.mean()) / np.dot(centered, centered)
        resid = log_cs - (log_cs.mean() + slope * centered)
        variance = float(np.var(log_cs))
        if slope < 0 and variance > 0 and 1 - float(np.mean(resid ** 2)) / variance >= .8:
            rate = -float(slope)
            tail = float(terminal.iloc[-1]) / rate
            frac = tail / (last_auc + tail)
            if 0 < tail and frac <= .2 and not follow_up:
                extrapolated = last_auc + tail
    return {
        "CMAX": peak, "TMAX_H": float(post.idxmax()) if np.isfinite(peak) else np.nan,
        "AUCLAST": last_auc, "AUC_FIXED": aft, "AUCINF": extrapolated,
        "LAMBDA_Z_H": rate, "EXTRAPOLATED_FRACTION": frac,
        "PREDOSE": float(sample.get(0, np.nan)),
        "N_QUANTIFIABLE_POSTDOSE": int(post.gt(0).sum()),
    }

def assemble_analysis(data, assignment, doses, resolution, plan):
    key = ["USUBJID", "PERIOD"]
    observed = data.loc[data["EVID"].eq(0)].copy()
    observed["SOURCE_ROW"] = observed.index.to_numpy() + 2
    source = assignment.merge(doses, on=key, validate="one_to_one")
    joined = observed.merge(source, on=key, how="left", validate="many_to_one", indicator=True, suffixes=("_REPORTED", ""))
    if not joined["_merge"].eq("both").all():
        raise ValueError("Observation without matching assignment and administration")
    joined = joined.drop(columns="_merge")
    reject = resolution.loc[resolution["DECISION"].eq("EXCLUDE_SAMPLE"), key + ["NOMTIME"]].drop_duplicates()
    rejected = pd.MultiIndex.from_frame(joined[key + ["NOMTIME"]]).isin(pd.MultiIndex.from_frame(reject))
    joined["SAMPLE_DISPOSITION"] = np.where(rejected, "SOURCE_CONFIRMED_EXCLUDE", "RETAIN")
    joined["RECORDED_SAMPLE_TIME_H"] = joined["DOSE_START_H"] + joined["TIME"]
    rows = []
    use_period = plan["regimen"] == "repeat_dose"
    relevant_period = joined["PERIOD"].isin([1, 2] if plan["domain"] == "D5" else [1])
    for (subject, period), grp in joined.loc[~rejected & relevant_period].groupby(key, sort=True):
        summary = summarize_exposure(grp, plan["exposure_window_h"], use_period and period > 1)
        facts = grp.iloc[0]
        extra = {}
        for col in ("WT", "CRCL", "ORGAN_GROUP", "CHILD_PUGH_SCORE", "PED_COHORT", "ADA_STATUS", "ASSIGNED_DOSE_LEVEL"):
            if col in facts:
                extra[col] = facts[col]
        rows.append({
            "USUBJID": subject, "PERIOD": int(period), "TRT": facts["ASSIGNED_TREATMENT"],
            "SEQUENCE": facts["SEQUENCE"], "COHORT": facts["ANALYSIS_COHORT"],
            "PRESCRIBED_DOSE_MG": facts["PRESCRIBED_DOSE_MG"],
            "AMT": facts["ADMINISTERED_DOSE_MG"], **extra, **summary,
        })
    profiles = pd.DataFrame(rows)
    modified = source["PRESCRIBED_DOSE_MG"].ne(source["ADMINISTERED_DOSE_MG"])
    training = source.loc[source["ANALYSIS_COHORT"].eq("EXPLORATORY_LEAD_IN")]
    primary = profiles.loc[profiles["COHORT"].ne("EXPLORATORY_LEAD_IN")].copy()
    accounting = {
        "n_assigned_subjects": int(source["USUBJID"].nunique()),
        "n_randomized_subjects": int(source.loc[source["ANALYSIS_COHORT"].eq("RANDOMIZED"), "USUBJID"].nunique()),
        "n_exploratory_subjects": int(training["USUBJID"].nunique()),
        "n_documented_dose_modifications": int(modified.sum()),
        "n_confirmed_samples_excluded": int(rejected.sum()),
        "n_assigned_treatment_discrepancies": int(joined["TRT"].ne(joined["ASSIGNED_TREATMENT"]).sum()),
        "n_primary_evaluable_first_period_auc_window": int(primary.loc[primary["PERIOD"].eq(1), "AUC_FIXED"].notna().sum()),
        "n_primary_evaluable_first_period_cmax": int(primary.loc[primary["PERIOD"].eq(1), "CMAX"].notna().sum()),
    }
    return joined, profiles, primary, accounting

def gmean(series):
    valid = np.asarray(series.dropna(), dtype=float)
    valid = valid[np.isfinite(valid) & (valid > 0)]
    return round(float(np.exp(np.log(valid).mean())), 6) if valid.size else None

def finite_ratio(numerator, denominator):
    return round(numerator / denominator, 6) if numerator is not None and denominator else None

def _quantifiable_pk(data):
    """Select observed, quantifiable post-dose records and preserve source row IDs."""
    sample = data.loc[
        data["EVID"].eq(0) & data["BLOQ"].eq(0) & data["NOMTIME"].gt(0) & data["TIME"].gt(0),
        ["USUBJID", "PERIOD", "NOMTIME", "TIME", "DV"],
    ].copy()
    sample["DV"] = pd.to_numeric(sample["DV"], errors="coerce")
    return sample.loc[np.isfinite(sample["DV"]) & sample["DV"].gt(0)]

def _tail_auc(times, concentrations):
    left, right = concentrations[:-1], concentrations[1:]
    means = (left + right) * 0.5
    declining = right < left
    means[declining] = (left[declining] - right[declining]) / np.log(left[declining] / right[declining])
    return float(np.dot(np.diff(times), means))

def review_pk_tails(data, lloq):
    """Flag reproducible observed signals and compare paired fixed-window tail AUCs.

    The review is a benchmark screening exercise. The available records cannot
    establish whether any specific signal is due to sample handling or physiology.
    """
    sample = _quantifiable_pk(data)
    keys = ["USUBJID", "PERIOD"]
    nominal = sample.sort_values(keys + ["NOMTIME", "TIME"], kind="stable")
    previous = nominal.groupby(keys, sort=False)[["NOMTIME", "TIME"]].shift()
    inverted = nominal["NOMTIME"].gt(previous["NOMTIME"]) & nominal["TIME"].lt(previous["TIME"])
    findings = []
    for (subject, period, earlier, later) in zip(
        nominal.loc[inverted, "USUBJID"], nominal.loc[inverted, "PERIOD"],
        previous.loc[inverted, "NOMTIME"], nominal.loc[inverted, "NOMTIME"],
    ):
        findings.append({
            "usubjid": str(subject), "period": int(period),
            "earlier_nominal_h": float(earlier), "later_nominal_h": float(later),
            "signal": "SAMPLE_ORDER_INVERSION", "action": "RETAIN_AND_REVIEW",
            "rationale": "Recorded elapsed times reverse the order of adjacent scheduled samples; source times are unverified.",
        })

    actual = sample.sort_values(keys + ["TIME", "NOMTIME"], kind="stable")
    groups = actual.groupby(keys, sort=False)
    preceding = groups[["TIME", "DV", "NOMTIME"]].shift()
    peak = groups["DV"].transform("max")
    peak_clock = actual["TIME"].where(actual["DV"].eq(peak)).groupby(
        [actual["USUBJID"], actual["PERIOD"]], sort=False
    ).transform("min")
    # Exclude the first descending interval and require a material absolute change.
    apparent_rise = (
        preceding["TIME"].gt(peak_clock) & actual["TIME"].gt(preceding["TIME"])
        & actual["DV"].ge(1.5 * preceding["DV"])
        & actual["DV"].sub(preceding["DV"]).ge(np.maximum(lloq, .02 * peak))
    )
    observed_auc, sensitivity_auc = [], []
    if apparent_rise.any():
        affected = actual.loc[apparent_rise, keys].drop_duplicates()
        affected_index = pd.MultiIndex.from_frame(affected)
        actual_index = pd.MultiIndex.from_frame(actual[keys])
        tail = actual.loc[actual_index.isin(affected_index) & actual["TIME"].ge(peak_clock)].copy()
        tail["sensitivity_dv"] = tail["DV"].where(~apparent_rise.loc[tail.index], preceding.loc[tail.index, "DV"])
        for _, profile in tail.groupby(keys, sort=False):
            times = profile["TIME"].to_numpy(float)
            observed_auc.append(_tail_auc(times, profile["DV"].to_numpy(float)))
            sensitivity_auc.append(_tail_auc(times, profile["sensitivity_dv"].to_numpy(float)))

    for (subject, period, earlier, later) in zip(
        actual.loc[apparent_rise, "USUBJID"], actual.loc[apparent_rise, "PERIOD"],
        preceding.loc[apparent_rise, "NOMTIME"], actual.loc[apparent_rise, "NOMTIME"],
    ):
        findings.append({
            "usubjid": str(subject), "period": int(period),
            "earlier_nominal_h": float(earlier), "later_nominal_h": float(later),
            "signal": "POST_PEAK_RISE", "action": "RETAIN_AND_REVIEW",
            "rationale": "Quantifiable concentrations rise materially after the observed peak; the record alone does not resolve the cause.",
        })

    findings.sort(key=lambda f: (
        f["usubjid"], f["period"], f["signal"], f["earlier_nominal_h"], f["later_nominal_h"],
    ))
    return {
        "findings": findings,
        "sensitivity": {
            "n_profiles": len(observed_auc),
            "observed_tail_auc_gmean_h_ng_ml": round(float(np.exp(np.log(observed_auc).mean())), 4) if observed_auc else None,
            "capped_tail_auc_gmean_h_ng_ml": round(float(np.exp(np.log(sensitivity_auc).mean())), 4) if sensitivity_auc else None,
        },
    }

Sequence = Literal['RT', 'TR']

TreatmentRole = Literal['R', 'T']

StudyDesign = Literal['be', 'ddi', 'food_effect']

Endpoint = Literal['auc', 'cmax']

Bounds = Mapping[Endpoint, tuple[float, float]]

@dataclass(frozen=True)
class CrossoverProfile:
    """A protocol-eligible period with its positive AUC and Cmax."""

    subject_id: str
    sequence: Sequence
    period: Literal[1, 2]
    treatment: TreatmentRole
    auc: float
    cmax: float

@dataclass(frozen=True)
class ExposureRatio:
    gmr: float
    ci90_lower: float
    ci90_upper: float
    period2_vs_period1_ratio: float
    within_subject_cv: float

@dataclass(frozen=True)
class CrossoverAnalysis:
    design: StudyDesign
    auc: ExposureRatio
    cmax: ExposureRatio
    n_rt: int
    n_tr: int
    residual_df: int
    auc_bounds: tuple[float, float] | None
    cmax_bounds: tuple[float, float] | None
    be_criteria_met: bool | None
    ddi_no_effect: bool | None
    food_effect_no_effect: bool | None

    def to_dict(self) -> dict:
        """Return the estimates, analysis counts, bounds and decision for JSON output."""
        return asdict(self)

def analyze_crossover(
    profiles: Iterable[CrossoverProfile],
    *,
    design: StudyDesign,
    bounds: Bounds | None = None,
) -> CrossoverAnalysis:
    """Estimate T/R ratios and 90% CIs under a no-carryover 2×2 model.

    Role T is the test product, precipitant condition, or fed condition. Role
    R is the matched reference condition. The caller supplies the prespecified
    analysis set and the chosen positive exposure endpoints for both periods.
    Validate complete pairs explicitly, including sequence and treatment order.

    Conventional average BE uses 0.80–1.25 bounds for both endpoints. DDI and
    food-effect studies produce a no-effect decision only if the protocol
    supplies endpoint-specific bounds. A false value means the intervals did
    not establish the prespecified criterion. Study interpretation can depend
    on the formulation, washout, exposure–response and intended use.
    """
    if design not in ('be', 'ddi', 'food_effect'):
        raise ValueError(f'Unknown crossover design: {design!r}')
    if bounds is None and design == 'be':
        bounds = {'auc': (0.8, 1.25), 'cmax': (0.8, 1.25)}
    if bounds is not None:
        _validate_bounds(bounds)

    subjects: dict[str, dict[int, CrossoverProfile]] = {}
    for profile in profiles:
        if not profile.subject_id or profile.sequence not in ('RT', 'TR') or profile.period not in (1, 2):
            raise ValueError(f'Invalid subject, sequence or period in {profile!r}')
        if profile.treatment != profile.sequence[profile.period - 1]:
            raise ValueError(f'{profile.subject_id}: treatment does not match the assigned sequence')
        if any(not math.isfinite(value) or value <= 0 for value in (profile.auc, profile.cmax)):
            raise ValueError(f'{profile.subject_id}: expected positive, finite AUC and Cmax')
        periods = subjects.setdefault(profile.subject_id, {})
        if profile.period in periods:
            raise ValueError(f'{profile.subject_id}: duplicate period {profile.period}')
        periods[profile.period] = profile

    by_sequence: dict[Sequence, dict[Endpoint, list[float]]] = {
        'RT': {'auc': [], 'cmax': []}, 'TR': {'auc': [], 'cmax': []},
    }
    for subject_id, periods in subjects.items():
        if set(periods) != {1, 2}:
            raise ValueError(f'{subject_id}: missing a period in the paired analysis set')
        first, second = periods[1], periods[2]
        if first.sequence != second.sequence:
            raise ValueError(f'{subject_id}: sequence changes between periods')
        test, ref = (second, first) if first.sequence == 'RT' else (first, second)
        seq = by_sequence[first.sequence]
        seq['auc'].append(math.log(test.auc) - math.log(ref.auc))
        seq['cmax'].append(math.log(test.cmax) - math.log(ref.cmax))

    n_rt, n_tr = (len(by_sequence[seq]['auc']) for seq in ('RT', 'TR'))
    residual_df = n_rt + n_tr - 2
    if min(n_rt, n_tr) == 0 or residual_df < 1:
        raise ValueError('Both sequences and at least one residual degree of freedom are required')
    critical = float(t.ppf(0.95, residual_df))
    auc = _exposure_ratio(by_sequence['RT']['auc'], by_sequence['TR']['auc'], critical, residual_df)
    cmax = _exposure_ratio(by_sequence['RT']['cmax'], by_sequence['TR']['cmax'], critical, residual_df)
    within_bounds = None
    if bounds is not None:
        within_bounds = _inside(auc, bounds['auc']) and _inside(cmax, bounds['cmax'])
    return CrossoverAnalysis(
        design=design, auc=auc, cmax=cmax, n_rt=n_rt, n_tr=n_tr, residual_df=residual_df,
        auc_bounds=_float_bounds(bounds['auc']) if bounds is not None else None,
        cmax_bounds=_float_bounds(bounds['cmax']) if bounds is not None else None,
        be_criteria_met=within_bounds if design == 'be' else None,
        ddi_no_effect=within_bounds if design == 'ddi' else None,
        food_effect_no_effect=within_bounds if design == 'food_effect' else None,
    )

def _exposure_ratio(rt: list[float], tr: list[float], critical: float, df: int) -> ExposureRatio:
    # The within-subject T−R contrast is treatment + period in RT and
    # treatment − period in TR. Balancing those means removes period bias
    # even when one sequence has greater attrition.
    n_rt, n_tr = len(rt), len(tr)
    m_rt, m_tr = math.fsum(rt) / n_rt, math.fsum(tr) / n_tr
    treatment_effect = (m_rt + m_tr) / 2
    period_effect = (m_rt - m_tr) / 2
    rss = math.fsum((x - m_rt)**2 for x in rt) + math.fsum((x - m_tr)**2 for x in tr)
    contrast_variance = rss / df
    treatment_se = math.sqrt(contrast_variance * (1 / n_rt + 1 / n_tr)) / 2
    offset = critical * treatment_se
    return ExposureRatio(
        gmr=math.exp(treatment_effect),
        ci90_lower=math.exp(treatment_effect - offset),
        ci90_upper=math.exp(treatment_effect + offset),
        period2_vs_period1_ratio=math.exp(period_effect),
        within_subject_cv=math.sqrt(math.expm1(contrast_variance / 2)),
    )

def _validate_bounds(bounds: Bounds) -> None:
    if set(bounds) != {'auc', 'cmax'}:
        raise ValueError('Prespecify separate bounds for AUC and Cmax')
    for endpoint, interval in bounds.items():
        lower, upper = interval
        if not (math.isfinite(lower) and math.isfinite(upper) and 0 < lower < 1 < upper):
            raise ValueError(f'{endpoint}: bounds must be finite, positive and contain 1 strictly')

def _inside(estimate: ExposureRatio, bounds: tuple[float, float]) -> bool:
    return bounds[0] <= estimate.ci90_lower and estimate.ci90_upper <= bounds[1]

def _float_bounds(bounds: tuple[float, float]) -> tuple[float, float]:
    lower, upper = bounds
    return float(lower), float(upper)

_D7_MODEL_ASSUMPTIONS = {
    "auto_induction_td_cl": {"model": "Oral one compartment in Period 1; induction has no between-period role in this exercise"},
    "2cpt_oral_tlag": {"model": "Oral two compartment with fixed lag", "lag_h": .8, "q_over_cl": 1.5, "vp_over_vc": 1.8},
    "ehc_double_peak": {"model": "Two compartments with a phenomenological second gut input; no biliary mass balance is asserted", "secondary_input_h": 5., "secondary_input_fraction": .38, "q_over_cl": .6, "vp_over_vc": 1.2},
    "flip_flop_sr": {"model": "Oral one compartment with the absorption rate constrained below elimination", "ka_range_h_inv": [.025, .070], "ke_minus_ka_range_h_inv": [.005, 3.0]},
    "mm_nonlinear_saturation": {"model": "Oral one compartment with Michaelis–Menten elimination", "km_mg_l": 1.2},
}

_D7_STARTER = (120., 800., .05)

_D7_STARTS = ((5.5, 50., 1.1), (7., 65., .6), (5., 39., 2.5))

_D7_FLIP_FLOP_STARTS = ((.20, 48., .040), (.12, 60., .050), (.35, 32., .065))

_D7_BOUNDS = ((.2, 2., .2), (50., 300., 7.))

_D7_FLIP_FLOP_BOUNDS = ((.005, 15., .025), (3., 250., .070))

_D7_BASELINE_STARTS = ((5.5, 50., 1.1), (7., 65., .6), (6., 50., .05))

_D7_BASELINE_BOUNDS = ((.2, 2., .025), (100., 500., 7.))

_D7_IDENTIFIABILITY = {
    "auto_induction_td_cl": "ONE_OCCASION_CANNOT_IDENTIFY_INDUCTION",
    "2cpt_oral_tlag": "LAG_AND_DISPOSITION_RATIOS_ARE_FIXED",
    "ehc_double_peak": "ADDITIVE_PULSE_DOES_NOT_IDENTIFY_BILIARY_RECYCLING",
    "flip_flop_sr": "ORAL_RATE_LABELS_CAN_BE_EXCHANGED",
    "mm_nonlinear_saturation": "SINGLE_DOSE_AND_FIXED_KM_LIMIT_SATURATION_INFERENCE",
}

def diagnostic_challenge_plan(mechanism: str) -> dict:
    """Supply the public design, assumptions, and decision metrics."""
    if mechanism not in _D7_MODEL_ASSUMPTIONS:
        raise ValueError(f"No D7 diagnostic challenge for mechanism {mechanism!r}")
    candidate = dict(_D7_MODEL_ASSUMPTIONS[mechanism])
    if mechanism == "ehc_double_peak":
        candidate["secondary_input_rule"] = (
            "Give the full modeled initial gut input at time zero, plus 0.38 times that same input "
            "at 5 hours. The initial input is not reduced to 62 percent."
        )
    is_flip_flop = mechanism == "flip_flop_sr"
    return {
        "period": 1,
        "dose_mg": 100.0,
        "lloq_ng_ml": 25.0,
        "fit_weight_range_kg": [60., 80.],
        "holdout_rule": "Sort subjects by SHA256 of UTF-8 USUBJID with USUBJID tie break, reserve first floor(n/4) for holdout",
        "minimum_subjects": 16,
        "starter": {"clearance_l_h": _D7_STARTER[0], "central_volume_l": _D7_STARTER[1], "ka_h_inv": _D7_STARTER[2]},
        "candidate": {**candidate,
                      "parameter_order": ["ke_minus_ka_h_inv" if is_flip_flop else "clearance_l_h", "central_volume_l", "ka_h_inv"],
                      "initial_parameters": list(_D7_FLIP_FLOP_STARTS if is_flip_flop else _D7_STARTS),
                      "bounds": list(_D7_FLIP_FLOP_BOUNDS if is_flip_flop else _D7_BOUNDS)},
        "refitted_baseline": {
            "model": "First-order oral one compartment with no lag and no imposed ordering of absorption versus elimination",
            "parameter_order": ["clearance_l_h", "central_volume_l", "ka_h_inv"],
            "initial_parameters": list(_D7_BASELINE_STARTS),
            "bounds": list(_D7_BASELINE_BOUNDS),
        },
        "postdose_blq_estimand": "Period 1 EVID=0, positive recorded and nominal time, after upstream QC and before dose and body-weight restriction",
        "median_rule": "Group by scheduled time and evaluate at each group's median recorded time. Censor the bin if at least half its records are BLQ. Otherwise rank BLQ as zero below quantified observations and use the arithmetic mean of the two middle ranks for an even bin.",
        "model_fit": "Use the same training bins for the candidate and refitted baseline. Minimize equally weighted log residuals over the published log-parameter bounds. The soft-L1 objective is 0.2^2 times sum(sqrt(1 + (residual / 0.2)^2) - 1). Select the smallest objective among converged fits from the three published starts.",
        "holdout_score": "Floor predicted concentrations at 0.01 times LLOQ before taking logs in training and holdout. For quantified bins use ln(predicted/observed); for censored bins use max(0, ln(predicted/LLOQ)). Report RMSE with equal weight across all holdout bins and separately for quantified holdout bins of the candidate.",
        "diagnostics_contract": (
            "Report the number of censored training and holdout bins, the selected training candidate soft-L1 objective, "
            "and both refitted baseline and candidate holdout errors. Report INSUFFICIENT_DATA below 16 eligible "
            "subjects, below 3 quantified training bins, or with an empty holdout. If either model cannot converge "
            "from any start, report OPTIMIZER_DID_NOT_COMPLETE. Use null for fit-dependent outputs in either case. "
            "For a completed fit, select the identifiability limitation supported by the study and model specification."
        ),
        "scope": "Descriptive structural challenge and BLQ screening. Estimates refer to an aggregate dose and weight restricted median and do not measure population variability, convergence reliability, assay model parameters, or clinical transportability.",
    }

def _d7_exp_diff(first, second, time):
    if abs(first - second) < 1e-8 * max(first, second):
        return time * np.exp(-first * time)
    return (np.exp(-first * time) - np.exp(-second * time)) / (second - first)

def _d7_one_compartment(time, dose, clearance, volume, ka):
    return dose * 1000 * ka / volume * _d7_exp_diff(clearance / volume, ka, time)

def _d7_two_compartment(time, dose, clearance, volume, ka, q_ratio, vp_ratio, lag):
    elapsed = np.maximum(time - lag, 0)
    k10 = clearance / volume
    k12 = clearance * q_ratio / volume
    k21 = k12 / vp_ratio
    trace = k10 + k12 + k21
    separation = np.sqrt(trace**2 - 4 * k10 * k21)
    alpha, beta = (trace + separation) / 2, (trace - separation) / 2
    distribution = (alpha - k21) / separation
    return dose * 1000 * ka / volume * (
        distribution * _d7_exp_diff(alpha, ka, elapsed)
        + (1 - distribution) * _d7_exp_diff(beta, ka, elapsed)
    )

def _d7_prediction(time, dose, parameters, mechanism):
    clearance, volume, ka = parameters
    if mechanism == "flip_flop_sr":
        clearance = (clearance + ka) * volume
    if mechanism == "2cpt_oral_tlag":
        return _d7_two_compartment(time, dose, clearance, volume, ka, 1.5, 1.8, .8)
    if mechanism == "ehc_double_peak":
        return (
            _d7_two_compartment(time, dose, clearance, volume, ka, .6, 1.2, 0.)
            + _d7_two_compartment(time, .38 * dose, clearance, volume, ka, .6, 1.2, 5.)
        )
    if mechanism == "mm_nonlinear_saturation":
        km = 1.2

        def derivative(elapsed, amount):
            concentration = max(amount[0], 0.) / volume
            absorption = ka * dose * np.exp(-ka * elapsed)
            elimination = clearance * km * concentration / (km + concentration)
            return [absorption - elimination]

        solution = solve_ivp(derivative, (0., float(time.max())), [0.], dense_output=True, rtol=1e-6, atol=1e-9)
        if not solution.success:
            raise RuntimeError("D7 candidate ODE integration failed")
        return np.maximum(solution.sol(time)[0], 0.) * 1000 / volume
    return _d7_one_compartment(time, dose, clearance, volume, ka)

def _d7_median_profile(observations):
    # Ordering censored observations below measured values retains the correct
    # median rank when fewer than half of the records are censored.
    profile = observations.assign(_ORDERED_DV=observations["DV"].where(observations["BLOQ"].eq(0), 0.))
    return profile.groupby("NOMTIME").agg(
        time=("TIME", "median"), concentration=("_ORDERED_DV", "median"),
        blq_fraction=("BLOQ", "mean"), n=("BLOQ", "size"),
    ).reset_index(names="nominal_time_h")

def _d7_log_residuals(log_parameters, trajectory, dose, lloq, mechanism):
    prediction = _d7_prediction(trajectory["time"].to_numpy(), dose, np.exp(log_parameters), mechanism)
    predicted_log = np.log(np.maximum(prediction, lloq * .01))
    censored = trajectory["blq_fraction"].ge(.5).to_numpy()
    observed = trajectory["concentration"].to_numpy()
    result = np.empty(len(trajectory))
    result[~censored] = predicted_log[~censored] - np.log(observed[~censored])
    result[censored] = np.maximum(0., predicted_log[censored] - np.log(lloq))
    return result

def _d7_fit(specification, training, dose, lloq, mechanism):
    fits = [
        least_squares(
            _d7_log_residuals, np.log(initial), bounds=np.log(specification["bounds"]),
            args=(training, dose, lloq, mechanism), max_nfev=100, loss="soft_l1", f_scale=.2,
        )
        for initial in specification["initial_parameters"]
    ]
    return min((fit for fit in fits if fit.success), key=lambda fit: fit.cost, default=None)

def evaluate_diagnostic_challenge(data: pd.DataFrame, mechanism: str, *, include_evidence: bool = False) -> dict:
    """Fit and assess the public D7 median-profile challenge.

    Input must be normalized and contain ``USUBJID``, ``PERIOD``, ``TIME``,
    ``NOMTIME``, ``EVID``, ``DV``, ``BLOQ``, ``WT``, and ``AMT``. The caller
    retains unresolved suspect observations and documents independently
    substantiated corrections or exclusions before calling this function.
    Optional evidence exposes the actual split and bins from the same fit.
    """
    plan = diagnostic_challenge_plan(mechanism)
    columns = {"USUBJID", "PERIOD", "TIME", "NOMTIME", "EVID", "DV", "BLOQ", "WT", "AMT"}
    if missing := sorted(columns - set(data.columns)):
        raise ValueError(f"Missing normalized diagnostic inputs {missing}")
    period = data.loc[data["PERIOD"].eq(plan["period"])].copy()
    period["USUBJID"] = period["USUBJID"].astype(str)
    period["DV"] = pd.to_numeric(period["DV"], errors="coerce").astype(float)
    obs = period.loc[period["EVID"].eq(0) & period["TIME"].gt(0) & period["NOMTIME"].gt(0)]
    dose_records = period.loc[period["EVID"].eq(1)]
    unique_dose = dose_records.loc[~dose_records["USUBJID"].duplicated(keep=False)]
    dose = plan["dose_mg"]
    lloq = plan["lloq_ng_ml"]
    selected = obs.loc[
        obs["USUBJID"].isin(unique_dose.loc[unique_dose["AMT"].eq(dose), "USUBJID"])
        & obs["WT"].between(*plan["fit_weight_range_kg"])
        & (obs["BLOQ"].eq(1) | (obs["BLOQ"].eq(0) & np.isfinite(obs["DV"]) & obs["DV"].gt(0.)))
    ]
    subjects = sorted(selected["USUBJID"].unique(), key=lambda value: (sha256(value.encode("utf-8")).digest(), value))
    holdout_members = set(subjects[:len(subjects) // 4])
    training = _d7_median_profile(selected.loc[~selected["USUBJID"].isin(holdout_members)])
    holdout = _d7_median_profile(selected.loc[selected["USUBJID"].isin(holdout_members)])
    result = {
        "mechanism": mechanism,
        "period1_postdose_observations": len(obs),
        "period1_postdose_blq_observations": int(obs["BLOQ"].eq(1).sum()),
        "period1_postdose_blq_pct": float(100 * obs["BLOQ"].eq(1).mean()) if len(obs) else None,
        "training_subject_count": len(subjects) - len(holdout_members),
        "holdout_subject_count": len(holdout_members),
        "training_bin_count": len(training),
        "holdout_bin_count": len(holdout),
        "training_censored_bin_count": int(training["blq_fraction"].ge(.5).sum()),
        "holdout_censored_bin_count": int(holdout["blq_fraction"].ge(.5).sum()),
        "fit_status": "INSUFFICIENT_DATA",
        "heldout_starter_log_rmse": None,
        "heldout_candidate_log_rmse": None,
        "heldout_refitted_baseline_log_rmse": None,
        "holdout_candidate_quantified_log_rmse": None,
        "training_candidate_soft_l1_loss": None,
        "identifiability_limit": None,
        "heldout_candidate_improves": None,
        "candidate_parameters": None,
        "flip_flop_equivalence": None,
    }
    if include_evidence:
        result["_pk_evidence"] = {
            "population": [
                {"usubjid": subject, "split": "HOLDOUT" if subject in holdout_members else "TRAIN"}
                for subject in sorted(subjects)
            ],
            "training_bins": _d7_bin_evidence(training),
            "holdout_bins": _d7_bin_evidence(holdout),
        }
        for row in result["_pk_evidence"]["holdout_bins"]:
            row.update(starter_log_residual=None, candidate_log_residual=None, refitted_baseline_log_residual=None)
    if len(subjects) < plan["minimum_subjects"] or training["blq_fraction"].lt(.5).sum() < 3 or holdout.empty:
        return result

    fit = _d7_fit(plan["candidate"], training, dose, lloq, mechanism)
    baseline = _d7_fit(plan["refitted_baseline"], training, dose, lloq, "starter")
    if fit is None or baseline is None:
        result["fit_status"] = "OPTIMIZER_DID_NOT_COMPLETE"
        return result
    clearance, volume, ka = np.exp(fit.x)
    candidate_error = _d7_log_residuals(fit.x, holdout, dose, lloq, mechanism)
    starter_error = _d7_log_residuals(np.log(_D7_STARTER), holdout, dose, lloq, "starter")
    baseline_error = _d7_log_residuals(baseline.x, holdout, dose, lloq, "starter")
    if include_evidence:
        for row, rs, rc, rb in zip(result["_pk_evidence"]["holdout_bins"], starter_error, candidate_error, baseline_error):
            row.update(starter_log_residual=float(rs), candidate_log_residual=float(rc),
                       refitted_baseline_log_residual=float(rb))
    candidate_rmse = float(np.sqrt(np.mean(candidate_error**2)))
    starter_rmse = float(np.sqrt(np.mean(starter_error**2)))
    quantified = holdout["blq_fraction"].lt(.5).to_numpy()
    if mechanism == "flip_flop_sr":
        ke = clearance + ka
        clearance = ke * volume
        alternative_vol = clearance / ka
        time = holdout["time"].to_numpy()
        current_prediction = _d7_one_compartment(time, dose, clearance, volume, ka)
        alternate_prediction = _d7_one_compartment(time, dose, clearance, alternative_vol, ke)
        result["flip_flop_equivalence"] = {
            "alternate_volume_l": float(alternative_vol),
            "max_heldout_concentration_delta_ng_ml": float(np.max(np.abs(current_prediction - alternate_prediction))),
        }
    result.update(
        fit_status="AGGREGATE_FIT_COMPLETE", heldout_starter_log_rmse=starter_rmse,
        heldout_candidate_log_rmse=candidate_rmse, heldout_candidate_improves=candidate_rmse < starter_rmse,
        heldout_refitted_baseline_log_rmse=float(np.sqrt(np.mean(baseline_error**2))),
        holdout_candidate_quantified_log_rmse=(
            float(np.sqrt(np.mean(candidate_error[quantified]**2))) if quantified.any() else None
        ),
        training_candidate_soft_l1_loss=float(fit.cost),
        identifiability_limit=_D7_IDENTIFIABILITY[mechanism],
        refitted_baseline_parameters=dict(zip(plan["refitted_baseline"]["parameter_order"], np.exp(baseline.x).tolist())),
        holdout_bin_diagnostics=[
            {"nominal_time_h": float(row.nominal_time_h), "recorded_time_h": float(row.time),
             "n_observations": int(row.n), "censored": not bool(quant),
             "quantified_median_ng_ml": float(row.concentration) if quant else None,
             "candidate_log_residual": float(rc), "refitted_baseline_log_residual": float(rb)}
            for row, quant, rc, rb in zip(holdout.itertuples(index=False), quantified, candidate_error, baseline_error)
        ],
        candidate_parameters={
            "clearance_l_h": float(clearance), "central_volume_l": float(volume), "ka_h_inv": float(ka),
            "clearance_interpretation": "Low-concentration Vmax/Km" if mechanism == "mm_nonlinear_saturation" else "Apparent structural clearance of the aggregate",
        },
    )
    return result

def _d7_bin_evidence(trajectory):
    return [
        {"nominal_time_h": float(row.nominal_time_h), "recorded_time_h": float(row.time),
         "n_observations": int(row.n), "censored": bool(row.blq_fraction >= .5),
         "quantified_median_ng_ml": float(row.concentration) if row.blq_fraction < .5 else None}
        for row in trajectory.itertuples(index=False)
    ]

@dataclass(frozen=True)
class TrialScenario:
    candidate_doses_mg: tuple[float, ...]
    fixed_exposure_window_h: float
    target_fixed_auc_h_ng_ml: float
    target_aucinf_h_ng_ml: float
    dose_proportional_in_period_one: bool
    minimum_attainment: float = 0.90
    confidence_level: float = 0.95
    virtual_subjects: int = 2000
    seed: int = 42
    period: int = 1

D8_SCENARIOS = {
    "2cpt_oral_tlag": TrialScenario((100.0, 150.0), 24.0, 12000.0, 15000.0, True),
    "auto_induction_td_cl": TrialScenario((100.0, 150.0), 24.0, 12000.0, 15000.0, True),
    "mm_nonlinear_saturation": TrialScenario((100.0, 150.0), 24.0, 12000.0, 15000.0, False),
    "mab_tmdd_time_varying_cl": TrialScenario((200.0, 300.0), 336.0, 8400000.0, 1.2e7, False),
}

def exposure_scenario_plan(mechanism: str, endpoint: str = "AUC_FIXED", scenario: dict | None = None) -> dict:
    """Return the complete machine-readable plan for an agent-visible exercise."""
    if mechanism not in D8_SCENARIOS:
        raise ValueError(f"No D8 exposure scenario for mechanism {mechanism!r}")
    defaults = D8_SCENARIOS[mechanism]
    if endpoint not in {"AUC_FIXED", "AUCINF"}:
        raise ValueError("Exposure endpoint must be AUC_FIXED or AUCINF")
    overrides = scenario or {}
    fixed_window = endpoint == "AUC_FIXED"
    horizon = float(overrides.get("exposure_window_h", defaults.fixed_exposure_window_h)) if fixed_window else None
    target = float(overrides.get("target_auc_h_ng_ml", defaults.target_fixed_auc_h_ng_ml if fixed_window else defaults.target_aucinf_h_ng_ml))
    doses = sorted({float(value) for value in overrides.get("candidate_doses_mg", defaults.candidate_doses_mg)})
    dose_basis = overrides.get("dose_basis", "mg")
    if dose_basis not in {"mg", "mg/kg"}:
        raise ValueError("Dose basis must be mg or mg/kg")
    quantitative_inputs = [target, *doses, *([horizon] if fixed_window else [])]
    if not doses or not all(np.isfinite(value) and value > 0 for value in quantitative_inputs):
        raise ValueError("Candidate doses, target AUC, and any fixed exposure window must be positive and finite")
    return {
        **asdict(defaults),
        "candidate_doses_mg": doses,
        "dose_basis": dose_basis,
        "dose_match_absolute_tolerance_mg": .01,
        "input_auc_column": endpoint,
        "exposure_window_h": horizon,
        "target_auc_h_ng_ml": target,
        "synthetic_target_average_ng_ml": target / horizon if fixed_window else None,
        "population": "Period 1 evaluable subjects at matching prescribed and administered candidate doses",
        "estimand": (
            f"Initial-dose AUC from 0 to {horizon:g} h in the dose-specific population"
            if fixed_window else "Initial-dose AUC extrapolated to infinity in the dose-specific population"
        ),
        "primary_evidence": "Direct candidate dose cohort only",
        "stochastic_method": "Empirical subject resampling with replacement using NumPy PCG64; sort by USUBJID first",
        "decision_rule": "Select the lowest observed dose with an exact cohort confidence lower bound at or above minimum_attainment; otherwise NO_SUPPORTED_DOSE",
        "unsupported_dose_result": "Null attainment metrics when a direct eligible cohort is absent",
        "scope": "Synthetic exposure exercise without efficacy or safety endpoints",
    }

def _pta_summary(attained, indices, scenario: TrialScenario) -> dict:
    cohort_hits = int(attained.sum())
    cohort_interval = binomtest(cohort_hits, n=attained.size).proportion_ci(scenario.confidence_level)
    virtual_hits = int(attained[indices].sum())
    virtual_interval = binomtest(virtual_hits, n=scenario.virtual_subjects).proportion_ci(
        scenario.confidence_level, method="wilson",
    )
    return {
        "source_subjects": int(attained.size),
        "empirical_attainment_pct": 100 * cohort_hits / attained.size,
        "cohort_exact_ci_pct": [100 * cohort_interval.low, 100 * cohort_interval.high],
        "virtual_pta_pct": 100 * virtual_hits / scenario.virtual_subjects,
        "virtual_wilson_ci_pct": [100 * virtual_interval.low, 100 * virtual_interval.high],
    }

def evaluate_exposure_scenarios(
    profiles: pd.DataFrame, mechanism: str, endpoint: str = "AUC_FIXED", scenario: dict | None = None,
) -> dict:
    """Return candidate PTA and the lowest statistically supported exercise dose.

    The caller supplies one record per eligible subject in the scenario period
    with columns ``USUBJID``, ``PERIOD``, ``PRESCRIBED_DOSE_MG``, ``AMT`` (actual
    mg), and ``AUC_FIXED`` (h·ng/mL) or ``AUCINF`` when requested. Compute the
    fixed-window AUC only when observed sampling covers the whole prespecified
    interval. Include ``ASSIGNED_DOSE_LEVEL`` in the plan's dose units when
    grouping across different dose levels. This column is required for mg/kg.
    Obtain the prescribed dose in mg from the protocol
    and documented assignment. A dose reduction from another arm supplies no
    evidence for the reduced dose as its own candidate. Apply protocol QC and
    prespecified terminal fit criteria before constructing these records.
    Report missing profiles and other exclusions separately.

    Primary evidence for each candidate comes from a directly observed eligible
    dose cohort. If a linear mechanism has no such cohort for the higher dose,
    report a proportional dose sensitivity conditional on period 1 and the base
    dose cohort. The sensitivity never supports the selection decision.

    The exact binomial interval uses the independent observed subjects and
    separates cohort sampling uncertainty from Monte Carlo error. Its lower
    endpoint must meet the minimum attainment for a supported dose. This is a
    per-candidate interval conditional on cohort representativeness and the
    assumed scaling where used. It does not capture concentration error,
    model misspecification, or differences between dose cohorts. Virtual PTA
    and its Wilson interval describe a seeded resample of the fitted empirical
    distribution and are reported separately from the decision.
    """
    plan = exposure_scenario_plan(mechanism, endpoint, scenario)
    defaults = D8_SCENARIOS[mechanism]
    target = plan["target_auc_h_ng_ml"]
    dose_basis = plan["dose_basis"]
    candidate_levels = plan["candidate_doses_mg"]
    columns = ["USUBJID", "PERIOD", "PRESCRIBED_DOSE_MG", "AMT", endpoint]
    assigned_column = "ASSIGNED_DOSE_LEVEL"
    if assigned_column in profiles or dose_basis == "mg/kg":
        columns.append(assigned_column)
    if missing := sorted(set(columns) - set(profiles.columns)):
        raise ValueError(f"Missing subject-level inputs {missing}")
    data = profiles.loc[profiles["PERIOD"].eq(defaults.period), columns].copy()
    if data["USUBJID"].isna().any():
        raise ValueError("Subject IDs are required in the scenario period")
    data["USUBJID"] = data["USUBJID"].astype(str)
    if data["USUBJID"].str.strip().eq("").any() or data["USUBJID"].duplicated().any():
        raise ValueError("Supply one record per identified subject in the scenario period")
    numeric_columns = ["PRESCRIBED_DOSE_MG", "AMT", endpoint]
    if assigned_column in data:
        numeric_columns.append(assigned_column)
    for column in numeric_columns:
        data[column] = pd.to_numeric(data[column], errors="coerce").astype(float)
        if not (np.isfinite(data[column]) & data[column].gt(0)).all():
            raise ValueError(f"{column} must contain positive finite values in the scenario period")
    tolerance = plan["dose_match_absolute_tolerance_mg"]
    if assigned_column not in data:
        data[assigned_column] = data["PRESCRIBED_DOSE_MG"]
    changed_dose = data["AMT"].sub(data["PRESCRIBED_DOSE_MG"]).abs().gt(tolerance + 1e-10)
    if dose_basis == "mg":
        changed_dose |= data["PRESCRIBED_DOSE_MG"].sub(data[assigned_column]).abs().gt(tolerance + 1e-10)
    eligible = data.loc[~changed_dose & data[assigned_column].isin(candidate_levels)].sort_values("USUBJID")
    base_dose = candidate_levels[0]
    base_auc = eligible.loc[eligible[assigned_column].eq(base_dose), endpoint].to_numpy()
    rng = np.random.Generator(np.random.PCG64(defaults.seed))
    base_indices = rng.integers(base_auc.size, size=defaults.virtual_subjects) if base_auc.size else None
    candidates = []
    proportional_sensitivities = []
    for dose in candidate_levels:
        dose_identity = {"dose_level": dose, "dose_basis": dose_basis, "dose_mg": dose if dose_basis == "mg" else None}
        auc = eligible.loc[eligible[assigned_column].eq(dose), endpoint].to_numpy()
        if auc.size:
            indices = base_indices if dose == base_dose else rng.integers(auc.size, size=defaults.virtual_subjects)
            summary = _pta_summary(auc >= target, indices, defaults)
            candidates.append({
                **dose_identity, "source": "DIRECT_DOSE_COHORT", **summary,
                "meets_attainment_criterion": summary["cohort_exact_ci_pct"][0] >= 100 * defaults.minimum_attainment,
            })
        else:
            candidates.append({
                **dose_identity, "source": "UNSUPPORTED_DOSE", "source_subjects": 0,
                "empirical_attainment_pct": None, "cohort_exact_ci_pct": None,
                "virtual_pta_pct": None, "virtual_wilson_ci_pct": None,
                "meets_attainment_criterion": False,
            })
            if defaults.dose_proportional_in_period_one and base_auc.size:
                predicted_auc = base_auc * (dose / base_dose)
                proportional_sensitivities.append({
                    **dose_identity, "base_dose_level": base_dose, "source": "DOSE_PROPORTIONAL_SCENARIO",
                    **_pta_summary(predicted_auc >= target, base_indices, defaults),
                })

    selected = next((item["dose_level"] for item in candidates if item["meets_attainment_criterion"]), None)
    return {
        "mechanism": mechanism, "scenario": plan, "candidates": candidates,
        "dose_proportional_sensitivities": proportional_sensitivities,
        "analysis_input_profiles_in_period": len(data),
        "eligible_profiles_in_period": len(eligible),
        "excluded_dose_modification_profiles_in_period": int(changed_dose.sum()),
        "noncandidate_profiles_in_period": len(data) - int(changed_dose.sum()) - len(eligible),
        "decision": "SUPPORTED_EXERCISE_DOSE" if selected is not None else "NO_SUPPORTED_DOSE",
        "selected_exercise_dose_level": selected,
        "selected_exercise_dose_mg": selected if dose_basis == "mg" else None,
    }

def _finite_metric(value):
    if pd.isna(value) or not np.isfinite(value):
        return None
    return round(float(value), 6)

def _crossover_summary(profiles, plan):
    randomized = profiles.loc[profiles["COHORT"].eq("RANDOMIZED")]
    eligible = randomized.loc[
        randomized["AMT"].eq(randomized["PRESCRIBED_DOSE_MG"])
        & randomized["AUC_FIXED"].gt(0) & randomized["AUCLAST"].gt(0)
        & randomized["CMAX"].gt(0) & randomized["PREDOSE"].notna()
    ]
    if plan["dose_comparison"] == "BE":
        eligible = eligible.loc[eligible["PREDOSE"].le(.05 * eligible["CMAX"])]
    eligible = eligible.loc[eligible.groupby("USUBJID")["PERIOD"].transform("nunique").eq(2)]
    roles = {plan["reference_treatment"]: "R", plan["test_treatment"]: "T"}
    entries = [
        CrossoverProfile(row.USUBJID, row.SEQUENCE, int(row.PERIOD), roles[row.TRT], row.AUCLAST, row.CMAX)
        for row in eligible.itertuples(index=False)
    ]
    seq = eligible.drop_duplicates("USUBJID")["SEQUENCE"].value_counts()
    n = int(len(entries) // 2)
    design = plan["dose_comparison"].lower()
    if min(int(seq.get("RT", 0)), int(seq.get("TR", 0))) < 2 or (design == "be" and n < 12):
        return {
            "n_primary_pairs": n, "auc_gmr": None, "auc_ci90_lower": None, "auc_ci90_upper": None,
            "cmax_gmr": None, "cmax_ci90_lower": None, "cmax_ci90_upper": None,
            "decision": "INSUFFICIENT_PAIRED_EVIDENCE",
        }, {}
    result = analyze_crossover(entries, design=design).to_dict()
    summary = {"n_primary_pairs": n}
    for name in ("auc", "cmax"):
        for stat in ("gmr", "ci90_lower", "ci90_upper"):
            summary[f"{name}_{stat}"] = _finite_metric(result[name][stat])
    summary["decision"] = (
        ("MEETS_PRESPECIFIED_BE_CRITERIA" if result["be_criteria_met"] else "BE_CRITERIA_NOT_ESTABLISHED")
        if design == "be" else "EXPOSURE_RATIOS_ONLY"
    )
    return summary, {"crossover": result}

def calculate_metrics(joined, profiles, primary, plan, *, include_evidence=False):
    domain = plan["domain"]
    first = primary.loc[primary["PERIOD"].eq(1) & primary["AMT"].gt(0)].copy()
    first["AUC_PER_MG"] = first["AUC_FIXED"] / first["AMT"]
    if domain == "D1":
        return {
            "gmean_cmax_ng_ml": gmean(first["CMAX"]),
            "gmean_auclast_h_ng_ml": gmean(first["AUCLAST"]),
            "gmean_auc_window_h_ng_ml": gmean(first["AUC_FIXED"]),
            "n_reliable_aucinf": int(first["AUCINF"].notna().sum()),
        }, {}
    if domain == "D2":
        viable = first.loc[first["AUC_PER_MG"].gt(0) & first["WT"].gt(0) & first["CRCL"].gt(0)]
        exponent = None
        if len(viable) >= 10:
            x = np.column_stack((np.ones(len(viable)), np.log(viable["WT"] / 70), np.log(viable["CRCL"] / 90)))
            if np.linalg.matrix_rank(x) == x.shape[1]:
                exponent = _finite_metric(np.linalg.lstsq(x, np.log(viable["AUC_PER_MG"]), rcond=None)[0][-1])
        return {
            "n_evaluable_window_auc": int(len(viable)),
            "gmean_auc_window_per_mg": gmean(viable["AUC_PER_MG"]),
            "log_crcl_exposure_association_adjusted_for_log_wt": exponent,
            "model_scope": "DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN",
        }, {}
    if domain == "D3":
        usable = joined.loc[
            joined["PERIOD"].eq(1) & joined["ANALYSIS_COHORT"].eq("RANDOMIZED")
            & joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["PD_BIOMARKER"].notna()
        ]
        baseline = usable.loc[usable["NOMTIME"].eq(0)].set_index("USUBJID")["PD_BIOMARKER"]
        post = usable.loc[usable["TIME"].gt(0)].sort_values("TIME")
        idr = plan["mechanism"] == "pkpd_idr_hysteresis"
        extreme = post.groupby("USUBJID")["PD_BIOMARKER"]
        ix = extreme.idxmin() if idr else extreme.idxmax()
        selected = post.loc[ix].set_index("USUBJID")
        change = selected["PD_BIOMARKER"] - baseline
        tmax = first.set_index("USUBJID")["TMAX_H"]
        lag = selected["TIME"] - tmax
        return {
            "n_paired_baseline_and_postdose": int(change.notna().sum()),
            "median_change_from_pd_baseline": _finite_metric(change.median()),
            "median_pd_extremum_minus_pk_tmax_h": _finite_metric(lag.median()),
            "gmean_auc_window_per_mg": gmean(first["AUC_PER_MG"]),
        }, {}
    if domain == "D4":
        if plan["population"] == "pediatric":
            adult = first.loc[first["PED_COHORT"].eq("ADULT_REF"), "AUC_PER_MG"]
            pediatric = first.loc[~first["PED_COHORT"].eq("ADULT_REF"), "AUC_PER_MG"]
            metrics = {
                "n_adult_evaluable": int(adult.notna().sum()),
                "n_pediatric_evaluable": int(pediatric.notna().sum()),
                "pediatric_to_adult_auc_window_per_mg_ratio": finite_ratio(gmean(pediatric), gmean(adult)),
            }
        else:
            normal = gmean(first.loc[first["ORGAN_GROUP"].eq("NORMAL"), "AUC_PER_MG"])
            metrics = {
                f"{group.lower()}_to_normal_auc_window_per_mg_ratio": finite_ratio(
                    gmean(first.loc[first["ORGAN_GROUP"].eq(group), "AUC_PER_MG"]), normal
                ) for group in ("MILD", "MODERATE", "SEVERE")
            }
        metrics["dose_decision"] = "NO_CLINICAL_TARGET_PRESPECIFIED"
        return metrics, {}
    if domain == "D5":
        return _crossover_summary(primary, plan)
    if domain == "D6":
        trough = joined.loc[
            joined["PERIOD"].eq(2) & joined["NOMTIME"].eq(0)
            & joined["ANALYSIS_COHORT"].eq("RANDOMIZED") & joined["SAMPLE_DISPOSITION"].eq("RETAIN")
        ]
        ada = joined.loc[
            joined["PERIOD"].gt(1) & joined["EVID"].eq(0)
            & joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["ADA_STATUS"].eq(1)
        ]
        return {
            "gmean_cmax_ng_ml": gmean(first["CMAX"]),
            "gmean_auc_window_h_ng_ml": gmean(first["AUC_FIXED"]),
            "gmean_cycle2_predose_ng_ml": gmean(trough["DV"]),
            "n_observed_postbaseline_ada_subjects": int(ada.loc[
                ada["ANALYSIS_COHORT"].eq("RANDOMIZED"), "USUBJID"
            ].nunique()),
            "n_exploratory_postbaseline_ada_subjects": int(ada.loc[
                ada["ANALYSIS_COHORT"].eq("EXPLORATORY_LEAD_IN"), "USUBJID"
            ].nunique()),
            "rp2d_status": "NO_COMPARATIVE_BENEFIT_RISK_ENDPOINTS",
        }, {}
    if domain == "D7":
        analysis = joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN")].copy()
        analysis["AMT"] = np.where(analysis["EVID"].eq(1), analysis["ADMINISTERED_DOSE_MG"], 0)
        # The diagnostics exercise needs the recorded dosing events as well
        # as the independently adjudicated observations.
        distinct = analysis.drop_duplicates(["USUBJID", "PERIOD"]).copy()
        distinct["AMT"] = distinct["ADMINISTERED_DOSE_MG"]
        distinct["EVID"] = 1
        diagnostic_data = pd.concat([analysis, distinct], ignore_index=True)
        diagnostic = evaluate_diagnostic_challenge(
            diagnostic_data, plan["mechanism"], **({"include_evidence": True} if include_evidence else {})
        )
        keys = ("period1_postdose_blq_pct", "training_subject_count", "holdout_subject_count",
                "training_censored_bin_count", "holdout_censored_bin_count",
                "fit_status", "heldout_starter_log_rmse", "heldout_candidate_log_rmse",
                "heldout_refitted_baseline_log_rmse", "holdout_candidate_quantified_log_rmse",
                "training_candidate_soft_l1_loss", "identifiability_limit")
        return {k: diagnostic[k] for k in keys}, {"diagnostic": diagnostic}
    if domain == "D8":
        scenario = evaluate_exposure_scenarios(
            first.loc[first["AUC_FIXED"].gt(0)], plan["mechanism"], scenario=plan["scenario"],
        )
        metrics = {"attainment_decision": scenario["decision"], "selected_scenario_dose": scenario.get("selected_exercise_dose_level", scenario["selected_exercise_dose_mg"])}
        for i, candidate in enumerate(scenario["candidates"], 1):
            metrics[f"candidate_{i}_observed_subjects"] = candidate["source_subjects"]
            metrics[f"candidate_{i}_observed_attainment_pct"] = candidate["empirical_attainment_pct"]
            metrics[f"candidate_{i}_virtual_pta_pct"] = candidate["virtual_pta_pct"]
            for name, interval_key in (("cohort_exact", "cohort_exact_ci_pct"), ("virtual_wilson", "virtual_wilson_ci_pct")):
                lo, hi = candidate[interval_key] or (None, None)
                metrics[f"candidate_{i}_{name}_ci95_lower_pct"] = lo
                metrics[f"candidate_{i}_{name}_ci95_upper_pct"] = hi
        return metrics, {"exposure_scenario": scenario}
    raise ValueError(f"Unknown task domain {domain}")

def evaluate_release_task(workspace, write_outputs=False, *, evidence_builder=None):
    workspace = Path(workspace)
    plan = json.loads((workspace / "docs" / "analysis_plan.json").read_text())
    data = standardize_records(pd.read_csv(workspace / plan["primary_data"], low_memory=False))
    assignment = pd.read_csv(workspace / "data" / "assignment.csv")
    doses = pd.read_csv(workspace / "data" / "administration.csv")
    resolution = pd.read_csv(workspace / "data" / "sample_adjudication.csv")
    joined, profiles, primary, counts = assemble_analysis(data, assignment, doses, resolution, plan)
    metrics, diagnostics = calculate_metrics(
        joined, profiles, primary, plan, include_evidence=evidence_builder is not None
    )
    actions = [
        {"usubjid": row.USUBJID, "period": int(row.PERIOD), "nominal_h": float(row.NOMTIME),
         "defect_type": "CONFIRMED_SAMPLE_DISCREPANCY", "action_taken": "EXCLUDE_SAMPLE",
         "rationale": str(row.REASON)}
        for row in resolution.itertuples(index=False)
    ]
    solution = {
        "task_id": plan["task_id"], "metrics": metrics, "operations_review": counts, "data_exclusion_log": actions,
        "assumptions_and_deviations": ["Used the prespecified synthetic analysis plan, reported administration records, "
                                      "and the documented sample adjudications. Unresolved records were retained."],
        "regulatory_conclusion": "Results describe the prespecified synthetic exercise and its observed analysis population.",
        "execution_metadata": {"script_path": "run_analysis.py", "seed": plan["seed"], "software_stack": "Python, NumPy, pandas and SciPy"},
    }
    if evidence_builder is not None:
        solution["benchmark_evidence"] = evidence_builder(workspace, joined, profiles, primary, assignment, diagnostics, plan)
        if "diagnostic" in diagnostics:
            diagnostics["diagnostic"].pop("_pk_evidence", None)
    if plan["tier"] in {"B", "C"}:
        # The unresolved screen and sensitivity both use the adjudicated
        # observation set. Known ineligible specimens stay in the source file.
        valid_samples = joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN")]
        solution["pk_tail_review"] = review_pk_tails(valid_samples, plan["lloq_ng_ml"])
    if write_outputs:
        (workspace / "solution.json").write_text(json.dumps(solution, indent=2, allow_nan=False) + "\n")
        (workspace / "script_metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n")
        cohort_summary = []
        for (cohort, treatment, period), group in profiles.groupby(["COHORT", "TRT", "PERIOD"], sort=True):
            cohort_summary.append({
                "cohort": str(cohort), "assigned_treatment": str(treatment), "period": int(period),
                "subjects": int(group["USUBJID"].nunique()),
                "n_evaluable_window_auc": int(group["AUC_FIXED"].notna().sum()),
                "n_evaluable_cmax": int(group["CMAX"].notna().sum()),
                "gmean_auc_window_h_ng_ml": gmean(group["AUC_FIXED"]),
                "gmean_cmax_ng_ml": gmean(group["CMAX"]),
            })
        (workspace / "analysis_summary.json").write_text(
            json.dumps({"operations_review": counts, "cohort_summaries": cohort_summary, **diagnostics},
                       indent=2, allow_nan=False) + "\n"
        )
        profiles.to_csv(workspace / "analysis_subject_period.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
        joined.loc[joined["SAMPLE_DISPOSITION"].ne("RETAIN"),
                   ["SOURCE_ROW", "USUBJID", "PERIOD", "NOMTIME", "TIME", "SAMPLE_DISPOSITION"]].to_csv(
            workspace / "sample_disposition.csv", index=False,
        )
    return solution

def _number(value):
    return float(value) if pd.notna(value) and np.isfinite(value) else None

def _positive(series):
    return series.gt(0) & np.isfinite(series)

def _first_period(frame):
    return frame.loc[frame["PERIOD"].eq(1)]

def _covariate_fit(first):
    mask = _positive(first["AUC_FIXED"]) & _positive(first["WT"]) & _positive(first["CRCL"])
    usable = first.loc[mask]
    weight = np.log(usable["WT"].to_numpy(float) / 70)
    renal = np.log(usable["CRCL"].to_numpy(float) / 90)
    design = np.column_stack((np.ones(len(usable)), weight, renal))
    rank = int(np.linalg.matrix_rank(design)) if len(usable) else 0
    result = {
        "model": "LOG_AUC_PER_MG", "subjects": len(usable), "design_rank": rank,
        "log_weight_crcl_correlation": None, "weight_coefficient": None,
        "crcl_coefficient": None, "residual_log_rmse": None,
    }
    if len(usable) >= 2 and np.ptp(weight) > 0 and np.ptp(renal) > 0:
        result["log_weight_crcl_correlation"] = float(np.corrcoef(weight, renal)[0, 1])
    if len(usable) >= 10 and rank == design.shape[1]:
        observed = np.log(usable["AUC_FIXED"] / usable["AMT"])
        coefficients = np.linalg.lstsq(design, observed, rcond=None)[0]
        result.update(
            weight_coefficient=float(coefficients[1]), crcl_coefficient=float(coefficients[2]),
            residual_log_rmse=float(np.sqrt(np.mean((observed - design @ coefficients) ** 2))),
        )
    return [result]

def _pd_pairs(joined, first, assignment, plan):
    subjects = _first_period(assignment).loc[lambda rows: rows["ANALYSIS_COHORT"].eq("RANDOMIZED"), ["USUBJID"]]
    pd_records = _first_period(joined).loc[lambda rows: (
        rows["ANALYSIS_COHORT"].eq("RANDOMIZED") & rows["SAMPLE_DISPOSITION"].eq("RETAIN")
        & rows["PD_BIOMARKER"].notna()
    )]
    baseline = (pd_records.loc[pd_records["NOMTIME"].eq(0)]
                .sort_values("SOURCE_ROW").drop_duplicates("USUBJID")
                .set_index("USUBJID")["PD_BIOMARKER"].rename("BASELINE"))
    post = pd_records.loc[pd_records["TIME"].gt(0)].sort_values(["TIME", "SOURCE_ROW"])
    values = post.groupby("USUBJID")["PD_BIOMARKER"]
    indices = values.idxmin() if plan["mechanism"] == "pkpd_idr_hysteresis" else values.idxmax()
    extremes = post.loc[indices, ["USUBJID", "NOMTIME", "TIME", "PD_BIOMARKER"]].set_index("USUBJID")
    tmax = first.set_index("USUBJID")["TMAX_H"]
    pairs = subjects.set_index("USUBJID").join([baseline, extremes, tmax]).sort_index()
    return [
        {
            "usubjid": str(row.Index), "baseline_pd": _number(row.BASELINE),
            "extremum_pd": _number(row.PD_BIOMARKER), "extremum_nominal_h": _number(row.NOMTIME),
            "extremum_recorded_h": _number(row.TIME), "pk_tmax_h": _number(row.TMAX_H),
            "change_from_baseline": _number(row.PD_BIOMARKER - row.BASELINE),
            "extremum_minus_tmax_h": _number(row.TIME - row.TMAX_H),
        }
        for row in pairs.itertuples()
    ]

def _assigned_population(joined, assignment, source_columns):
    subjects = _first_period(assignment)
    subjects = subjects.loc[subjects["ANALYSIS_COHORT"].ne("EXPLORATORY_LEAD_IN"), ["USUBJID"]]
    labels = (_first_period(joined)[["USUBJID", *source_columns]]
              .dropna(subset=[source_columns[0]]).drop_duplicates("USUBJID"))
    return subjects.merge(labels, on="USUBJID", how="left", validate="one_to_one")

def _special_population(joined, first, assignment, plan):
    pediatric = plan["population"] == "pediatric"
    label = "PED_COHORT" if pediatric else "ORGAN_GROUP"
    reference = "ADULT_REF" if pediatric else "NORMAL"
    subjects = _assigned_population(joined, assignment, [label])
    strata = sorted(set(subjects[label].dropna()) | {reference}) if pediatric else ["NORMAL", "MILD", "MODERATE", "SEVERE"]
    evaluable = first.loc[_positive(first["AUC_FIXED"])].copy()
    evaluable["AUC_PER_MG"] = evaluable["AUC_FIXED"] / evaluable["AMT"]
    reference_mean = gmean(evaluable.loc[evaluable[label].eq(reference), "AUC_PER_MG"])
    assigned_counts = subjects[label].value_counts()
    rows = []
    for stratum in strata:
        exposure = evaluable.loc[evaluable[label].eq(stratum), "AUC_PER_MG"]
        mean = gmean(exposure)
        rows.append({
            "stratum": str(stratum), "assigned_subjects": int(assigned_counts.get(stratum, 0)),
            "evaluable_subjects": len(exposure), "gmean_auc_window_per_mg": mean,
            "ratio_to_reference": finite_ratio(mean, reference_mean),
        })
    return rows

def _oncology(joined, profiles, assignment):
    first = _first_period(profiles)
    first = first.loc[_positive(first["AMT"])]
    retained = joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["EVID"].eq(0)
    trough = joined.loc[retained & joined["PERIOD"].eq(2) & joined["NOMTIME"].eq(0)]
    groups = ["ANALYSIS_COHORT", "ASSIGNED_TREATMENT"]
    assignment_first = _first_period(assignment)
    exposure_rows = []
    for (cohort, arm), ledger in assignment_first.groupby(groups, sort=True):
        cohort_first = first.loc[first["COHORT"].eq(cohort) & first["TRT"].eq(arm)]
        predose = trough.loc[trough["ANALYSIS_COHORT"].eq(cohort) & trough["ASSIGNED_TREATMENT"].eq(arm), "DV"]
        exposure_rows.append({
            "cohort": str(cohort), "assigned_treatment": str(arm), "assigned_subjects": int(ledger["USUBJID"].nunique()),
            "n_evaluable_auc": int(_positive(cohort_first["AUC_FIXED"]).sum()),
            "gmean_auc_window_h_ng_ml": gmean(cohort_first["AUC_FIXED"]),
            "n_evaluable_cmax": int(_positive(cohort_first["CMAX"]).sum()),
            "gmean_cmax_ng_ml": gmean(cohort_first["CMAX"]),
            "n_quantified_cycle2_predoses": int(_positive(predose).sum()),
            "gmean_cycle2_predose_ng_ml": gmean(predose),
        })
    positive = joined.loc[
        retained & joined["PERIOD"].gt(1) & joined["ADA_STATUS"].eq(1)
        & joined["ANALYSIS_COHORT"].isin(["RANDOMIZED", "EXPLORATORY_LEAD_IN"]),
        ["USUBJID", "ANALYSIS_COHORT", "PERIOD", "TIME", "NOMTIME", "SOURCE_ROW"],
    ]
    positive = (positive.sort_values(["PERIOD", "TIME", "SOURCE_ROW"])
                .drop_duplicates(["USUBJID", "ANALYSIS_COHORT"]).sort_values(["USUBJID", "ANALYSIS_COHORT"]))
    ada_rows = [
        {
            "usubjid": str(row.USUBJID), "cohort": str(row.ANALYSIS_COHORT),
            "first_positive_period": int(row.PERIOD), "first_positive_recorded_h": _number(row.TIME),
            "first_positive_nominal_h": _number(row.NOMTIME), "first_positive_source_row": int(row.SOURCE_ROW),
        }
        for row in positive.itertuples(index=False)
    ]
    return {"onco_cohort_exposure": exposure_rows, "postbaseline_ada_subjects": ada_rows}

def _scenario_evidence(joined, first, assignment, diagnostics):
    scenario = diagnostics["exposure_scenario"]
    settings = scenario["scenario"]
    basis = settings["dose_basis"]
    endpoint = settings["input_auc_column"]
    tolerance = settings["dose_match_absolute_tolerance_mg"] + 1e-10
    columns = ["PRESCRIBED_DOSE_MG", "ADMINISTERED_DOSE_MG"]
    has_dose_level = "ASSIGNED_DOSE_LEVEL" in joined
    if has_dose_level:
        columns.insert(0, "ASSIGNED_DOSE_LEVEL")
    subjects = _assigned_population(joined, assignment, columns)
    dose_level = "ASSIGNED_DOSE_LEVEL" if has_dose_level else "PRESCRIBED_DOSE_MG"
    subjects = subjects.merge(first[["USUBJID", endpoint]], on="USUBJID", how="left", validate="one_to_one")
    support = []
    for candidate in scenario["candidates"]:
        dose = candidate["dose_level"]
        assigned = subjects.loc[subjects[dose_level].eq(dose)]
        evaluable = assigned.loc[_positive(assigned[endpoint])]
        modified = evaluable["ADMINISTERED_DOSE_MG"].sub(evaluable["PRESCRIBED_DOSE_MG"]).abs().gt(tolerance)
        if basis == "mg":
            modified |= evaluable["PRESCRIBED_DOSE_MG"].sub(dose).abs().gt(tolerance)
        eligible = evaluable.loc[~modified, endpoint]
        support.append({
            "dose_level": float(dose), "dose_basis": basis, "assigned_subjects": len(assigned),
            "missing_window_auc_subjects": len(assigned) - len(evaluable),
            "dose_deviation_subjects": int(modified.sum()), "eligible_subjects": len(eligible),
            "observed_attainers": int(eligible.ge(settings["target_auc_h_ng_ml"]).sum()),
            "evidence_source": candidate["source"], "meets_attainment_criterion": candidate["meets_attainment_criterion"],
        })
    evidence = {"scenario_dose_support": support}
    if settings["dose_proportional_in_period_one"]:
        evidence["scenario_scaling_sensitivity"] = [
            {
                "dose_level": float(row["dose_level"]), "base_dose_level": float(row["base_dose_level"]),
                "dose_basis": basis, "source_subjects": int(row["source_subjects"]),
                "empirical_attainment_pct": row["empirical_attainment_pct"],
                "cohort_exact_ci95_lower_pct": row["cohort_exact_ci_pct"][0],
                "cohort_exact_ci95_upper_pct": row["cohort_exact_ci_pct"][1],
                "virtual_pta_pct": row["virtual_pta_pct"],
                "virtual_wilson_ci95_lower_pct": row["virtual_wilson_ci_pct"][0],
                "virtual_wilson_ci95_upper_pct": row["virtual_wilson_ci_pct"][1],
            }
            for row in scenario["dose_proportional_sensitivities"]
        ]
    return evidence

def domain_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Compute the supplemental tables from adjudicated observations and study ledgers."""
    domain = plan["domain"]
    first = _first_period(primary)
    first = first.loc[_positive(first["AMT"])]
    if domain == "D2":
        return {"covariate_screen_fit": _covariate_fit(first)}
    if domain == "D3":
        return {"pd_subject_pairs": _pd_pairs(joined, first, assignment, plan)}
    if domain == "D4":
        return {"special_population_exposure": _special_population(joined, first, assignment, plan)}
    if domain == "D6":
        return _oncology(joined, profiles, assignment)
    if domain == "D8":
        return _scenario_evidence(joined, first, assignment, diagnostics)
    return {}

def _table(keys, dimension, instructions, properties, estimated=()):
    return {
        "keys": keys, "dimension": dimension, "instructions": instructions,
        "properties": properties, "relative_tolerance": dict.fromkeys(estimated, .002),
    }

def domain_evidence_contract(plan):
    """Return public row definitions and the corresponding scoring metadata."""
    domain = plan["domain"]
    count = {"type": "integer", "minimum": 0}
    text = {"type": "string", "minLength": 1}
    numeric = {"type": "number"}
    nullable = {"type": ["number", "null"]}
    if domain == "D2":
        estimates = ("log_weight_crcl_correlation", "weight_coefficient", "crcl_coefficient", "residual_log_rmse")
        return {"covariate_screen_fit": _table(
            ["model"], "diagnostics",
            "Emit one row with `model` equal to `LOG_AUC_PER_MG`, the number of screen subjects, and the rank "
            "of the design matrix with its intercept (zero for an empty matrix). Report Pearson correlation "
            "of the two log covariates when at least two subjects and both covariate variances are positive. "
            "Use the prespecified OLS fit for both coefficients and the root mean squared log residual over "
            "the fitted subjects. Use null for undefined correlation and for coefficients and RMSE when the "
            "fit is ineligible.",
            {"model": {"const": "LOG_AUC_PER_MG"}, "subjects": count,
             "design_rank": {**count, "maximum": 3}, **dict.fromkeys(estimates, nullable)}, estimates,
        )}
    if domain == "D3":
        estimates = ("baseline_pd", "extremum_pd", "extremum_nominal_h", "extremum_recorded_h", "pk_tmax_h",
                     "change_from_baseline", "extremum_minus_tmax_h")
        return {"pd_subject_pairs": _table(
            ["usubjid"], "calculation",
            "Emit one row per first-period randomized subject in the assignment ledger. Use retained records "
            "for the nominal-zero baseline and the mechanism-specific extremum at positive recorded time. "
            "Break extremum ties by earliest recorded time, then by earliest CSV row. When multiple baselines "
            "are present, use the first retained row with a PD value. Report the extremum's nominal and "
            "recorded times, PK Tmax, change from baseline, and recorded extremum time minus PK Tmax. "
            "Use null when a value or one of its inputs is absent.",
            {"usubjid": text, **dict.fromkeys(estimates, nullable)}, estimates,
        )}
    if domain == "D4":
        groups = (
            "Use observed `PED_COHORT` values as stratum labels and include `ADULT_REF` as the reference."
            if plan["population"] == "pediatric" else
            "Include `NORMAL`, `MILD`, `MODERATE` and `SEVERE` as `ORGAN_GROUP` strata with `NORMAL` as reference."
        )
        return {"special_population_exposure": _table(
            ["stratum"], "calculation",
            f"Emit one row per stratum. {groups} Count first-period non-exploratory assignments using the "
            "first delivered nonmissing stratum per subject. Count evaluable subjects with positive actual "
            "dose and positive fixed-window AUC using retained profiles. Report each geometric mean of "
            "fixed-window AUC per actual mg and its ratio to the reference geometric mean, including the "
            "reference stratum itself. Use null for unsupported geometric means and ratios.",
            {"stratum": text, "assigned_subjects": count, "evaluable_subjects": count,
             "gmean_auc_window_per_mg": nullable, "ratio_to_reference": nullable},
            ("gmean_auc_window_per_mg", "ratio_to_reference"),
        )}
    if domain == "D6":
        means = ("gmean_auc_window_h_ng_ml", "gmean_cmax_ng_ml", "gmean_cycle2_predose_ng_ml")
        return {
            "onco_cohort_exposure": _table(
                ["cohort", "assigned_treatment"], "calculation",
                "Emit one row per first-period ledger cohort and assigned treatment, including exploratory "
                "groups when present. Count distinct assigned subjects, then report positive first-period "
                "AUC and Cmax profile counts and geometric means after sample exclusions and a positive "
                "administered dose. For cycle 2, use each group's retained positive quantified nominal-zero "
                "concentration records and report their count and geometric mean. Use null for an empty "
                "geometric mean.",
                {"cohort": text, "assigned_treatment": text, "assigned_subjects": count,
                 "n_evaluable_auc": count, "n_evaluable_cmax": count, "n_quantified_cycle2_predoses": count,
                 **dict.fromkeys(means, nullable)}, means,
            ),
            "postbaseline_ada_subjects": _table(
                ["usubjid", "cohort"], "diagnostics",
                "Emit one row per subject and ledger cohort with a retained EVID=0 record after period 1 "
                "where ADA_STATUS is 1. Include randomized and exploratory lead-in subjects. Identify the "
                "first positive row ordered by period, recorded time, then CSV row. Give the period, both "
                "elapsed times, and the source row number counting the CSV header as row 1.",
                {"usubjid": text, "cohort": {"enum": ["RANDOMIZED", "EXPLORATORY_LEAD_IN"]},
                 "first_positive_period": {"type": "integer", "minimum": 2},
                 "first_positive_recorded_h": nullable, "first_positive_nominal_h": nullable,
                 "first_positive_source_row": {"type": "integer", "minimum": 2}},
                ("first_positive_recorded_h", "first_positive_nominal_h"),
            ),
        }
    if domain == "D8":
        dose_identity = {"dose_level": numeric, "dose_basis": {"enum": ["mg", "mg/kg"]}}
        tables = {"scenario_dose_support": _table(
            ["dose_level"], "diagnostics",
            "Emit one row for every prespecified candidate using its assigned level and declared dose basis. "
            "Use the first delivered nonmissing ASSIGNED_DOSE_LEVEL per subject, or the prescribed amount "
            "when the column is absent in an mg study. Count first-period non-exploratory assignments at "
            "that level, including profiles without positive fixed-window AUC. Among profiles with positive "
            "AUC, count administered vs prescribed deviations above the plan's absolute mg tolerance. "
            "For the mg basis also count prescribed vs assigned "
            "deviations above that tolerance. Count remaining eligible profiles and those reaching the AUC "
            "target. Label evidence `DIRECT_DOSE_COHORT` when eligible profiles exist and `UNSUPPORTED_DOSE` "
            "otherwise. Set the criterion flag from the direct cohort's two-sided exact lower limit or false "
            "when unsupported.",
            {**dose_identity, "assigned_subjects": count, "missing_window_auc_subjects": count,
             "dose_deviation_subjects": count, "eligible_subjects": count, "observed_attainers": count,
             "evidence_source": {"enum": ["DIRECT_DOSE_COHORT", "UNSUPPORTED_DOSE"]},
             "meets_attainment_criterion": {"type": "boolean"}},
        )}
        if D8_SCENARIOS[plan["mechanism"]].dose_proportional_in_period_one:
            estimates = ("empirical_attainment_pct", "cohort_exact_ci95_lower_pct", "cohort_exact_ci95_upper_pct",
                         "virtual_pta_pct", "virtual_wilson_ci95_lower_pct", "virtual_wilson_ci95_upper_pct")
            tables["scenario_scaling_sensitivity"] = _table(
                ["dose_level"], "diagnostics",
                "For each unsupported candidate above a directly observed lowest candidate, multiply the "
                "lowest candidate's eligible AUC values by the candidate-to-base dose ratio. Report base dose "
                "level and its source subject count, attainment and the exact cohort interval, and virtual "
                "attainment and its Wilson interval in percent. Reuse the lowest candidate's PCG64 resample "
                "indices. Submit an empty array when this sensitivity has no applicable candidate. The dose "
                "decision uses direct cohorts only.",
                {**dose_identity, "base_dose_level": numeric, "source_subjects": count,
                 **dict.fromkeys(estimates, {"type": "number", "minimum": 0, "maximum": 100})}, estimates,
            )
        return tables
    return {}

_NCA_EXPOSURES = {
    "cmax_ng_ml": "CMAX", "auclast_h_ng_ml": "AUCLAST",
    "auc_window_h_ng_ml": "AUC_FIXED", "aucinf_h_ng_ml": "AUCINF",
}

_CROSSOVER_EXPOSURES = {
    "prescribed_dose_mg": "PRESCRIBED_DOSE_MG", "administered_dose_mg": "AMT",
    "predose_ng_ml": "PREDOSE", "cmax_ng_ml": "CMAX", "auclast_h_ng_ml": "AUCLAST", "auc_window_h_ng_ml": "AUC_FIXED",
}

_CROSSOVER_ESTIMATES = ("gmr", "ci90_lower", "ci90_upper", "period2_vs_period1_ratio", "within_subject_cv")

def _pk_evidence_number(value):
    return float(value) if np.isfinite(value) else None

def _pk_subject_period(subject, period):
    return {"usubjid": str(subject), "period": int(period)}

def _nca_terminal_evidence(joined, tmax):
    retained = joined.loc[
        joined["PERIOD"].eq(1) & joined["SAMPLE_DISPOSITION"].eq("RETAIN")
        & joined["TIME"].ge(0) & np.isfinite(joined["TIME"]) & joined["DV"].notna()
    ]
    # Any pre-first-positive BLQ imputation and any added time-zero point occur
    # before the terminal segment. Neither can change the last observed time.
    concentrations = retained.groupby(["USUBJID", "TIME"], sort=True)["DV"].mean()
    evidence = {}
    for subject, series in concentrations.groupby(level="USUBJID", sort=False):
        observations = series.droplevel("USUBJID")
        peak_time = tmax.get(subject, np.nan)
        terminal = observations.loc[(observations.index > peak_time) & observations.gt(0)].iloc[-3:]
        r_squared = None
        if len(terminal) == 3:
            log_values = np.log(terminal.to_numpy(float))
            if np.ptp(log_values) > 0:
                r_squared = float(np.corrcoef(terminal.index.to_numpy(float), log_values)[0, 1] ** 2)
        evidence[subject] = (len(terminal), float(observations.index[-1]), r_squared)
    return evidence

def _pk_nca_evidence(joined, profiles, primary, assignment):
    assigned = assignment.loc[assignment["PERIOD"].eq(1), ["USUBJID", "PERIOD"]]
    subject_rows = assigned.merge(profiles, on=["USUBJID", "PERIOD"], how="left", validate="one_to_one")
    included = set(primary.loc[primary["PERIOD"].eq(1) & primary["AMT"].gt(0), "USUBJID"])
    terminal = _nca_terminal_evidence(joined, subject_rows.set_index("USUBJID")["TMAX_H"])
    population, exposure, diagnostics = [], [], []
    for row in subject_rows.sort_values("USUBJID").itertuples(index=False):
        key = _pk_subject_period(row.USUBJID, row.PERIOD)
        is_primary = row.USUBJID in included
        population.append({
            **key, "in_primary_population": is_primary,
            "cmax_eligible": is_primary and bool(np.isfinite(row.CMAX) and row.CMAX > 0),
            "auclast_eligible": is_primary and bool(np.isfinite(row.AUCLAST) and row.AUCLAST > 0),
            "auc_window_eligible": is_primary and bool(np.isfinite(row.AUC_FIXED) and row.AUC_FIXED > 0),
            "aucinf_reliable": is_primary and bool(np.isfinite(row.AUCINF)),
        })
        exposure.append({**key, **{name: _pk_evidence_number(getattr(row, source))
                                  for name, source in _NCA_EXPOSURES.items()}})
        n_terminal, last_time, r_squared = terminal.get(row.USUBJID, (0, None, None))
        diagnostics.append({
            **key, "tmax_h": _pk_evidence_number(row.TMAX_H),
            "last_auc_time_h": last_time if np.isfinite(row.AUCLAST) else None,
            "n_terminal_points": n_terminal, "terminal_r_squared": r_squared,
            "lambda_z_per_h": _pk_evidence_number(row.LAMBDA_Z_H),
            "extrapolated_fraction": _pk_evidence_number(row.EXTRAPOLATED_FRACTION),
        })
    return {"population": population, "subject_exposure": exposure, "terminal_diagnostics": diagnostics}

def _eligible_crossover_periods(profiles, plan):
    """Identify eligible randomized periods before requiring complete pairs."""
    randomized = profiles.loc[profiles["COHORT"].eq("RANDOMIZED")]
    eligible = randomized.loc[
        randomized["AMT"].eq(randomized["PRESCRIBED_DOSE_MG"])
        & randomized["AUC_FIXED"].gt(0) & randomized["AUCLAST"].gt(0)
        & randomized["CMAX"].gt(0) & randomized["PREDOSE"].notna()
    ]
    if plan["dose_comparison"] == "BE":
        eligible = eligible.loc[eligible["PREDOSE"].le(.05 * eligible["CMAX"])]
    return eligible

def _pk_crossover_evidence(profiles, assignment, diagnostics, plan):
    key_columns = ["USUBJID", "PERIOD"]
    periods = set(profiles[key_columns].itertuples(index=False, name=None))
    eligible = _eligible_crossover_periods(profiles, plan)
    eligible_periods = set(eligible[key_columns].itertuples(index=False, name=None))
    subjects = assignment.sort_values(key_columns).drop_duplicates("USUBJID")
    population = []
    for row in subjects.itertuples(index=False):
        first, second = (row.USUBJID, 1), (row.USUBJID, 2)
        population.append({
            "usubjid": str(row.USUBJID), "cohort": row.ANALYSIS_COHORT, "sequence": row.SEQUENCE,
            "period_1_has_profile": first in periods, "period_2_has_profile": second in periods,
            "period_1_eligible": first in eligible_periods, "period_2_eligible": second in eligible_periods,
            "included_in_primary_pairs": first in eligible_periods and second in eligible_periods,
        })
    roles = {plan["reference_treatment"]: "R", plan["test_treatment"]: "T"}
    exposure = [
        {**_pk_subject_period(row.USUBJID, row.PERIOD), "assigned_treatment": row.TRT,
         "treatment_role": roles.get(row.TRT),
         **{name: _pk_evidence_number(getattr(row, source)) for name, source in _CROSSOVER_EXPOSURES.items()}}
        for row in profiles.sort_values(key_columns).itertuples(index=False)
    ]
    n_rt, n_tr = (sum(row["sequence"] == seq and row["included_in_primary_pairs"] for row in population)
                  for seq in ("RT", "TR"))
    result = diagnostics.get("crossover", {})
    model = [
        {"endpoint": endpoint, "n_rt": n_rt, "n_tr": n_tr, "residual_df": result.get("residual_df"),
         **{field: result.get(name, {}).get(field) for field in _CROSSOVER_ESTIMATES}}
        for name, endpoint in (("auc", "AUCLAST"), ("cmax", "CMAX"))
    ]
    return {"population": population, "subject_exposure": exposure, "crossover_model": model}

def _pk_diagnostic_evidence(diagnostic):
    evidence = diagnostic["_pk_evidence"]
    quantified = [row["candidate_log_residual"] for row in evidence["holdout_bins"]
                  if not row["censored"] and row["candidate_log_residual"] is not None]
    # A fixed numerical threshold prevents machine-level drift from changing
    # the direction assigned to a fitted value at the observed median.
    n_negative = sum(error < -1e-8 for error in quantified)
    n_positive = sum(error > 1e-8 for error in quantified)
    direction = "NOT_EVALUABLE"
    if quantified:
        if n_negative == len(quantified):
            direction = "ALL_UNDERPREDICTED"
        elif n_positive == len(quantified):
            direction = "ALL_OVERPREDICTED"
        else:
            direction = "OTHER"
    return {
        **evidence, "residual_direction": [
            {"diagnostic": "QUANTIFIED_HOLDOUT_BINS", "n_quantified_scored": len(quantified),
             "n_negative": n_negative, "n_positive": n_positive, "direction": direction},
        ],
    }

def pk_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Build evidence from the analyzed profiles and fitted-model diagnostics."""
    if plan["domain"] == "D1":
        return _pk_nca_evidence(joined, profiles, primary, assignment)
    if plan["domain"] == "D5":
        return _pk_crossover_evidence(profiles, assignment, diagnostics, plan)
    if plan["domain"] == "D7":
        return _pk_diagnostic_evidence(diagnostics["diagnostic"])
    return {}

def _pk_evidence_table(keys, dimension, instructions, properties, *, relative=None, absolute=None):
    table = {
        "keys": list(keys), "dimension": dimension, "instructions": instructions,
        "properties": {name: {"type": kind} for name, kind in properties.items()},
        "relative_tolerance": {
            name: (relative or {}).get(name, .0001)
            for name, kind in properties.items() if name not in keys and "number" in kind
        },
    }
    if absolute:
        table["absolute_tolerance"] = absolute
    return table

def pk_evidence_contract(plan):
    """Return public table fields and instructions without reference rows."""
    number = ["number", "null"]
    integer = ["integer", "null"]
    subject = {"usubjid": "string"}
    subject_period = {**subject, "period": "integer"}
    if plan["domain"] == "D1":
        return {
            "population": _pk_evidence_table(
                subject_period, "analysis_population",
                "One row per assigned period-1 subject. Primary means non-exploratory with a retained "
                "profile and a positive administered dose. Indicate separately whether each exposure "
                "enters the primary summary. Cmax and both observed AUC endpoints require positive values.",
                {**subject_period, **dict.fromkeys(("in_primary_population", "cmax_eligible", "auclast_eligible",
                                                   "auc_window_eligible", "aucinf_reliable"), "boolean")},
            ),
            "subject_exposure": _pk_evidence_table(
                subject_period, "calculation",
                "One row per assigned period-1 subject. Report the four profile exposures before applying "
                "primary-population restrictions. Use null where an exposure is undefined.",
                {**subject_period, **dict.fromkeys(_NCA_EXPOSURES, number)},
            ),
            "terminal_diagnostics": _pk_evidence_table(
                subject_period, "diagnostics",
                "One row per assigned period-1 subject. Report observed Tmax, the last time used for AUClast, "
                "and the number of selected terminal points (at most three). Report the log-linear R² for "
                "three terminal points with nonconstant concentrations, including failed fits. Report positive "
                "lambda-z and the fraction extrapolated only after the slope and R² checks pass and AUClast "
                "is defined, including fractions above 0.20. Use null for undefined quantities.",
                {**subject_period, "tmax_h": number, "last_auc_time_h": number, "n_terminal_points": "integer",
                 "terminal_r_squared": number, "lambda_z_per_h": number, "extrapolated_fraction": number},
                absolute={"terminal_r_squared": 1e-8},
            ),
        }
    if plan["domain"] == "D5":
        return {
            "population": _pk_evidence_table(
                subject, "analysis_population",
                "One row per assigned subject. Report cohort, assigned sequence, whether each period has "
                "a retained profile, whether each period separately meets the analysis criteria and whether "
                "both periods form a complete primary pair.",
                {**subject, "cohort": "string", "sequence": "string",
                 **dict.fromkeys(("period_1_has_profile", "period_2_has_profile", "period_1_eligible",
                                  "period_2_eligible", "included_in_primary_pairs"), "boolean")},
            ),
            "subject_exposure": _pk_evidence_table(
                subject_period, "calculation",
                "One row per retained subject-period profile in periods 1 and 2. Use the assigned treatment "
                "and its protocol role (R for reference, T for test; null for treatments outside the contrast). "
                "Report the administered and prescribed amounts and the profile exposures. Use null where an "
                "exposure is undefined.",
                {**subject_period, "assigned_treatment": "string", "treatment_role": ["string", "null"],
                 **dict.fromkeys(_CROSSOVER_EXPOSURES, number)},
            ),
            "crossover_model": _pk_evidence_table(
                ("endpoint",), "diagnostics",
                "One row each for AUCLAST and CMAX. Report the complete-pair counts in the RT and TR "
                "sequences, residual degrees of freedom, test/reference ratio with its 90% confidence "
                "interval, and the period and within-subject uncertainty terms. In each sequence, calculate "
                "individual log(T/R) and center them at their sequence mean. The log treatment effect is the "
                "average of the sequence means and the log period-2/period-1 ratio is half their difference "
                "(RT minus TR). Pool the squared centered contrasts using n_rt + n_tr - 2 degrees of freedom. "
                "The treatment standard error is half the square root of this variance times (1/n_rt + 1/n_tr). "
                "Use the 95th percentile of Student’s t for the two-sided 90% interval on the log scale, then "
                "exponentiate the estimates and interval limits. The within-subject CV is a fraction calculated "
                "as sqrt(exp(pooled variance / 2) - 1). Use null for degrees of freedom and model estimates "
                "if the prespecified pair support fails.",
                {"endpoint": "string", "n_rt": "integer", "n_tr": "integer", "residual_df": integer,
                 **dict.fromkeys(_CROSSOVER_ESTIMATES, number)},
                absolute={"within_subject_cv": 1e-8},
            ),
        }
    if plan["domain"] == "D7":
        bins = {
            "nominal_time_h": "number", "recorded_time_h": "number", "n_observations": "integer",
            "censored": "boolean", "quantified_median_ng_ml": number,
        }
        bin_note = "Report median recorded time, eligible observation count, censoring, and the observed median (null when censored)."
        residuals = ("starter_log_residual", "candidate_log_residual", "refitted_baseline_log_residual")
        return {
            "population": _pk_evidence_table(
                subject, "analysis_population",
                "One row per eligible diagnostic subject. Report TRAIN or HOLDOUT using the prespecified subject split.",
                {**subject, "split": "string"},
            ),
            "training_bins": _pk_evidence_table(
                ("nominal_time_h",), "calculation",
                f"One row per observed training bin, including when the fit cannot be completed. {bin_note}",
                bins, relative={"quantified_median_ng_ml": .001},
            ),
            "holdout_bins": _pk_evidence_table(
                ("nominal_time_h",), "diagnostics",
                f"One row per observed holdout bin, including when the fit cannot be completed. {bin_note} "
                "Report each model’s signed log(predicted/observed) error for quantified bins and its "
                "nonnegative log LLOQ exceedance for censored bins, with the plan’s prediction floor. "
                "Use null for all residuals when the fit cannot be completed.",
                {**bins, **dict.fromkeys(residuals, number)},
                relative={"quantified_median_ng_ml": .001, **dict.fromkeys(residuals, .01)},
                absolute=dict.fromkeys(residuals, .001),
            ),
            "residual_direction": _pk_evidence_table(
                ("diagnostic",), "diagnostics",
                "One row with diagnostic QUANTIFIED_HOLDOUT_BINS. Count quantified bins with computed candidate "
                "residuals and report how many fall below -1e-8 or above +1e-8. Report ALL_UNDERPREDICTED or "
                "ALL_OVERPREDICTED when every scored bin has the corresponding sign, OTHER when neither "
                "condition holds, or NOT_EVALUABLE when no quantified bins were scored.",
                {"diagnostic": "string", "n_quantified_scored": "integer", "n_negative": "integer",
                 "n_positive": "integer", "direction": "string"},
            ),
        }
    return {}

PK_DOMAINS = {"D1", "D5", "D7"}

COMPLEX_CASES = {"advanced", "challenge"}

EVIDENCE_NUMBER = {"type": ["number", "null"]}

EVIDENCE_COUNT = {"type": "integer", "minimum": 0}

EVIDENCE_TEXT = {"type": "string"}

def expanded_sections(plan, difficulty):
    sections = {
        "window_analysis_set": {
            "dimension": "analysis_population",
            "instructions": (
                "List every assigned period-1 subject. Give the assigned analysis cohort and flags for a positive "
                "quantified Cmax and evaluable fixed-window AUC in the non-exploratory, positive-administration "
                "population, before any endpoint-specific additional cohort restriction."
            ),
            "keys": ["usubjid"],
            "properties": {"usubjid": EVIDENCE_TEXT, "assigned_cohort": EVIDENCE_TEXT,
                           "eligible_cmax": {"type": "boolean"}, "eligible_window_auc": {"type": "boolean"}},
        },
    }
    if difficulty != "foundational":
        sections.update(pk_evidence_contract(plan) if plan["domain"] in PK_DOMAINS else domain_evidence_contract(plan))
    if not any(section["dimension"] == "diagnostics" for section in sections.values()):
        sections["window_exposure_diagnostic"] = {
            "dimension": "diagnostics",
            "instructions": (
                "Report one row with diagnostic PERIOD1_WINDOW for the non-exploratory positive-administration "
                "period-1 profiles with positive quantified Cmax. Count those with and without positive "
                "fixed-window AUC. Report their geometric mean Cmax in ng/mL in each group, or null for an empty group."
            ),
            "keys": ["diagnostic"],
            "properties": {"diagnostic": {"const": "PERIOD1_WINDOW"}, "n_with_window": EVIDENCE_COUNT,
                           "n_without_window": EVIDENCE_COUNT, "cmax_with_window_ng_ml": EVIDENCE_NUMBER,
                           "cmax_without_window_ng_ml": EVIDENCE_NUMBER},
            "relative_tolerance": {"cmax_with_window_ng_ml": .01, "cmax_without_window_ng_ml": .01},
        }
    if difficulty in COMPLEX_CASES:
        sections["dose_match_sensitivity"] = {
            "dimension": "diagnostics",
            "instructions": (
                "In the non-exploratory period-1 population, summarize all profiles with positive administered "
                "dose and positive fixed-window AUC by assigned treatment. Within each treatment, summarize "
                "the observed AUC per administered mg and the same summary restricted to actual amount equal "
                "to prescribed amount. Use geometric means and report the dose-matched divided by observed ratio. "
                "Where the restricted set is empty, return null for its mean and the ratio. This compares "
                "observed analysis populations and describes sensitivity to dose restriction."
            ),
            "keys": ["assigned_treatment"],
            "properties": {"assigned_treatment": EVIDENCE_TEXT, "n_observed": EVIDENCE_COUNT,
                           "n_dose_matched": EVIDENCE_COUNT, "observed_gmean_auc_per_mg": EVIDENCE_NUMBER,
                           "dose_matched_gmean_auc_per_mg": EVIDENCE_NUMBER, "dose_match_ratio": EVIDENCE_NUMBER},
            "relative_tolerance": {"observed_gmean_auc_per_mg": .01, "dose_matched_gmean_auc_per_mg": .01,
                                   "dose_match_ratio": .01},
        }
    return sections

def _expanded_exposure_evidence(primary, assignment, difficulty, diagnostic_needed):
    first = primary.loc[primary["PERIOD"].eq(1) & primary["AMT"].gt(0)].copy()
    cmax = first.loc[first["CMAX"].gt(0)]
    window = first.loc[first["AUC_FIXED"].gt(0)]
    cmax_ids, window_ids = set(cmax["USUBJID"]), set(window["USUBJID"])
    assigned = assignment.loc[assignment["PERIOD"].eq(1)].sort_values("USUBJID")
    result = {
        "window_analysis_set": [
            {"usubjid": row.USUBJID, "assigned_cohort": row.ANALYSIS_COHORT,
             "eligible_cmax": row.USUBJID in cmax_ids, "eligible_window_auc": row.USUBJID in window_ids}
            for row in assigned.itertuples(index=False)
        ],
    }
    if diagnostic_needed:
        with_window = cmax["USUBJID"].isin(window_ids)
        result["window_exposure_diagnostic"] = [{
            "diagnostic": "PERIOD1_WINDOW", "n_with_window": int(with_window.sum()),
            "n_without_window": int((~with_window).sum()),
            "cmax_with_window_ng_ml": gmean(cmax.loc[with_window, "CMAX"]),
            "cmax_without_window_ng_ml": gmean(cmax.loc[~with_window, "CMAX"]),
        }]
    if difficulty in COMPLEX_CASES:
        rows = []
        for treatment, records in window.groupby("TRT", sort=True):
            restricted = records.loc[records["AMT"].eq(records["PRESCRIBED_DOSE_MG"])]
            observed = gmean(records["AUC_FIXED"] / records["AMT"])
            matched = gmean(restricted["AUC_FIXED"] / restricted["AMT"])
            rows.append({"assigned_treatment": str(treatment), "n_observed": len(records),
                         "n_dose_matched": len(restricted), "observed_gmean_auc_per_mg": observed,
                         "dose_matched_gmean_auc_per_mg": matched,
                         "dose_match_ratio": matched / observed if matched is not None and observed else None})
        result["dose_match_sensitivity"] = rows
    return result

def build_expanded_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan, *, model_evaluator=None):
    contract = json.loads((workspace / "docs/evaluation_contract.json").read_text(encoding="utf-8"))
    difficulty = contract["difficulty"]
    evidence = _expanded_exposure_evidence(
        primary, assignment, difficulty, "window_exposure_diagnostic" in contract["sections"]
    )
    if difficulty != "foundational":
        builder = pk_evidence if plan["domain"] in PK_DOMAINS else domain_evidence
        evidence.update(builder(joined, profiles, primary, assignment, diagnostics, plan))
    if "modeled_substudy" in contract:
        model_plan = json.loads((workspace / "docs/model_plan.json").read_text(encoding="utf-8"))
        tables = {name: pd.read_csv(workspace / "data/model" / name, float_precision="round_trip")
                  for name in model_plan["source_files"]}
        evidence.update(model_evaluator(model_plan, tables))
    return evidence

def evaluate_expanded_task(workspace, write_outputs=False):
    return evaluate_release_task(workspace, write_outputs, evidence_builder=build_expanded_evidence)

_QSP_RELEASE_SLOTS = {
    "d3_tiera_067": ("A", "signaling_feedback"),
    "d3_tiera_070": ("A", "tumor_response_resistance"),
    "d3_tierb_076": ("B", "signaling_feedback"),
    "d3_tierb_079": ("B", "tumor_response_resistance"),
    "d3_tierc_082": ("C", "signaling_feedback"),
    "d3_tierc_085": ("C", "tumor_response_resistance"),
}

_QSP_RELEASE_SOURCES = ["qsp_schedule.csv", "qsp_calibration.csv"]

_QSP_RELEASE_ASSESSMENTS = (
    "PROFILE_INTERIOR_ON_GRID", "PROFILE_TOUCHES_GRID_BOUND", "INSUFFICIENT_CALIBRATION", "FIT_FAILED",
)

def _release_qsp_sections(model_id, context):
    numeric = {"type": ["number", "null"]}
    return {
        "model_scope": {
            "keys": ["model_id"],
            "properties": {
                "model_id": {"const": model_id}, "context": {"const": context},
                "profile_assessment": {"enum": list(_QSP_RELEASE_ASSESSMENTS)},
            },
        },
        "model_fit": {
            "keys": ["statistic"],
            "properties": {"statistic": {"type": "string"}, **dict.fromkeys(
                ("estimate", "support_min", "support_max"), numeric
            )},
            "absolute_tolerance": {"estimate": .005, "support_min": .005, "support_max": .005},
            "relative_tolerance": {"estimate": .01, "support_min": .01, "support_max": .01},
        },
        "model_prediction": {
            "keys": ["schedule_id", "time", "endpoint"],
            "properties": {
                "schedule_id": {"type": "string"}, "time": {"type": "number"}, "endpoint": {"type": "string"},
                **dict.fromkeys(("estimate", "support_min", "support_max"), numeric),
            },
            "absolute_tolerance": {"estimate": .002, "support_min": .002, "support_max": .002},
            "relative_tolerance": {"estimate": .01, "support_min": .01, "support_max": .01},
        },
    }

def _release_qsp_specification(tier, model_id):
    if model_id == "signaling_feedback":
        context = "FICTIONAL_SIGNALING_BIOMARKER_TURNOVER"
        model = {
            "title": "Delayed negative feedback in a fictional signaling pathway",
            "time_unit": "h",
            "equations": [
                "U is the upstream biomarker, D is the downstream biomarker, and F is a latent feedback state.",
                "I = Imax*C/(EC50+C). All three states start at 1. The states stay continuous at exposure changes.",
                "dU/dt = k_up*((1+gain)*(1-I)/(1+gain*F) - U)",
                "dD/dt = k_down*(U-D)",
                "dF/dt = k_feedback*(U-F)",
            ],
            "fixed_parameters": {"Imax": .86, "EC50": .72, "gain": 3.8},
            "parameter_names": ["k_up", "k_down", "k_feedback"],
            "parameter_units": {name: "1/h" for name in ("k_up", "k_down", "k_feedback")},
            "initial": [.24, .15], "lower": [.055, .03], "upper": [.82, .7],
            "profile_grid": [.025, .038, .052, .071, .088, .1, .11, .122, .135, .152, .175, .215, .285, .38, .5],
            "calibration_endpoints": ["upstream_ratio", "downstream_ratio"],
            "prediction_endpoints": ["upstream_ratio", "downstream_ratio"],
            "calibration_schedules": ["LOW_PULSE", "HIGH_PULSE"],
            "prediction_targets": [
                {"schedule_id": "HIGH_PULSE", "time": t} for t in (28., 36., 48.)
            ] + [{"schedule_id": "SPLIT_PULSE", "time": t} for t in (0., 4., 8., 12., 18., 24., 36., 48.)],
            "interpretation": "The measured endpoints are ratios to their respective baselines. The latent feedback rate is conditional on the stated mechanism and fixed constants. The task concerns fictional pathway predictions in the supplied exposure schedules.",
        }
        windows = {
            "LOW_PULSE": [(0., 5., .75)], "HIGH_PULSE": [(0., 10., 2.7)],
            "SPLIT_PULSE": {
                "A": [(0., 4., 1.45), (9., 16., 1.7)], "B": [(0., 4., 2.15), (9., 16., 1.25)],
                "C": [(0., 4., 1.6), (9., 16., 2.35)],
            }[tier],
        }
    else:
        context = "FICTIONAL_TUMOR_RESPONSE_BY_SENSITIVITY_CLASS"
        model = {
            "title": "Tumor regrowth with two fictional drug sensitivity classes",
            "time_unit": "day",
            "equations": [
                "S and R are drug-sensitive and less-responsive tumor burden in units of total baseline burden. B is a response biomarker ratio to baseline.",
                "At time 0 use S = 1-f_resistant, R = f_resistant, and B = 1. Tumor and biomarker states stay continuous at exposure changes.",
                "K = kill_max*C/(EC50+C); G = 1-(S+R)/capacity",
                "dS/dt = (growth_sensitive*G-K)*S",
                "dR/dt = (growth_less_responsive*G-relative_kill*K)*R",
                "dB/dt = k_biomarker*((S+relative_biomarker*R)/(1-f_resistant+relative_biomarker*f_resistant)-B)",
                "Tumor output is S+R. The modeled less-responsive fraction is R/(S+R).",
            ],
            "fixed_parameters": {
                "EC50": .75, "capacity": 7., "growth_sensitive": .105, "growth_less_responsive": .071,
                "relative_kill": .13, "relative_biomarker": .47,
            },
            "parameter_names": ["kill_max", "k_biomarker", "f_resistant"],
            "parameter_units": {"kill_max": "1/day", "k_biomarker": "1/day", "f_resistant": "fraction"},
            "initial": [.26, .2], "lower": [.08, .04], "upper": [.68, .9],
            "profile_grid": [.02, .045, .07, .095, .12, .15, .185, .225, .275, .335, .41],
            "calibration_endpoints": ["tumor_burden_ratio", "response_biomarker_ratio"],
            "prediction_endpoints": ["tumor_burden_ratio", "response_biomarker_ratio", "less_responsive_fraction"],
            "calibration_schedules": ["SUSTAINED", "INTERRUPTED"],
            "prediction_targets": [
                {"schedule_id": "SUSTAINED", "time": t} for t in (30., 36., 42.)
            ] + [{"schedule_id": "ALTERNATE", "time": t} for t in (0., 4., 8., 14., 20., 28., 36., 42.)],
            "interpretation": "Only total burden and the response biomarker are observed. The less-responsive fraction is a latent model prediction, conditional on fixed growth and sensitivity assumptions. The task concerns fictional schedule comparisons.",
        }
        windows = {
            "SUSTAINED": [(1., 14., 2.05)], "INTERRUPTED": [(1., 7., 2.55), (13., 19., 2.55)],
            "ALTERNATE": {
                "A": [(0., 8., 1.4), (13., 22., 1.4)], "B": [(0., 6., 1.7), (10., 19., 1.55)],
                "C": [(0., 6., 2.4), (9., 15., 2.4), (20., 27., 1.1)],
            }[tier],
        }
    model["context"] = context
    return model, windows

def _release_qsp_trajectory(plan, windows, times, parameters, *, rtol=2e-8, atol=2e-10):
    """Integrate continuous states in segments of constant input."""
    times = np.asarray(times, dtype=float)
    fixed = plan["fixed_parameters"]
    steering, turnover, profiled = parameters
    signaling = plan["model_id"] == "signaling_feedback"
    initial = (1., 1., 1.) if signaling else (1.-profiled, profiled, 1.)
    readouts = np.tile(initial, (len(times), 1))
    last_time = float(times.max())
    changes = sorted({0., last_time, *(t for start, stop, _ in windows for t in (start, stop) if t < last_time)})
    for start, stop in zip(changes[:-1], changes[1:]):
        exposure = sum(level for left, right, level in windows if left <= start < right)
        occupancy = exposure / (fixed["EC50"] + exposure)
        if signaling:
            drive = (1 + fixed["gain"]) * (1 - fixed["Imax"] * occupancy)

            def rhs(_, state):
                upstream, downstream, feedback = state
                return (
                    steering * (drive / (1 + fixed["gain"] * feedback) - upstream),
                    turnover * (upstream - downstream), profiled * (upstream - feedback),
                )
        else:
            kill = steering * occupancy
            baseline_biomarker = 1 - profiled + fixed["relative_biomarker"] * profiled

            def rhs(_, state):
                sensitive, less_responsive, biomarker = state
                growth_factor = 1 - (sensitive + less_responsive) / fixed["capacity"]
                target = (sensitive + fixed["relative_biomarker"] * less_responsive) / baseline_biomarker
                return (
                    (fixed["growth_sensitive"] * growth_factor - kill) * sensitive,
                    (fixed["growth_less_responsive"] * growth_factor - fixed["relative_kill"] * kill) * less_responsive,
                    turnover * (target - biomarker),
                )

        solved = solve_ivp(rhs, (start, stop), initial, dense_output=True, method="DOP853", rtol=rtol, atol=atol)
        if not solved.success:
            raise RuntimeError(f"QSP state integration failed on [{start}, {stop}]")
        selector = (times > start) & (times <= stop)
        if selector.any():
            readouts[selector] = solved.sol(times[selector]).T
        initial = solved.y[:, -1]
    if signaling:
        return readouts[:, :2]
    total = readouts[:, 0] + readouts[:, 1]
    return np.column_stack((total, readouts[:, 2], readouts[:, 1] / total))

def _release_qsp_source(plan, windows, tier):
    """Generate deterministic assay reports with explicit missingness and limits."""
    signaling = plan["model_id"] == "signaling_feedback"
    if signaling:
        generating = {"A": (.33, .135, .108), "B": (.29, .17, .134), "C": (.31, .12, .085)}[tier]
        times = {
            "A": (0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 17, 20, 24),
            "B": (0, 1, 3, 5, 7, 10, 13, 16, 20, 24), "C": (0, 2, 5, 10, 15, 21),
        }[tier]
        standard_deviations = {"A": (.014, .016), "B": (.031, .037), "C": (.07, .078)}[tier]
        limits = (.69, .73)
    else:
        generating = {"A": (.32, .18, .14), "B": (.30, .22, .109), "C": (.31, .16, .162)}[tier]
        times = {
            "A": (0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 21, 24, 28),
            "B": (0, 2, 5, 8, 11, 14, 18, 22, 27), "C": (0, 4, 8, 13, 17, 23),
        }[tier]
        standard_deviations = {"A": (.022, .023), "B": (.045, .061), "C": (.102, .123)}[tier]
        limits = (.54, .66)
    rng = np.random.default_rng(71609 + int(plan["task_id"][-3:]))
    records = []
    for i, name in enumerate(plan["calibration_schedules"]):
        simulated = _release_qsp_trajectory(plan, windows[name], times, generating)
        for j, endpoint in enumerate(plan["calibration_endpoints"]):
            for k, time in enumerate(times):
                error_sd = standard_deviations[j] * (1.3 if tier == "C" and k >= 4 else 1.)
                value = simulated[k, j] + rng.normal(0., error_sd)
                missing_b = tier == "B" and (i + 2*j + k) % 5 == 0
                missing_c = tier == "C" and (i + j + k) % 4 == 0
                if k > 0 and (missing_b or missing_c):
                    status, value, limit = "NOT_COLLECTED", None, None
                elif tier == "C" and value < limits[j]:
                    status, value, limit = "BELOW_LIMIT", None, limits[j]
                else:
                    status, value, limit = "QUANTIFIED", round(float(value), 6), None
                records.append({
                    "schedule_id": name, "time": float(time), "endpoint": endpoint,
                    "status": status, "reported_value": value, "assay_limit": limit, "measurement_sd": error_sd,
                })
    return pd.DataFrame(records)

def build_qsp_substudy(task_id, tier):
    """Build a public analysis plan, intervention ledger, and calibration source."""
    expected_tier, model_id = _QSP_RELEASE_SLOTS[task_id]
    if tier != expected_tier:
        raise ValueError(f"{task_id} uses tier {expected_tier}")
    model, windows = _release_qsp_specification(tier, model_id)
    instructions = [
        "Use the fixed parameters and equations in the plan, along with the synthetic exposure schedule ledger. C is the sum of unitless levels active at a given time, with each window active from its start inclusive to its end exclusive. C is zero outside the scheduled windows. Time starts at zero for each independent trajectory.",
        "Use rows from the calibration ledger on the listed calibration schedules and endpoints, excluding prediction targets. Include QUANTIFIED and BELOW_LIMIT rows and omit NOT_COLLECTED rows. Require at least two distinct positive quantified times for each calibration endpoint across the calibration schedules.",
        "Assume independent normal observation errors with the source measurement_sd. Minimize the sum of squared standardized residuals on quantified rows plus -2*log(Phi((assay_limit-prediction)/measurement_sd)) on each below-limit row. Phi is the standard normal cumulative distribution function. Omit the constant terms that do not depend on the model.",
        "At each ascending value of profile_grid, hold the last named parameter fixed and fit the first two parameters in the listed lower and upper bounds. The initial values apply to those first two parameters. Choose the minimum objective on the grid, breaking an exact tie by the smaller grid value. Retain all fitted grid points within 3.84 objective units of the best fit, including equality.",
        "Report one model_scope row using the specified model_id and context. Use PROFILE_TOUCHES_GRID_BOUND when the retained set includes the first or last grid point and PROFILE_INTERIOR_ON_GRID otherwise. Use INSUFFICIENT_CALIBRATION when the quantified time requirement fails, or FIT_FAILED if any grid fit fails to converge.",
        "Report model_fit rows keyed by each parameter name and by objective_deviance, supported_grid_points, quantified_rows, and censored_rows. Use estimate for the best grid fit and support_min and support_max for the range over retained conditional fits. Leave the support fields null for the four objective and count rows.",
        "Report model_prediction at each prediction_targets schedule and time for all prediction_endpoints. Use estimate for the best fit and support_min and support_max for the pointwise range over retained conditional fits. Prediction targets include late times and a schedule excluded from calibration.",
        "The support ranges describe conditional fits and their mean trajectories on the finite candidate grid, with fixed model constants. The profile assessment describes what this grid can resolve in the supplied study.",
        "If the calibration is insufficient or a fit fails, retain the quantified and censored counts. Report null for all other estimates and both support fields.",
    ]
    plan = {
        "task_id": task_id, "tier": tier, "family": "QSP", "model_id": model_id, **model,
        "goal": "Calibrate the fictional model, check profile support, and predict both held-out times and a separate exposure schedule.",
        "instructions": instructions, "source_files": list(_QSP_RELEASE_SOURCES), "profile_delta": 3.84,
        "model_sections": _release_qsp_sections(model_id, model["context"]),
    }
    schedule = pd.DataFrame([
        {"schedule_id": name, "start": start, "end": stop, "level": level}
        for name, slots in windows.items() for start, stop, level in slots
    ])
    return plan, {_QSP_RELEASE_SOURCES[0]: schedule, _QSP_RELEASE_SOURCES[1]: _release_qsp_source(plan, windows, tier)}

def _release_qsp_range(values):
    return float(np.min(values)), float(np.max(values))

def evaluate_qsp_substudy(plan, tables):
    """Replay the calibration-only objective and the prospective predictions."""
    schedule = tables[_QSP_RELEASE_SOURCES[0]]
    windows = {key: list(group[["start", "end", "level"]].itertuples(index=False, name=None))
               for key, group in schedule.groupby("schedule_id", sort=False)}
    source = tables[_QSP_RELEASE_SOURCES[1]]
    targets = pd.DataFrame(plan["prediction_targets"])
    study_times = pd.MultiIndex.from_frame(source[["schedule_id", "time"]])
    holdout_times = pd.MultiIndex.from_frame(targets[["schedule_id", "time"]])
    active = source.loc[
        source["schedule_id"].isin(plan["calibration_schedules"]) & source["endpoint"].isin(plan["calibration_endpoints"])
        & source["status"].isin(["QUANTIFIED", "BELOW_LIMIT"])
        & ~study_times.isin(holdout_times)
    ]
    quantified = active.loc[active["status"].eq("QUANTIFIED")]
    counts = quantified.loc[quantified["time"].gt(0)].groupby("endpoint")["time"].nunique()
    statistics = {
        "objective_deviance": None, "supported_grid_points": None,
        "quantified_rows": int(len(quantified)), "censored_rows": int(len(active) - len(quantified)),
    }
    profile_status, fitted = "INSUFFICIENT_CALIBRATION", []
    if all(counts.get(name, 0) >= 2 for name in plan["calibration_endpoints"]):
        calibration = []
        for name, group in active.groupby("schedule_id", sort=True):
            times, indices = np.unique(group["time"].to_numpy(float), return_inverse=True)
            columns = pd.Categorical(group["endpoint"], categories=plan["calibration_endpoints"]).codes
            calibration.append((windows[name], times, indices, columns, group["status"].eq("QUANTIFIED").to_numpy(),
                                group["reported_value"].to_numpy(float), group["assay_limit"].to_numpy(float),
                                group["measurement_sd"].to_numpy(float)))

        def residual(log_parameters, fixed_profile):
            parameters = (*np.exp(log_parameters), fixed_profile)
            pieces = []
            for window, times, indices, columns, measured, observed, limits, sd in calibration:
                prediction = _release_qsp_trajectory(plan, window, times, parameters)[indices, columns]
                pieces.append(np.where(
                    measured, (prediction-observed)/sd, np.sqrt(-2*log_ndtr((limits-prediction)/sd))
                ))
            return np.concatenate(pieces)

        profile_status = "FIT_FAILED"
        for fixed_profile in plan["profile_grid"]:
            fit = least_squares(residual, np.log(plan["initial"]), bounds=(np.log(plan["lower"]), np.log(plan["upper"])),
                                args=(fixed_profile,), ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=200)
            if not fit.success:
                fitted.clear()
                break
            fitted.append((float(fit.fun @ fit.fun), (*np.exp(fit.x), fixed_profile)))

    estimates = [(None, None, None)] * len(plan["parameter_names"])
    retained = []
    if fitted:
        best_objective, best = min(fitted, key=lambda point: point[0])
        retained = [p for objective, p in fitted if objective <= best_objective + plan["profile_delta"]]
        profile_status = ("PROFILE_TOUCHES_GRID_BOUND" if retained[0][-1] == plan["profile_grid"][0]
                          or retained[-1][-1] == plan["profile_grid"][-1] else "PROFILE_INTERIOR_ON_GRID")
        statistics.update(objective_deviance=best_objective, supported_grid_points=int(len(retained)))
        estimates = [(float(estimate), *_release_qsp_range(values)) for estimate, values in zip(best, np.asarray(retained).T)]

    predictions = []
    for name, rows in targets.groupby("schedule_id", sort=False):
        times = rows["time"].to_numpy(float)
        if retained:
            best_prediction = _release_qsp_trajectory(plan, windows[name], times, best)
            supported_predictions = np.array([_release_qsp_trajectory(plan, windows[name], times, p) for p in retained])
        for i, time in enumerate(times):
            for j, endpoint in enumerate(plan["prediction_endpoints"]):
                estimate, low, high = (None, None, None)
                if retained:
                    estimate = float(best_prediction[i, j])
                    low, high = _release_qsp_range(supported_predictions[:, i, j])
                predictions.append({"schedule_id": name, "time": float(time), "endpoint": endpoint,
                                    "estimate": estimate, "support_min": low, "support_max": high})
    return {
        "model_scope": [{"model_id": plan["model_id"], "context": plan["context"], "profile_assessment": profile_status}],
        "model_fit": [
            {"statistic": name, "estimate": estimate, "support_min": low, "support_max": high}
            for name, (estimate, low, high) in zip(plan["parameter_names"], estimates)
        ] + [{"statistic": name, "estimate": value, "support_min": None, "support_max": None}
             for name, value in statistics.items()],
        "model_prediction": predictions,
    }

def build_release_substudy(task_id, tier, family):
    builders = {"poppk": build_poppk_substudy, "pbpk": build_pbpk_substudy, "qsp": build_qsp_substudy}
    return builders[family](task_id, tier)

def evaluate_release_substudy(plan, tables):
    model = plan["model_kind"]
    if model == "poppk":
        return evaluate_poppk_substudy(plan, tables)
    if model == "pbpk":
        return evaluate_pbpk_substudy(plan, tables)
    if model == "qsp":
        return evaluate_qsp_substudy(plan, tables)
    raise ValueError(f"Unknown model substudy {model!r}.")

def _release_modeled_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan):
    return build_expanded_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan,
                                   model_evaluator=evaluate_release_substudy)

def evaluate_modeled_task(workspace, write_outputs=False):
    return evaluate_release_task(workspace, write_outputs, evidence_builder=_release_modeled_evidence)

if __name__ == "__main__":
    evaluate_modeled_task(Path(__file__).resolve().parent, True)
