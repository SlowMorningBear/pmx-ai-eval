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
    terminal_r_squared = np.nan
    if len(terminal) == 3 and np.isfinite(last_auc):
        ts = terminal.index.to_numpy(float)
        log_cs = np.log(terminal.to_numpy(float))
        centered = ts - ts.mean()
        slope = np.dot(centered, log_cs - log_cs.mean()) / np.dot(centered, centered)
        resid = log_cs - (log_cs.mean() + slope * centered)
        variance = float(np.var(log_cs))
        if variance > 0:
            terminal_r_squared = 1 - float(np.mean(resid ** 2)) / variance
        if slope < 0 and terminal_r_squared >= .8:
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
        "LAST_AUC_TIME_H": float(times[-1]) if len(times) else np.nan,
        "TERMINAL_R_SQUARED": terminal_r_squared,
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

def evaluate_diagnostic_challenge(data: pd.DataFrame, mechanism: str) -> dict:
    """Fit and assess the public D7 median-profile challenge.

    Input must be normalized and contain ``USUBJID``, ``PERIOD``, ``TIME``,
    ``NOMTIME``, ``EVID``, ``DV``, ``BLOQ``, ``WT``, and ``AMT``. The caller
    retains unresolved suspect observations and documents independently
    substantiated corrections or exclusions before calling this function.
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

def calculate_metrics(joined, profiles, primary, plan):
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
        diagnostic = evaluate_diagnostic_challenge(pd.concat([analysis, distinct], ignore_index=True), plan["mechanism"])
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

def _evidence_number(value):
    return float(value) if np.isfinite(value) else None

def _nca_evidence(assignment, profiles):
    subjects = assignment.loc[assignment["PERIOD"].eq(1), ["USUBJID", "PERIOD", "ANALYSIS_COHORT"]]
    subjects = subjects.merge(profiles, on=["USUBJID", "PERIOD"], how="left", validate="one_to_one")
    evidence = {"population": [], "subject_exposure": [], "terminal_diagnostics": []}
    for row in subjects.sort_values("USUBJID").itertuples(index=False):
        key = {"usubjid": row.USUBJID, "period": int(row.PERIOD)}
        primary = row.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN" and row.AMT > 0
        evidence["population"].append({
            **key,
            "in_primary_population": bool(primary),
            "cmax_eligible": bool(primary and np.isfinite(row.CMAX) and row.CMAX > 0),
            "auclast_eligible": bool(primary and np.isfinite(row.AUCLAST) and row.AUCLAST > 0),
            "auc_window_eligible": bool(primary and np.isfinite(row.AUC_FIXED) and row.AUC_FIXED > 0),
            "aucinf_reliable": bool(primary and np.isfinite(row.AUCINF)),
        })
        evidence["subject_exposure"].append({
            **key,
            "cmax_ng_ml": _evidence_number(row.CMAX),
            "auclast_h_ng_ml": _evidence_number(row.AUCLAST),
            "auc_window_h_ng_ml": _evidence_number(row.AUC_FIXED),
            "aucinf_h_ng_ml": _evidence_number(row.AUCINF),
        })
        evidence["terminal_diagnostics"].append({
            **key,
            "tmax_h": _evidence_number(row.TMAX_H),
            "last_auc_time_h": _evidence_number(row.LAST_AUC_TIME_H),
            "terminal_r_squared": _evidence_number(row.TERMINAL_R_SQUARED),
            "lambda_z_per_h": _evidence_number(row.LAMBDA_Z_H),
            "extrapolated_fraction": _evidence_number(row.EXTRAPOLATED_FRACTION),
        })
    return evidence

# BEGIN repeat_nca_v1
"""Observed repeat-dose NCA. Also embedded in the standalone reference."""

import csv
import math
from pathlib import Path
from statistics import stdev

from scipy.stats import t as student_t


def _repeat_window(index, draws, times):
    bounds = {float(row["nominal_h"]): row for row in draws}
    start, end = bounds[0], bounds[24]
    day = int(index["day"])
    result = dict(subject=index["subject"], day=day, dose_id=index["dose_id"],
                  start_id=start["sample_id"], end_id=end["sample_id"],
                  auc_0_24=None, bridged_blq=False)
    if index["status"] != "GIVEN":
        return dict(result, status="NO_DOSE")
    origin = float(index["actual_h"])
    last = float(end["actual_h"])
    initial_blank = day == 1 and start["status"] == "BLQ"
    if (start["order"] != "PRE" or float(start["actual_h"]) != origin
            or not (initial_blank or start["status"] == "QUANTIFIED")):
        return dict(result, status="INVALID_START")
    if any(origin < clock < last or (clock == last and end["order"] != "PRE") for clock in times):
        return dict(result, status="REDOSED")
    if last != origin + 24 or end["status"] != "QUANTIFIED":
        return dict(result, status="INVALID_END")
    inside = [row for row in draws if origin < float(row["actual_h"]) < last]
    points = sorted((float(r["actual_h"]), float(r["ng_ml"])) for r in inside
                    if r["status"] == "QUANTIFIED")
    if not any(value > 0 for _, value in points):
        return dict(result, status="NO_INTERIOR")
    points.insert(0, (origin, 0. if initial_blank else float(start["ng_ml"])))
    points.append((last, float(end["ng_ml"])))
    segments = []
    for (a, x), (b, y) in zip(points, points[1:]):
        mean = (x - y) / math.log1p((x - y) / y) if x > y > 0 else (x + y) / 2
        segments.append((b - a) * mean)
    return dict(result, status="OK", auc_0_24=math.fsum(segments),
                bridged_blq=any(r["status"] == "BLQ" for r in inside))


def _repeat_inference(ratios):
    values = [row["log_ratio"] for row in ratios]
    n = len(values)
    center = math.fsum(values) / n if n else None
    se = stdev(values) / math.sqrt(n) if n > 1 else None
    radius = float(student_t.ppf(.95, n - 1)) * se if n > 1 else None
    return dict(analysis="DAY7_VS_DAY1", n_pairs=n,
                gmr=math.exp(center) if n else None, log_se=se,
                ci90_lower=math.exp(center - radius) if n > 1 else None,
                ci90_upper=math.exp(center + radius) if n > 1 else None,
                interpretation="OCCASION_COMPARISON")


def repeat_evidence(workspace):
    folder = Path(workspace) / "data/repeat"
    doses, samples = {}, {}
    with (folder / "doses.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            doses.setdefault(row["subject"], {})[int(row["day"])] = row
    with (folder / "samples.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            samples.setdefault((row["subject"], int(row["day"])), []).append(row)

    windows, pairs, ratios = [], [], []
    for subject, ledger in sorted(doses.items()):
        given = {d: float(r["actual_h"]) for d, r in ledger.items() if r["status"] == "GIVEN"}
        previous = [clock for d, clock in given.items() if d < 7]
        gap = given[7] - max(previous) if previous and 7 in given else None
        trough = next((float(r["ng_ml"]) for r in samples[subject, 7]
                       if r["order"] == "PRE" and float(r["actual_h"]) == 144
                       and r["status"] == "QUANTIFIED"), None)
        first, final = [_repeat_window(ledger[d], samples[subject, d], given.values()) for d in (1, 7)]
        windows.extend([first, final])
        a, b = first["auc_0_24"], final["auc_0_24"]
        if len(given) < 7:
            status = "INCOMPLETE_COURSE"
        elif a is None or b is None or min(a, b) <= 0:
            status = "INELIGIBLE_WINDOW"
        else:
            status = "PAIRED"
            ratios.append(dict(subject=subject, log_ratio=math.log(b / a)))
        pairs.append(dict(subject=subject, doses_given=len(given), status=status,
                          day7_predose_ng_ml=trough, prior_gap_h=gap))
    return dict(repeat_windows=windows, repeat_pairs=pairs, repeat_ratios=ratios,
                repeat_inference=[_repeat_inference(ratios)])
# END repeat_nca_v1
def evaluate_release_task(workspace, write_outputs=False):
    workspace = Path(workspace)
    plan = json.loads((workspace / "docs" / "analysis_plan.json").read_text())
    data = standardize_records(pd.read_csv(workspace / plan["primary_data"], low_memory=False))
    assignment = pd.read_csv(workspace / "data" / "assignment.csv")
    doses = pd.read_csv(workspace / "data" / "administration.csv")
    resolution = pd.read_csv(workspace / "data" / "sample_adjudication.csv")
    joined, profiles, primary, counts = assemble_analysis(data, assignment, doses, resolution, plan)
    metrics, diagnostics = calculate_metrics(joined, profiles, primary, plan)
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
        "benchmark_evidence": _nca_evidence(assignment, profiles) | repeat_evidence(workspace),
    }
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
        profiles.drop(columns=["LAST_AUC_TIME_H", "TERMINAL_R_SQUARED"]).to_csv(
            workspace / "analysis_subject_period.csv.gz", index=False, compression={"method": "gzip", "mtime": 0},
        )
        joined.loc[joined["SAMPLE_DISPOSITION"].ne("RETAIN"),
                   ["SOURCE_ROW", "USUBJID", "PERIOD", "NOMTIME", "TIME", "SAMPLE_DISPOSITION"]].to_csv(
            workspace / "sample_disposition.csv", index=False,
        )
    return solution

if __name__ == "__main__":
    evaluate_release_task(Path(__file__).resolve().parent, True)
