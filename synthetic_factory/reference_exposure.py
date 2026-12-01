"""Data-to-analysis functions for the standalone synthetic PK reference."""

from __future__ import annotations

import numpy as np
import pandas as pd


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
