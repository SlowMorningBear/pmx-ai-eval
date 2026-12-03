"""Validate observable PK distributions against pinned public human cohorts."""

from __future__ import annotations

import argparse
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from synthetic_factory.reference_exposure import log_auc, standardize_records

MANIFEST = Path("docs/calibration/external_v22/sources.json")
USER_AGENT = "pmx-ai-eval-external-validation"
DOMAIN_MECHANISM_SOURCES = {
    ("D1", "1cpt_linear_oral"): ("theophylline",),
    ("D1", "2cpt_iv_infusion"): ("remifentanil", "schnider_propofol_60min"),
    ("D6", "mab_tmdd_time_varying_cl"): ("nimotuzumab",),
}
ORAL_MATCH = {
    0.0: (0.0, 0.0), 0.5: (0.14, 0.6), 1.0: (0.18, 1.1),
    2.0: (0.30, 2.0), 4.0: (0.65, 2.6), 6.0: (0.45, 2.6),
    8.0: (0.55, 3.0), 12.0: (0.50, 4.5),
}
IV_MATCH = {
    0.0: (5 / 60, 0.0),
    0.5: (5 / 60, 0.0),
    1.0: (5 / 60, 0.0),
    2.0: (10 / 60, 0.0),
    3.0: (10 / 60, 0.0),
}
REMIFENTANIL_MATCH = {
    0.0: (2 / 60, 0.0),
    0.5: (3 / 60, 0.0),
    1.0: (3 / 60, 0.0),
}
MEDIAN_MIN_N = 8
TAIL_MIN_PER_DECILE = 5
TAIL_PROB = 0.10
TAIL_TARGET_JOINT_PROB = 0.95
MIN_COVERAGE = 0.8
RATIO_LIMIT = 2.0
FULL_TASK_DOSE_MG = 100.0
ELIGIBLE_MEDIAN_POLICIES = {"oral_shape"}

# (reporting unit, comparison policy)
ORAL_METRICS = {
    "grid_tmax_h": ("h", "oral_shape"),
    "grid_cmax_per_mg": ("ng/mL/mg", "dose_basis_uncertain"),
    "grid_auc_0_12_per_mg": ("h·ng/mL/mg", "dose_basis_uncertain"),
    "c12_over_grid_cmax": ("ratio", "oral_shape"),
}
IV_REMIFENTANIL_METRICS = {
    "c30min_over_c_eoi": ("ratio", "infusion_duration_differs"),
    "c60min_over_c_eoi": ("ratio", "infusion_duration_differs"),
}
IV_60MIN_METRICS = {
    "c30min_over_c_eoi": ("ratio", "bolus_carryover_and_drug_class"),
    "c60min_over_c_eoi": ("ratio", "bolus_carryover_and_drug_class"),
    "c120min_over_c_eoi": ("ratio", "bolus_carryover_and_drug_class"),
    "c180min_over_c_eoi": ("ratio", "bolus_carryover_and_drug_class"),
}
MAB_METRICS = {
    "c168_over_cmax": ("ratio", "mab_dose_regimen_and_sampling_differ"),
    "cmax_per_mg": ("ng/mL/mg", "mab_nonlinear_tmdd_and_regimen"),
    "auc_0_168_per_mg": ("h·ng/mL/mg", "mab_nonlinear_tmdd_and_regimen"),
}


def tail_decile_joint_probability(n, min_per_tail=TAIL_MIN_PER_DECILE, tail_prob=TAIL_PROB):
    """Exact multinomial probability that both outer deciles contain >= min_per_tail subjects."""
    if n < 2 * min_per_tail:
        return 0.0
    p_lt = sum(
        math.comb(n, i) * (tail_prob ** i) * ((1.0 - tail_prob) ** (n - i))
        for i in range(min_per_tail)
    )
    p_both_lt = 0.0
    for i in range(min_per_tail):
        for j in range(min_per_tail):
            if i + j <= n:
                p_both_lt += (
                    math.comb(n, i) * math.comb(n - i, j)
                    * (tail_prob ** (i + j))
                    * ((1.0 - 2.0 * tail_prob) ** (n - i - j))
                )
    return 1.0 - 2.0 * p_lt + p_both_lt


def minimum_tail_sample_size(
    min_per_tail=TAIL_MIN_PER_DECILE,
    tail_prob=TAIL_PROB,
    target_prob=TAIL_TARGET_JOINT_PROB,
):
    """Return smallest integer N with joint decile-tail count probability >= target_prob."""
    n = 2 * min_per_tail
    while tail_decile_joint_probability(n, min_per_tail=min_per_tail, tail_prob=tail_prob) < target_prob:
        n += 1
    return n


TAIL_MIN_N = minimum_tail_sample_size()


def read_source_bytes(source, cache):
    contents = {}
    for kind in ("data", "documentation"):
        artifact = source[kind]
        path = cache / artifact["url"].rsplit("/", 1)[-1]
        if path.exists():
            data = path.read_bytes()
        else:
            request = Request(artifact["url"], headers={"User-Agent": USER_AGENT})
            with urlopen(request, timeout=40) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != artifact["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {path.name}")
        if not path.exists():
            path.write_bytes(data)
        contents[kind] = data
    return contents


def read_source(source, cache):
    contents = read_source_bytes(source, cache)
    fmt = source.get("format", "csv")
    if fmt == "csv":
        return pd.read_csv(BytesIO(contents["data"]))
    if fmt == "xlsx":
        xl = pd.ExcelFile(BytesIO(contents["data"]))
        return {
            "Studies": xl.parse("Studies", header=1),
            "PK-Profiles": xl.parse("PK-Profiles"),
        }
    if fmt == "rda":
        import rdata
        parsed = rdata.parser.parse_data(contents["data"])
        converted = rdata.conversion.convert(parsed)
        return converted[source["object_name"]]
    raise ValueError(f"Unsupported source format: {fmt}")


def match_sample(samples, target, bounds):
    tolerance, max_span = bounds
    distances = np.abs(samples.index.to_numpy() - target)
    if len(distances) == 0:
        return np.nan
    i = distances.argmin()
    if distances[i] <= tolerance:
        return samples.iloc[i]
    j = samples.index.searchsorted(target)
    if max_span == 0 or j == 0 or j == len(samples):
        return np.nan
    earlier, later = samples.index[j - 1:j + 1]
    if later - earlier > max_span:
        return np.nan
    left, right = samples.iloc[j - 1:j + 1]
    fraction = (target - earlier) / (later - earlier)
    return left * (right / left) ** fraction if 0 < right < left else left + (right - left) * fraction


def oral_metrics(samples, dose, density):
    peak_schedule = (1.0, 2.0, 4.0, 6.0) if density == "SPARSE" else tuple(t for t in ORAL_MATCH if t)
    matched = pd.Series({t: match_sample(samples, t, limits) for t, limits in ORAL_MATCH.items()})
    peak_points = matched.loc[list(peak_schedule)]
    out = dict.fromkeys(ORAL_METRICS, np.nan)
    if peak_points.isna().any() or peak_points.max() <= 0:
        return out
    peak = peak_points.max()
    out["grid_tmax_h"] = peak_points.idxmax()
    out["grid_cmax_per_mg"] = peak / dose
    if density == "RICH":
        out["c12_over_grid_cmax"] = matched.loc[12.0] / peak
        if pd.notna(matched.loc[0.0]):
            out["grid_auc_0_12_per_mg"] = log_auc(matched.index.to_numpy(), matched.to_numpy()) / dose
    return out


def iv_metrics(samples, infusion_h, match_spec=None, metric_names=None):
    spec = match_spec or REMIFENTANIL_MATCH
    names = metric_names or tuple(IV_REMIFENTANIL_METRICS)
    shifted = samples.copy()
    shifted.index = shifted.index - infusion_h
    end = match_sample(shifted, 0.0, spec[0.0])
    if not (pd.notna(end) and end > 0):
        return dict.fromkeys(names, np.nan)
    target_map = {
        "c30min_over_c_eoi": 0.5,
        "c60min_over_c_eoi": 1.0,
        "c120min_over_c_eoi": 2.0,
        "c180min_over_c_eoi": 3.0,
    }
    out = {}
    for metric in names:
        t_h = target_map[metric]
        val = match_sample(shifted, t_h, spec[t_h])
        out[metric] = val / end if pd.notna(val) else np.nan
    return out


def mab_metrics(samples, dose, density):
    """Compute first-dose descriptors and integrate only a supported fixed window."""
    out = dict.fromkeys(MAB_METRICS, np.nan)
    valid = samples.dropna().sort_index()
    valid = valid[np.isfinite(valid) & (valid.index >= 0) & (valid >= 0)]
    peak_window = valid[(valid.index > 0) & (valid.index <= 168)]
    cmax = float(peak_window.max())
    if not cmax > 0:
        return out
    out["cmax_per_mg"] = cmax / dose
    day7 = match_sample(valid[valid > 0], 168.0, (12.0, 0.0))
    if np.isfinite(day7):
        out["c168_over_cmax"] = float(day7) / cmax
    # Require a reported concentration at 0, one early sample and a measured
    # or bracketed 168 h end point. The upper bracket must be within 12 h.
    # There is deliberately no extrapolation to either boundary.
    window = valid[valid.index <= 180.0]
    if (density == "RICH" and 0.0 in window.index and len(window) >= 3
            and ((window.index > 0) & (window.index <= 24.0)).any()):
        right = match_sample(window, 168.0, (0.0, 180.0))
        if np.isfinite(right):
            exact = window[window.index < 168.0].copy()
            exact.loc[168.0] = right
            out["auc_0_168_per_mg"] = float(log_auc(exact.index.to_numpy(), exact.to_numpy())) / dose
    return out


def theophylline(frame):
    evaluations = {}
    sensitivities = {}
    doses = []
    for density in ("RICH", "SPARSE"):
        metrics, alternate = [], []
        for _, rows in frame.groupby("Subject"):
            samples = rows.set_index("Time")["conc"].sort_index().mul(1000)
            dose = (rows["Wt"] * rows["Dose"]).unique().item()
            if density == "RICH":
                doses.append(dose)
            metrics.append(oral_metrics(samples, dose, density))
            alternate.append(oral_metrics(samples, 300.0, density))
        evaluations[density] = pd.DataFrame(metrics)
        sensitivities[density] = pd.DataFrame(alternate)
    return evaluations, sensitivities, {
        "source_rows": len(frame), "source_subjects": int(frame["Subject"].nunique()),
        "selected_subjects": len(doses), "selected_rows": len(frame),
        "dose_mg_min": round(min(doses), 3), "dose_mg_max": round(max(doses), 3),
        "nonzero_predose_subjects": int(frame.loc[frame["Time"].eq(0) & frame["conc"].gt(0), "Subject"].nunique()),
    }


def remifentanil(frame):
    profiles, kept_rows, doses = [], 0, []
    for _, rows in frame.groupby("Subject"):
        positive = rows.loc[rows["Rate"].gt(0), "Rate"]
        first_zero = rows.loc[rows["Rate"].eq(0), "Time"].min()
        weight = rows["Wt"].unique().item()
        if first_zero != 10.0 or len(positive.unique()) != 1 or abs(positive.iloc[0] / weight - 3) > 0.05:
            continue
        if rows["Time"].min() != 0 or rows["Rate"].gt(0).ne(rows["Time"].lt(first_zero)).any():
            raise ValueError("Non-contiguous source infusion")
        total_ug = rows["Amt"].sum()
        if not np.isclose(total_ug / positive.iloc[0], first_zero, atol=0.01):
            raise ValueError("Source infusion amount and duration do not reconcile")
        doses.append(total_ug / 1000)
        concentration = rows.dropna(subset=["conc"]).set_index("Time")["conc"].sort_index()
        concentration.index = concentration.index / 60
        profiles.append(iv_metrics(concentration, first_zero / 60, REMIFENTANIL_MATCH, tuple(IV_REMIFENTANIL_METRICS)))
        kept_rows += len(rows)
    return pd.DataFrame(profiles), {
        "source_rows": len(frame), "source_subjects": int(frame["Subject"].nunique()),
        "selected_subjects": len(profiles), "selected_rows": kept_rows,
        "dose_mg_min": round(min(doses), 6), "dose_mg_max": round(max(doses), 6),
    }


def schnider_propofol_60min(sheets):
    """Extract descriptive profiles of the bolus followed by a 60-minute infusion."""
    studies = sheets["Studies"]
    profiles_df = sheets["PK-Profiles"]
    indiv = profiles_df[profiles_df["AvgType"].astype(str).str.lower().str.strip() == "individual"]
    sch = indiv[indiv["Study"] == "Schnider 1998"].merge(studies, on="ID", how="left", suffixes=("", "_st"))
    sch = sch[
        sch["Route"].astype(str).str.upper().str.strip().eq("IV")
        & sch["Infusion duration [min]"].astype(str).str.strip().eq("0.33 + 60")
    ].copy()
    sch["subj_base"] = sch["Grouping"].astype(str).str.extract(r"(ID\d+)")[0]
    if sch["subj_base"].isna().any():
        raise ValueError("Unable to parse unique subject identifier in Schnider 1998")
    first_ids = sch.sort_values("Grouping").groupby("subj_base")["ID"].first().tolist()
    dedup = sch[sch["ID"].isin(first_ids)].copy()

    infusion_start_min, infusion_duration_min = 60.0, 60.0
    records, predose_ratios, conflicting_sessions = [], [], []
    for _, rows in dedup.groupby("ID"):
        # Source worksheet reports the bolus and infusion amounts separately
        # in mg/kg. The primary study's infusion groups are 25/50/100/200
        # µg/kg/min. Do not repair inconsistent dose metadata by guessing.
        clocks = rows["Times of Administration"].unique().tolist()
        units = rows["Dose Unit"].unique().tolist()
        times_units = rows["TimeUnit"].unique().tolist()
        if clocks != ["0 + 60"] or units != ["mg/kg"] or times_units != ["min"]:
            raise ValueError("Unrecognized administration clock or units in Schnider 1998")
        _, infusion_amount = rows["Dose"].astype(str).unique().item().split("+")
        infusion_mg_kg = float(infusion_amount)
        rate_ug_kg_min = infusion_mg_kg * 1000 / infusion_duration_min
        if rate_ug_kg_min not in (25., 50., 100., 200.):
            conflicting_sessions.append(rows["Grouping"].iloc[0])
            continue
        rows = rows.sort_values("Time")
        before_infusion = rows["Time"].between(infusion_start_min - 5, infusion_start_min, inclusive="left")
        pre = pd.to_numeric(rows.loc[before_infusion, "Avg"], errors="coerce").dropna()
        inf_rows = rows[rows["Time"] >= infusion_start_min]
        conc = pd.to_numeric(inf_rows["Avg"], errors="coerce").dropna()
        times_h = (inf_rows.loc[conc.index, "Time"].to_numpy(float) - infusion_start_min) / 60.0
        series = pd.Series(conc.to_numpy(float), index=times_h).groupby(level=0).mean().sort_index()
        infusion_h = infusion_duration_min / 60
        eoi = match_sample(series, infusion_h, IV_MATCH[0.0])
        if len(pre) and pd.notna(eoi) and eoi > 0:
            predose_ratios.append(float(pre.iloc[-1]) / float(eoi))
        records.append(iv_metrics(series, infusion_h, IV_MATCH, tuple(IV_60MIN_METRICS)))

    return pd.DataFrame(records), {
        "source_study": "Schnider 1998",
        "source_rows_schnider": int(len(sch)),
        "source_profiles_schnider": int(sch["ID"].nunique()),
        "selected_subjects_before_dose_check": int(dedup["subj_base"].nunique()),
        "excluded_sessions_inconsistent_infusion_dose": sorted(conflicting_sessions),
        "selected_subjects": len(records),
        "selected_rows": int((~dedup["Grouping"].isin(conflicting_sessions)).sum()),
        "infusion_start_after_bolus_min": infusion_start_min,
        "infusion_duration_min": infusion_duration_min,
        "pre_infusion_observed_concentration_over_c_eoi_p50": (
            round(float(np.median(predose_ratios)), 4) if predose_ratios else None
        ),
        "bolus_concentration_subtracted": False,
        "deduplication_rule": "First alphabetical session ('a') per unique subject ID",
    }


def nimotuzumab(frame):
    """Extract longitudinal individual human mAb profiles from nlmixr2data::nimoData."""
    obs = frame[frame["EVID"].eq(0)].copy()
    obs["conc_ng_ml"] = np.exp(pd.to_numeric(obs["DV"], errors="coerce")) * 1000.0
    doses_all = frame[frame["EVID"].eq(1)]
    occ1_records, doses, infusion_hours = [], [], []
    occ10_accum, occ10_day21 = [], 0
    for subject, subject_doses in doses_all.groupby("ID"):
        rows = obs[obs["ID"].eq(subject)]
        first_dose = subject_doses[subject_doses["OCC"].eq(1)]
        if len(first_dose) != 1:
            raise ValueError("Expected one recorded first dose per nimotuzumab subject")
        dose1 = first_dose.iloc[0]
        dose = float(dose1["AMT"])
        if not (np.isfinite(dose) and dose > 0):
            raise ValueError("Missing or invalid first-dose amount")
        doses.append(dose)
        if "RATE" in dose1 and dose1["RATE"] > 0:
            infusion_hours.append(dose / float(dose1["RATE"]))
        next_dose = subject_doses.loc[subject_doses["TIME"] > dose1["TIME"], "TIME"].min()
        g1 = rows[rows["OCC"].eq(1)]
        if pd.notna(next_dose):
            g1 = g1[g1["TIME"] <= next_dose]
        s1 = g1.groupby("TAD")["conc_ng_ml"].mean()
        g10 = rows[rows["OCC"].eq(10)]
        s10 = g10.groupby("TAD")["conc_ng_ml"].mean()
        occ1_records.append(mab_metrics(s1, dose, "RICH"))
        if len(s1) and len(s10) and s1.max() > 0:
            occ10_accum.append(float(s10.max()) / float(s1.max()))
        occ10_day21 += int(np.isfinite(match_sample(s10, 504.0, (24.0, 0.0))))
    df_rich = pd.DataFrame(occ1_records, columns=MAB_METRICS)
    return {"RICH": df_rich, "SPARSE": df_rich.copy()}, {
        "source_rows": int(len(frame)),
        "source_dose_rows": int(len(doses_all)),
        "source_obs_rows": int(len(obs)),
        "source_subjects": int(frame["ID"].nunique()),
        "selected_subjects": int(len(doses)),
        "dose_mg_levels": sorted(int(d) for d in set(doses)),
        "first_infusion_hours_min": round(min(infusion_hours), 4) if infusion_hours else None,
        "first_infusion_hours_max": round(max(infusion_hours), 4) if infusion_hours else None,
        "first_infusion_hours_median": round(float(np.median(infusion_hours)), 4) if infusion_hours else None,
        "max_observation_time_h": round(float(obs["TIME"].max()), 2),
        "occ10_over_occ1_cmax_p50": round(float(np.median(occ10_accum)), 4) if occ10_accum else None,
        "occ10_day21_observed_subjects_not_compared": occ10_day21,
        "first_occasion_auc_0_168_supported_subjects": int(df_rich["auc_0_168_per_mg"].notna().sum()),
        "external_sampling_density": "Same observed cohort reused across both synthetic sampling strata",
        "distributed_vs_paper_obs_note": "321 observations in distributed nimoData vs 443 reported in Rodriguez-Vera et al. 2015",
    }


def synthetic_profiles(root, task, source_name):
    folder = root / "tasks" / task["task_id"]
    plan = json.loads((folder / "docs" / "analysis_plan.json").read_text())
    ledger = pd.read_csv(folder / "data" / "administration.csv")
    assignment = pd.read_csv(folder / "data" / "assignment.csv")
    adjudication = pd.read_csv(folder / "data" / "sample_adjudication.csv")
    observed = standardize_records(pd.read_csv(folder / task["data_file"], low_memory=False))
    selected = ledger.merge(assignment, on=["USUBJID", "PERIOD"], validate="one_to_one")
    if source_name == "nimotuzumab":
        selected = selected.loc[
            selected["PERIOD"].eq(1)
            & selected["ANALYSIS_COHORT"].ne("EXPLORATORY_LEAD_IN")
            & selected["ROUTE"].eq(plan["route"])
            & selected["INFUSION_DURATION_H"].eq(plan["infusion_duration_h"])
        ]
        arm_label = "ALL_IV_ARMS"
        dose_label = ";".join(format(d, "g") for d in plan["dose_levels"])
    else:
        selected = selected.loc[
            selected["PERIOD"].eq(1) & selected["ASSIGNED_TREATMENT"].eq(plan["reference_treatment"])
            & selected["ANALYSIS_COHORT"].ne("EXPLORATORY_LEAD_IN")
            & selected["ADMINISTERED_DOSE_MG"].eq(FULL_TASK_DOSE_MG) & selected["ROUTE"].eq(plan["route"])
            & selected["INFUSION_DURATION_H"].eq(plan["infusion_duration_h"])
        ]
        arm_label = plan["reference_treatment"]
        dose_label = FULL_TASK_DOSE_MG

    observations = observed.loc[observed["EVID"].eq(0) & observed["PERIOD"].eq(1)].copy()
    key = ["USUBJID", "NOMTIME"]
    rejected = adjudication.loc[adjudication["DECISION"].eq("EXCLUDE_SAMPLE") & adjudication["PERIOD"].eq(1), key]
    mask = pd.MultiIndex.from_frame(observations[key]).isin(pd.MultiIndex.from_frame(rejected))
    analyzed = observations.loc[~mask & observations["MDV"].eq(0) & observations["BLOQ"].eq(0)]
    density = observations[["USUBJID", "PK_DENSITY"]].drop_duplicates()
    selected = selected.merge(density, on="USUBJID", how="left", validate="one_to_one")
    if selected["PK_DENSITY"].isna().any():
        raise ValueError(f"Missing PK_DENSITY for scheduled subjects in {task['task_id']}")
    by_subject = dict(tuple(analyzed.groupby("USUBJID")))
    results = {"RICH": [], "SPARSE": []}
    for row in selected.itertuples():
        profile = by_subject.get(row.USUBJID, analyzed.iloc[:0])
        samples = profile.groupby("TIME")["DV"].mean().dropna()
        if source_name == "theophylline":
            values = oral_metrics(samples, row.ADMINISTERED_DOSE_MG, row.PK_DENSITY)
        elif source_name == "remifentanil":
            values = iv_metrics(samples, row.INFUSION_DURATION_H, REMIFENTANIL_MATCH, tuple(IV_REMIFENTANIL_METRICS))
        elif source_name == "schnider_propofol_60min":
            values = iv_metrics(samples, row.INFUSION_DURATION_H, IV_MATCH, tuple(IV_60MIN_METRICS))
        elif source_name == "nimotuzumab":
            values = mab_metrics(samples, row.ADMINISTERED_DOSE_MG, row.PK_DENSITY)
        else:
            raise ValueError(f"Unknown source: {source_name}")
        results[row.PK_DENSITY].append(values)

    columns = {
        "theophylline": ORAL_METRICS,
        "remifentanil": IV_REMIFENTANIL_METRICS,
        "schnider_propofol_60min": IV_60MIN_METRICS,
        "nimotuzumab": MAB_METRICS,
    }[source_name]
    schedules = observations.merge(selected[["USUBJID"]], on="USUBJID", validate="many_to_one")
    output = {group: pd.DataFrame(rows, columns=list(columns)) for group, rows in results.items()}
    schedule = {
        group: ";".join(format(t, "g") for t in sorted(rows["NOMTIME"].unique()))
        for group, rows in schedules.groupby("PK_DENSITY")
    }
    return output, arm_label, dose_label, schedule


def distribution(values):
    available = values.dropna()
    percentiles = available.quantile([0.1, 0.5, 0.9]).tolist()
    return {
        "n_total": len(values), "n_evaluable": len(available),
        "p10": percentiles[0], "p50": percentiles[1], "p90": percentiles[2],
    }


def compare(clinical, synthetic, policy):
    support = all(
        x["n_evaluable"] >= MEDIAN_MIN_N and x["n_evaluable"] >= MIN_COVERAGE * x["n_total"]
        for x in (clinical, synthetic)
    )
    ratio = synthetic["p50"] / clinical["p50"] if support and clinical["p50"] > 0 else np.nan
    tails = all(
        x["n_evaluable"] >= TAIL_MIN_N
        and x["n_evaluable"] >= MIN_COVERAGE * x["n_total"]
        and x["p10"] > 0
        for x in (clinical, synthetic)
    )
    if synthetic["n_total"] == 0:
        status = "NO_SYNTHETIC_STRATUM"
    elif not support:
        status = "INSUFFICIENT_SAMPLING_OR_N"
    elif policy not in ELIGIBLE_MEDIAN_POLICIES:
        status = "DESCRIPTIVE_COMPARISON"
    elif 1 / RATIO_LIMIT <= ratio <= RATIO_LIMIT:
        status = "WITHIN_PILOT_MEDIAN_BAND"
    else:
        status = "OUTSIDE_PILOT_MEDIAN_BAND"
    spread_ratio = np.nan
    if tails:
        spread_ratio = (synthetic["p90"] / synthetic["p10"]) / (clinical["p90"] / clinical["p10"])
    return {
        "synthetic_to_clinical_p50": ratio,
        "median_status": status,
        "both_tails_n_ge_100": tails,
        "synthetic_to_clinical_p90_p10_spread": spread_ratio,
    }


def pilot_expansion_gate(comparisons):
    """Report sample support and the additional evidence needed for expansion."""
    n_tail_eligible = int(comparisons["both_tails_n_ge_100"].sum())
    max_ext_n = int(comparisons["external_n_evaluable"].max())
    max_synthetic_n = int(comparisons["synthetic_n_evaluable"].max())
    return {
        "tail_min_n": TAIL_MIN_N,
        "tail_min_per_decile": TAIL_MIN_PER_DECILE,
        "tail_target_joint_probability": TAIL_TARGET_JOINT_PROB,
        "tail_exact_joint_probability_at_min_n": round(tail_decile_joint_probability(TAIL_MIN_N), 6),
        "n_comparisons_total": len(comparisons),
        "n_comparisons_meeting_tail_gate": n_tail_eligible,
        "max_external_evaluable_n": max_ext_n,
        "max_synthetic_evaluable_n": max_synthetic_n,
        "clinical_analyte_regimen_and_sampling_comparability": "NOT_ESTABLISHED",
        "agreement_at_prespecified_effect_and_precision_limits": "NOT_EVALUATED",
        "operational_grader_acceptance_for_expansion": "REQUIRES_SEPARATE_REVIEW",
        "pilot_expansion_allowed": False,
        "decision": "HOLD_AT_3_BASELINE_CASES",
        "rationale": (
            f"{n_tail_eligible} comparisons meet bilateral N >= {TAIL_MIN_N} and coverage "
            f"requirements (max external N = {max_ext_n}, max synthetic N = {max_synthetic_n}). "
            "Expansion also requires a matched comparator, prespecified effect and precision "
            "limits, and a separate review of the pilot grader."
        ),
    }


def validate(root, cache, out):
    manifest = json.loads((root / MANIFEST).read_text())
    oral, sensitivity, oral_audit = theophylline(read_source(manifest["sources"]["theophylline"], cache))
    iv_remi, remi_audit = remifentanil(read_source(manifest["sources"]["remifentanil"], cache))
    iv_60min, schnider_audit = schnider_propofol_60min(read_source(manifest["sources"]["schnider_propofol_60min"], cache))
    mab, nimo_audit = nimotuzumab(read_source(manifest["sources"]["nimotuzumab"], cache))

    catalog = json.loads((root / "catalog.json").read_text())
    records = []
    endpoint_map = {
        "theophylline": ORAL_METRICS,
        "remifentanil": IV_REMIFENTANIL_METRICS,
        "schnider_propofol_60min": IV_60MIN_METRICS,
        "nimotuzumab": MAB_METRICS,
    }
    for task in catalog["tasks"]:
        sources = DOMAIN_MECHANISM_SOURCES.get((task["domain"], task["pk_mechanism"]))
        if not sources:
            continue
        for source in sources:
            synthetic, arm_label, dose_label, schedules = synthetic_profiles(root, task, source)
            for density, synthetic_values in synthetic.items():
                if source == "theophylline":
                    external_values = oral[density]
                elif source == "remifentanil":
                    external_values = iv_remi
                elif source == "schnider_propofol_60min":
                    external_values = iv_60min
                else:
                    external_values = mab[density]
                for metric, (unit, policy) in endpoint_map[source].items():
                    clinical_stats = distribution(external_values[metric])
                    synthetic_stats = distribution(synthetic_values[metric])
                    alternate_p50 = np.nan
                    if policy == "dose_basis_uncertain":
                        alternate_p50 = distribution(sensitivity[density][metric])["p50"]
                    records.append({
                        "external_source": source,
                        "task_id": task["task_id"],
                        "tier": task["tier"],
                        "pk_density": density,
                        "synthetic_arm": arm_label,
                        "synthetic_nominal_hours": schedules.get(density, ""),
                        "synthetic_dose_mg": dose_label,
                        "metric": metric,
                        "unit": unit,
                        "comparison_scope": policy,
                        **{f"external_{k}": v for k, v in clinical_stats.items()},
                        **{f"synthetic_{k}": v for k, v in synthetic_stats.items()},
                        "external_p50_if_fixed_300_mg": alternate_p50,
                        **compare(clinical_stats, synthetic_stats, policy),
                    })
    if not records:
        raise ValueError("No eligible synthetic task records")
    df = pd.DataFrame(records)
    df.to_csv(out / "comparisons.csv", index=False, float_format="%.6g")
    audits = {
        "theophylline": oral_audit,
        "remifentanil": remi_audit,
        "schnider_propofol_60min": schnider_audit,
        "nimotuzumab": nimo_audit,
        "pilot_expansion_gate": pilot_expansion_gate(df),
    }
    (out / "source_audit.json").write_text(json.dumps(audits, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-root", type=Path, default=Path("."))
    parser.add_argument("--source-cache", required=True, type=Path, help="Local directory for pinned clinical sources")
    parser.add_argument("--out", required=True, type=Path, help="Directory for aggregate comparison artifacts")
    args = parser.parse_args()
    args.source_cache.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    validate(args.release_root, args.source_cache, args.out)


if __name__ == "__main__":
    main()
