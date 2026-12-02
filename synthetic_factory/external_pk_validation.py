"""Validate observable PK distributions against two pinned human cohorts."""

from __future__ import annotations

import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

from synthetic_factory.reference_exposure import log_auc, standardize_records

MANIFEST = Path("docs/calibration/external_v22/sources.json")
MECHANISM_SOURCE = {
    "1cpt_linear_oral": "theophylline",
    "2cpt_iv_infusion": "remifentanil",
}
ORAL_MATCH = {0.0: (0.0, 0.0), 0.5: (0.14, 0.6), 1.0: (0.18, 1.1),
              2.0: (0.30, 2.0), 4.0: (0.65, 2.6), 6.0: (0.45, 2.6),
              8.0: (0.55, 3.0), 12.0: (0.50, 4.5)}
IV_MATCH = {0.0: (2 / 60, 0.0), 0.5: (3 / 60, 0.0), 1.0: (3 / 60, 0.0)}
MEDIAN_MIN_N = 8
TAIL_MIN_N = 20
MIN_COVERAGE = 0.8
RATIO_LIMIT = 2.0
FULL_TASK_DOSE_MG = 100.0

# (reporting unit, comparison policy)
ORAL_METRICS = {
    "grid_tmax_h": ("h", "oral_shape"),
    "grid_cmax_per_mg": ("ng/mL/mg", "dose_basis_uncertain"),
    "grid_auc_0_12_per_mg": ("h·ng/mL/mg", "dose_basis_uncertain"),
    "c12_over_grid_cmax": ("ratio", "oral_shape"),
}
IV_METRICS = {
    "c30min_over_c_eoi": ("ratio", "infusion_duration_differs"),
    "c60min_over_c_eoi": ("ratio", "infusion_duration_differs"),
}


def read_source(source, cache):
    contents = {}
    for kind in ("data", "documentation"):
        artifact = source[kind]
        path = cache / artifact["url"].rsplit("/", 1)[-1]
        if path.exists():
            data = path.read_bytes()
        else:
            with urlopen(artifact["url"], timeout=30) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != artifact["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {path.name}")
        if not path.exists():
            path.write_bytes(data)
        contents[kind] = data
    return pd.read_csv(BytesIO(contents["data"]))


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


def iv_metrics(samples, infusion_h):
    samples = samples.copy()
    samples.index = samples.index - infusion_h
    end, half_hour, hour = (match_sample(samples, target, bounds) for target, bounds in IV_MATCH.items())
    if not end > 0:
        return dict.fromkeys(IV_METRICS, np.nan)
    return {"c30min_over_c_eoi": half_hour / end, "c60min_over_c_eoi": hour / end}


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
        "source_rows": len(frame), "source_subjects": frame["Subject"].nunique(),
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
        profiles.append(iv_metrics(concentration, first_zero / 60))
        kept_rows += len(rows)
    return pd.DataFrame(profiles), {
        "source_rows": len(frame), "source_subjects": frame["Subject"].nunique(),
        "selected_subjects": len(profiles), "selected_rows": kept_rows,
        "dose_mg_min": round(min(doses), 6), "dose_mg_max": round(max(doses), 6),
    }


def synthetic_profiles(root, task):
    folder = root / "tasks" / task["task_id"]
    plan = json.loads((folder / "docs" / "analysis_plan.json").read_text())
    ledger = pd.read_csv(folder / "data" / "administration.csv")
    assignment = pd.read_csv(folder / "data" / "assignment.csv")
    adjudication = pd.read_csv(folder / "data" / "sample_adjudication.csv")
    observed = standardize_records(pd.read_csv(folder / task["data_file"], low_memory=False))
    selected = ledger.merge(assignment, on=["USUBJID", "PERIOD"], validate="one_to_one")
    selected = selected.loc[
        selected["PERIOD"].eq(1) & selected["ASSIGNED_TREATMENT"].eq(plan["reference_treatment"])
        & selected["ANALYSIS_COHORT"].ne("EXPLORATORY_LEAD_IN")
        & selected["ADMINISTERED_DOSE_MG"].eq(FULL_TASK_DOSE_MG) & selected["ROUTE"].eq(plan["route"])
        & selected["INFUSION_DURATION_H"].eq(plan["infusion_duration_h"])
    ]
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
        if row.ROUTE == "ORAL":
            values = oral_metrics(samples, row.ADMINISTERED_DOSE_MG, row.PK_DENSITY)
        else:
            values = iv_metrics(samples, row.INFUSION_DURATION_H)
        results[row.PK_DENSITY].append(values)
    columns = ORAL_METRICS if plan["route"] == "ORAL" else IV_METRICS
    schedules = observations.merge(selected[["USUBJID"]], on="USUBJID", validate="many_to_one")
    output = {group: pd.DataFrame(rows, columns=list(columns)) for group, rows in results.items()}
    schedule = {
        group: ";".join(format(t, "g") for t in sorted(rows["NOMTIME"].unique()))
        for group, rows in schedules.groupby("PK_DENSITY")
    }
    return output, plan, schedule


def distribution(values):
    available = values.dropna()
    percentiles = available.quantile([0.1, 0.5, 0.9]).tolist()
    return {
        "n_total": len(values), "n_evaluable": len(available),
        "p10": percentiles[0], "p50": percentiles[1], "p90": percentiles[2],
    }


def compare(clinical, synthetic, policy):
    ratio = synthetic["p50"] / clinical["p50"] if clinical["p50"] > 0 else np.nan
    support = all(x["n_evaluable"] >= MEDIAN_MIN_N and x["n_evaluable"] >= MIN_COVERAGE * x["n_total"]
                  for x in (clinical, synthetic))
    tails = all(x["n_evaluable"] >= TAIL_MIN_N and x["p10"] > 0 for x in (clinical, synthetic))
    if synthetic["n_total"] == 0:
        status = "NO_SYNTHETIC_STRATUM"
    elif not support:
        status = "INSUFFICIENT_SAMPLING_OR_N"
    elif policy != "oral_shape":
        status = "DESCRIPTIVE_COMPARISON"
    elif 1 / RATIO_LIMIT <= ratio <= RATIO_LIMIT:
        status = "WITHIN_PILOT_MEDIAN_BAND"
    else:
        status = "OUTSIDE_PILOT_MEDIAN_BAND"
    spread_ratio = np.nan
    if tails:
        spread_ratio = (synthetic["p90"] / synthetic["p10"]) / (clinical["p90"] / clinical["p10"])
    return {
        "synthetic_to_clinical_p50": ratio, "median_status": status,
        "both_tails_n_ge_20": tails, "synthetic_to_clinical_p90_p10_spread": spread_ratio,
    }


def validate(root, cache, out):
    manifest = json.loads((root / MANIFEST).read_text())
    oral, sensitivity, oral_audit = theophylline(read_source(manifest["sources"]["theophylline"], cache))
    iv, iv_audit = remifentanil(read_source(manifest["sources"]["remifentanil"], cache))
    catalog = json.loads((root / "catalog.json").read_text())
    records = []
    for task in catalog["tasks"]:
        source = MECHANISM_SOURCE.get(task["pk_mechanism"])
        if task["domain"] != "D1" or source is None:
            continue
        synthetic, plan, schedules = synthetic_profiles(root, task)
        for density, synthetic_values in synthetic.items():
            external_values = oral[density] if source == "theophylline" else iv
            endpoint_specs = ORAL_METRICS if source == "theophylline" else IV_METRICS
            for metric, (unit, policy) in endpoint_specs.items():
                clinical_stats = distribution(external_values[metric])
                synthetic_stats = distribution(synthetic_values[metric])
                alternate_p50 = np.nan
                if policy == "dose_basis_uncertain":
                    alternate_p50 = distribution(sensitivity[density][metric])["p50"]
                records.append({
                    "external_source": source, "task_id": task["task_id"], "tier": task["tier"],
                    "pk_density": density, "synthetic_arm": plan["reference_treatment"],
                    "synthetic_nominal_hours": schedules.get(density, ""),
                    "synthetic_dose_mg": FULL_TASK_DOSE_MG, "metric": metric, "unit": unit,
                    "comparison_scope": policy,
                    **{f"external_{k}": v for k, v in clinical_stats.items()},
                    **{f"synthetic_{k}": v for k, v in synthetic_stats.items()},
                    "external_p50_if_fixed_300_mg": alternate_p50,
                    **compare(clinical_stats, synthetic_stats, policy),
                })
    if not records:
        raise ValueError("No eligible synthetic task records")
    pd.DataFrame(records).to_csv(out / "comparisons.csv", index=False, float_format="%.6g")
    audits = {"theophylline": oral_audit, "remifentanil": iv_audit}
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
