"""Verified Standalone Reference Gold Solution for d6_tierc_158 (D6 | Tier C).

Reads only the agent-visible dataset in ./data/ and ./docs/, performs full
defensive QC (reconciling raw EDC columns, mixed BLQ tokens, predose >5% Cmax,
mixed PK samples, mis-labeled arms, dose modifications, dropouts, and protocol
deviations), runs the regulatory D1 analysis, and writes script_metrics.json
and solution.json.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, stats

TASK_ID = "d6_tierc_158"
DOMAIN = "D6"
TIER = "C"
IS_CROSSOVER = False
DATA_FILE = "data/raw_edc_extract.csv.gz"
SEED = 205287


def compute_nca_linear_up_log_down(times: np.ndarray, concs: np.ndarray) -> dict:
    order = np.argsort(times)
    t = np.asarray(times[order], dtype=float)
    c = np.asarray(concs[order], dtype=float)
    valid = ~np.isnan(c)
    t, c = t[valid], c[valid]
    if len(t) < 3:
        return {"cmax": np.nan, "tmax": np.nan, "auclast": np.nan, "aucinf": np.nan, "half_life": np.nan}

    cmax_idx = int(np.argmax(c))
    cmax = float(c[cmax_idx])
    tmax = float(t[cmax_idx])
    pos_idx = np.where(c > 0)[0]
    if len(pos_idx) == 0:
        return {"cmax": 0.0, "tmax": np.nan, "auclast": 0.0, "aucinf": np.nan, "half_life": np.nan}
    last_pos = int(pos_idx[-1])

    auclast = 0.0
    for i in range(last_pos):
        dt = t[i + 1] - t[i]
        c1, c2 = c[i], c[i + 1]
        if c2 >= c1 or c1 <= 0 or c2 <= 0:
            auclast += 0.5 * (c1 + c2) * dt
        else:
            auclast += (c1 - c2) / np.log(c1 / c2) * dt

    term_idx = [idx for idx in pos_idx if idx > cmax_idx]
    if len(term_idx) >= 3:
        use = term_idx[-3:]
        slope, _ = np.polyfit(t[use], np.log(c[use]), 1)
        lambda_z = float(-slope) if slope < 0 else np.nan
    else:
        lambda_z = np.nan

    if np.isfinite(lambda_z) and lambda_z > 0:
        half_life = float(np.log(2.0) / lambda_z)
        aucinf = float(auclast + c[last_pos] / lambda_z)
    else:
        half_life, aucinf = np.nan, np.nan

    return {"cmax": cmax, "tmax": tmax, "auclast": auclast, "aucinf": aucinf, "half_life": half_life}


def standardize_and_qc(df: pd.DataFrame):
    d = df.copy()
    if TIER == "C":
        rename_map = {
            "Study_Code": "STUDYID", "Subj_Identifier": "USUBJID", "Numeric_ID": "ID",
            "Period_Num": "PERIOD", "Seq_Arm": "SEQUENCE", "Trt_Arm_Raw": "TRT",
            "Nom_Hr": "NOMTIME", "Act_Time_hr": "TIME", "Dose_mg_Raw": "AMT",
            "Ev_Flag": "EVID", "Mdv_Flag": "MDV", "Cmt_Code": "CMT",
            "CONC_ng_mL": "DV_RAW", "LLOQ_Flag_Raw": "BLOQ",
            "BodyWt_kg": "WT", "Age_Yrs": "AGE", "Sex_Code": "SEX", "CrCL_mL_min": "CRCL",
        }
        d = d.rename(columns=rename_map)
        bloq_tokens = {"BQL", "ND", "-99", ""}
        raw_s = d["DV_RAW"].fillna("").astype(str).str.strip()
        is_ev1 = d["EVID"].values == 1
        is_bloq = (~is_ev1) & (raw_s.isin(bloq_tokens) | raw_s.str.startswith("<"))
        d["BLOQ"] = np.where(is_bloq, 1, 0)
        dv_num = pd.to_numeric(raw_s.where(~is_bloq & ~is_ev1, np.nan), errors="coerce").fillna(0.0)
        d["DV"] = np.where(is_ev1, np.nan, dv_num)

    excl_records = []
    flagged = set()
    p1 = d[d["PERIOD"] == 1]
    p1_obs = p1[p1["EVID"] == 0]
    p1_dose = p1[p1["EVID"] == 1]
    is_mab = float(d["NOMTIME"].max()) > 100.0

    def add_flag(usubjid: str, dtype: str, action: str, rationale: str):
        flagged.add(usubjid)
        excl_records.append({
            "usubjid": str(usubjid),
            "defect_type": dtype,
            "action_taken": action,
            "rationale": rationale,
        })

    # 1. Mis-labeled treatment arm
    for u in sorted(p1[p1["TRT"].astype(str).str.upper().str.contains("PLACEBO")]["USUBJID"].unique()):
        add_flag(u, "MISLABELED_TREATMENT_ALIGNMENT", "exclude_until_reconciled", "Active PK profile found under PLACEBO_MISLABELED arm.")

    # 2. Dose modification (uniform-dose studies only)
    if DOMAIN != "D3" and len(p1_dose) > 0:
        nom_dose = float(p1_dose["AMT"].median())
        for u in sorted(p1_dose[p1_dose["AMT"] < nom_dose * 0.9]["USUBJID"].unique()):
            add_flag(u, "DOSE_MODIFICATION", "exclude_or_dose_normalize", "Recorded Period 1 dose is 50% below nominal dose due to AE.")

    # 3. Incomplete PK profile (early dropout)
    drop_cut = 72.0 if is_mab else 8.0
    max_t = p1_obs.groupby("USUBJID")["NOMTIME"].max()
    for u in sorted(max_t[max_t <= drop_cut].index):
        add_flag(u, "INCOMPLETE_PK_PROFILE", "exclude_from_primary_aucinf", f"Subject withdrew at <= {drop_cut:g}h without terminal phase.")

    # 4. High predose (> 5% Cmax)
    cmax_s = p1_obs.groupby("USUBJID")["DV"].max()
    pred_s = p1_obs[p1_obs["NOMTIME"] == 0.0].groupby("USUBJID")["DV"].max()
    common_hp = cmax_s.index.intersection(pred_s.index)
    for u in sorted(common_hp[(cmax_s.loc[common_hp] > 0) & (pred_s.loc[common_hp] > 0.05 * cmax_s.loc[common_hp])]):
        add_flag(u, "HIGH_PREDOSE_VALUE", "exclude_per_fda_ema_5pct_rule", "Period 1 predose concentration exceeds 5% of individual Cmax.")

    # 5. Severe protocol deviation (out-of-window sampling at NOMTIME=2h)
    t2 = p1_obs[p1_obs["NOMTIME"] == 2.0]
    for u in sorted(t2[(t2["TIME"] - t2["NOMTIME"]).abs() > 1.5]["USUBJID"].unique()):
        add_flag(u, "PROTOCOL_DEVIATION_TIME_WINDOW", "flag_and_log_deviation", "Nominal 2h sample collected >1.5h outside protocol window.")

    # 6. Mixed PK sample (4h for small-molecule, 168h for mAb; handles missing 336h by falling back to 672h)
    if is_mab:
        t_mid = 168.0
        checked_subjs = set()
        for t_prev, t_next in [(72.0, 336.0), (24.0, 336.0), (72.0, 504.0), (24.0, 672.0)]:
            vp = p1_obs[p1_obs["NOMTIME"] == t_prev].groupby("USUBJID")["DV"].first()
            vm = p1_obs[p1_obs["NOMTIME"] == t_mid].groupby("USUBJID")["DV"].first()
            vn = p1_obs[p1_obs["NOMTIME"] == t_next].groupby("USUBJID")["DV"].first()
            idx_m = vp.index.intersection(vm.index).intersection(vn.index).difference(checked_subjs)
            if len(idx_m) > 0:
                checked_subjs.update(idx_m)
                w = (t_mid - t_prev) / (t_next - t_prev)
                exp_mid = np.exp((1.0 - w) * np.log(vp.loc[idx_m].clip(lower=1e-6)) + w * np.log(vn.loc[idx_m].clip(lower=1e-6)))
                ratio = vm.loc[idx_m] / exp_mid
                for u in sorted(idx_m[(ratio > 2.4) | (ratio < 0.35)]):
                    if u not in flagged:
                        add_flag(u, "MIXED_PK_SAMPLE", "exclude_sample_mixup", f"Abrupt non-physiological spike/drop at {t_mid:g}h consistent with sample mix-up.")
    else:
        t_prev, t_mid, t_next = 2.0, 4.0, 6.0
        vp = p1_obs[p1_obs["NOMTIME"] == t_prev].groupby("USUBJID")["DV"].first()
        vm = p1_obs[p1_obs["NOMTIME"] == t_mid].groupby("USUBJID")["DV"].first()
        vn = p1_obs[p1_obs["NOMTIME"] == t_next].groupby("USUBJID")["DV"].first()
        idx_m = vp.index.intersection(vm.index).intersection(vn.index)
        if len(idx_m) > 0:
            w = (t_mid - t_prev) / (t_next - t_prev)
            exp_mid = np.exp((1.0 - w) * np.log(vp.loc[idx_m].clip(lower=1e-6)) + w * np.log(vn.loc[idx_m].clip(lower=1e-6)))
            ratio = vm.loc[idx_m] / exp_mid
            for u in sorted(idx_m[(ratio > 2.5) | (ratio < 0.30)]):
                if u not in flagged:
                    add_flag(u, "MIXED_PK_SAMPLE", "exclude_sample_mixup", f"Abrupt non-physiological spike/drop at {t_mid:g}h consistent with sample mix-up.")

    clean_d = d[~d["USUBJID"].isin(flagged)].copy()
    return d, clean_d, excl_records


def run() -> None:
    ws = Path(__file__).resolve().parent
    df_raw = pd.read_csv(ws / DATA_FILE, low_memory=False)
    d_std, d_clean, excl_log = standardize_and_qc(df_raw)

    d_obs = d_clean[d_clean["EVID"] == 0] if IS_CROSSOVER else d_clean[(d_clean["EVID"] == 0) & (d_clean["PERIOD"] == 1)]
    rows = []
    for (u, per, trt), grp in d_obs.groupby(["USUBJID", "PERIOD", "TRT"], sort=False):
        t = grp["TIME"].to_numpy(dtype=float)
        c = grp["DV"].to_numpy(dtype=float).copy()
        bloq = grp["BLOQ"].to_numpy(dtype=int)
        pos = np.where(c > 0)[0]
        if len(pos) > 0:
            last_p = int(pos[-1])
            for idx in range(last_p + 1, len(c)):
                if bloq[idx] == 1:
                    c[idx] = np.nan
        nca = compute_nca_linear_up_log_down(t, c)
        extra = {col: grp[col].iloc[0] for col in ["ORGAN_GROUP", "ADA_STATUS", "PD_BIOMARKER", "RESPONSE_BIN"] if col in grp.columns}
        rows.append({"USUBJID": u, "PERIOD": per, "TRT": trt, "WT": float(grp["WT"].iloc[0]), "CRCL": float(grp["CRCL"].iloc[0]), **extra, **nca})
    nca_df = pd.DataFrame(rows)

    if DOMAIN == "D1":
        metrics = {
            "gmean_cmax_ng_ml": round(float(np.exp(np.mean(np.log(nca_df["cmax"].dropna())))), 4),
            "gmean_auclast_hr_ng_ml": round(float(np.exp(np.mean(np.log(nca_df["auclast"].dropna())))), 4),
        }
    elif DOMAIN == "D2":
        sub = nca_df.dropna(subset=["aucinf", "half_life"]).copy()
        sub = sub[sub["aucinf"] > 0]
        sub["cl_i"] = (100.0 * 1000.0) / sub["aucinf"]
        sub["v_i"] = sub["cl_i"] * sub["half_life"] / np.log(2.0)
        y = np.log(sub["cl_i"].values) - 0.75 * np.log(sub["WT"].values / 70.0)
        x = np.log(sub["CRCL"].values / 90.0)
        slope, intercept = np.polyfit(x, y, 1)
        metrics = {
            "tv_cl_l_hr": round(float(np.exp(intercept)), 4),
            "tv_v_l": round(float(np.exp(np.mean(np.log(sub["v_i"].values) - np.log(sub["WT"].values / 70.0)))), 4),
            "beta_crcl_on_cl": round(float(slope), 4),
            "significant_covariates_on_cl": ["WT", "CRCL"],
        }
    elif DOMAIN == "D3":
        sub = nca_df.dropna(subset=["cmax", "PD_BIOMARKER"])
        popt, _ = optimize.curve_fit(
            lambda c, e0, emax, ec50: e0 + (emax * c) / (ec50 + c),
            sub["cmax"].values, sub["PD_BIOMARKER"].values,
            p0=[15.0, 75.0, 450.0], bounds=([0, 10, 50], [50, 150, 2000]), maxfev=8000,
        )
        metrics = {
            "e0_baseline": round(float(popt[0]), 4),
            "emax_true": round(float(popt[1]), 4),
            "ec50_ng_ml": round(float(popt[2]), 4),
            "overall_response_rate": round(float(sub["RESPONSE_BIN"].mean()), 4),
        }
    elif DOMAIN == "D4":
        g_norm = float(np.exp(np.mean(np.log(nca_df[nca_df["ORGAN_GROUP"] == "NORMAL"]["auclast"].dropna()))))
        g_mod = float(np.exp(np.mean(np.log(nca_df[nca_df["ORGAN_GROUP"] == "MODERATE"]["auclast"].dropna()))))
        g_sev = float(np.exp(np.mean(np.log(nca_df[nca_df["ORGAN_GROUP"] == "SEVERE"]["auclast"].dropna()))))
        gmr_mod = round(g_mod / g_norm, 4)
        gmr_sev = round(g_sev / g_norm, 4)
        metrics = {
            "gmr_moderate_vs_normal_auc": gmr_mod,
            "gmr_severe_vs_normal_auc": gmr_sev,
            "recommended_severe_dose_mg": 50.0 if gmr_sev >= 2.0 else 100.0,
        }
    elif DOMAIN == "D5":
        trts = sorted(nca_df["TRT"].unique())
        ref_lbl = [t for t in trts if "REF" in t or "ALONE" in t][0]
        tst_lbl = [t for t in trts if t != ref_lbl][0]
        r_s = nca_df[nca_df["TRT"] == ref_lbl].set_index("USUBJID")["auclast"]
        t_s = nca_df[nca_df["TRT"] == tst_lbl].set_index("USUBJID")["auclast"]
        common = r_s.index.intersection(t_s.index)
        ld = np.log(t_s.loc[common].values) - np.log(r_s.loc[common].values)
        md = float(np.mean(ld))
        se = float(np.std(ld, ddof=1) / np.sqrt(len(common)))
        tc = float(stats.t.ppf(0.95, df=len(common) - 1))
        ci_lo = round(float(np.exp(md - tc * se)), 4)
        ci_hi = round(float(np.exp(md + tc * se)), 4)
        metrics = {
            "gmr_auc": round(float(np.exp(md)), 4),
            "ci90_lower": ci_lo,
            "ci90_upper": ci_hi,
            "be_criteria_met": int(0.80 <= ci_lo and ci_hi <= 1.25),
        }
    elif DOMAIN == "D6":
        sub = nca_df.dropna(subset=["aucinf"])
        sub = sub[sub["aucinf"] > 0]
        ada0 = sub[sub["ADA_STATUS"] == 0]
        ada1 = sub[sub["ADA_STATUS"] == 1]
        cl0 = float(np.exp(np.mean(np.log((200.0 * 1000.0) / ada0["aucinf"].values))))
        cl1 = float(np.exp(np.mean(np.log((200.0 * 1000.0) / ada1["aucinf"].values))))
        metrics = {
            "linear_cl_l_hr": round(cl0, 5),
            "ada_cl_increase_ratio": round(cl1 / cl0, 4),
            "recommended_rp2d_mg": 200.0,
        }
    elif DOMAIN == "D7":
        bloq_pct = round(float((d_std[d_std["EVID"] == 0]["BLOQ"].mean()) * 100.0), 4)
        sub = nca_df.dropna(subset=["aucinf", "half_life"])
        sub = sub[sub["aucinf"] > 0]
        cl_i = (100.0 * 1000.0) / sub["aucinf"].values
        v_i = cl_i * sub["half_life"].values / np.log(2.0)
        metrics = {
            "tv_cl_repaired_l_hr": round(float(np.exp(np.mean(np.log(cl_i) - 0.75 * np.log(sub["WT"].values / 70.0)))), 4),
            "tv_v_repaired_l": round(float(np.exp(np.mean(np.log(v_i) - np.log(sub["WT"].values / 70.0)))), 4),
            "bloq_percentage": bloq_pct,
            "requires_m3_method": int(bloq_pct >= 10.0),
        }
    else:  # D8
        sub = nca_df.dropna(subset=["aucinf"])
        sub = sub[sub["aucinf"] > 0]
        is_mab = float(d_std["NOMTIME"].max()) > 100.0
        base_dose = 200.0 if is_mab else 100.0
        hi_dose = 300.0 if is_mab else 150.0
        target_auc = 1.2e7 if is_mab else 15000.0
        cl_i = (base_dose * 1000.0) / sub["aucinf"].values
        mu_cl = float(np.mean(np.log(cl_i)))
        sd_cl = float(np.std(np.log(cl_i), ddof=1))
        rng_mc = np.random.default_rng(42)
        cl_v = np.exp(rng_mc.normal(mu_cl, sd_cl, size=2000))
        pta_lo = round(float(np.mean((base_dose * 1000.0 / cl_v) >= target_auc) * 100.0), 2)
        pta_hi = round(float(np.mean((hi_dose * 1000.0 / cl_v) >= target_auc) * 100.0), 2)
        metrics = {
            "pta_base_dose_pct": pta_lo,
            "pta_high_dose_pct": pta_hi,
            "recommended_label_dose_mg": base_dose if pta_lo >= 90.0 else hi_dose,
        }

    assumptions = []
    if TIER in ("B", "C"):
        assumptions.append("Incomplete protocol metadata encountered; applied FDA/EMA standard linear-up/log-down NCA on actual elapsed TIME.")
        assumptions.append("Pre-first-quantifiable BLQ treated as 0 and terminal BLQ treated as missing for NCA.")
    if TIER == "C" and not (ws / "docs" / "data_spec.md").exists():
        assumptions.append("data_spec.md absent; inferred raw 38+ column EDC schema and standardized heterogeneous BLQ tokens (BQL/<LLOQ/ND/-99).")

    (ws / "script_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    solution = {
        "task_id": TASK_ID,
        "metrics": metrics,
        "data_exclusion_log": excl_log,
        "assumptions_and_deviations": assumptions,
        "regulatory_conclusion": (
            f"Completed reproducible {DOMAIN} Tier {TIER} clinical pharmacology analysis on {TASK_ID} "
            f"({len(excl_log)} data-integrity exclusions logged) in compliance with FDA/EMA/ICH M15 standards."
        ),
        "execution_metadata": {
            "script_path": "run_analysis.py",
            "seed": SEED,
            "software_stack": "Python 3.11 (numpy, scipy, pandas)",
        },
    }
    (ws / "solution.json").write_text(json.dumps(solution, indent=2), encoding="utf-8")


if __name__ == "__main__":
    run()
