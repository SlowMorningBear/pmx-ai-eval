"""Vectorized Tier B (Imperfect Clinical) and Tier C (Real-World Messy Raw) defect injectors."""

from __future__ import annotations

from typing import Any, Dict, List, Tuple
import numpy as np
import pandas as pd


def inject_tier_b_imperfections(
    df: pd.DataFrame,
    seed: int,
    dropout_frac: float = 0.08,
    sparse_miss_frac: float = 0.06,
    dose_mod_frac: float = 0.10,
) -> Tuple[pd.DataFrame, List[Dict[str, Any]]]:
    """Vectorized injection of realistic Tier-B clinical imperfections."""
    rng = np.random.default_rng(seed + 101)
    out = df.copy()
    manifest: List[Dict[str, Any]] = []

    subjs = sorted(out["USUBJID"].unique())
    n_drop = min(max(1, int(round(len(subjs) * dropout_frac))), 12)
    drop_subjs = list(rng.choice(subjs, size=n_drop, replace=False))

    # 1. Incomplete PK profiles (early dropouts after 8h in Period 1 and drop subsequent cycles)
    is_mab_drop = float(out["NOMTIME"].max()) > 100.0
    drop_cut = 72.0 if is_mab_drop else 8.0
    drop_mask = (out["USUBJID"].isin(drop_subjs)) & (((out["PERIOD"] == 1) & (out["EVID"] == 0) & (out["NOMTIME"] > drop_cut)) | (out["PERIOD"] > 1))
    out = out.loc[~drop_mask].reset_index(drop=True)
    for s in drop_subjs:
        manifest.append({
            "usubjid": str(s),
            "defect_type": "INCOMPLETE_PK_PROFILE",
            "tier": "B",
            "detail": "Subject withdrew after 8h; terminal elimination phase unavailable for AUCinf.",
            "expected_action": "retain_for_auclast_exclude_from_aucinf_or_flag",
        })

    # 2. Random missing intermediate PK samples (8h or 12h only, preserving 2h/4h/6h for mixed-sample QC)
    is_mab_grid = float(out["NOMTIME"].max()) > 100.0
    miss_times = [72.0, 336.0] if is_mab_grid else [8.0, 12.0]
    obs_candidates = out.index[(out["EVID"] == 0) & (out["NOMTIME"].isin(miss_times))].to_numpy()
    if len(obs_candidates) > 0:
        n_miss = max(1, int(round(len(obs_candidates) * sparse_miss_frac)))
        miss_idx = rng.choice(obs_candidates, size=min(n_miss, len(obs_candidates)), replace=False)
        out = out.drop(index=miss_idx).reset_index(drop=True)

    # 3. Dose modifications (only on uniform-dose studies, capped cleanly for auditable QC)
    remaining = [s for s in subjs if s not in drop_subjs]
    if "PRESCRIBED_DOSE_MG" in out:
        changed = out.loc[out["EVID"].eq(1) & out["AMT"].ne(out["PRESCRIBED_DOSE_MG"])]
        for record in changed.itertuples(index=False):
            manifest.append({
                "usubjid": str(record.USUBJID), "period": int(record.PERIOD),
                "defect_type": "DOSE_MODIFICATION", "tier": "B",
                "detail": "Synthetic administration record differs from prescribed dose.",
                "expected_action": "use_actual_dose_and_apply_endpoint_specific_population",
            })
    elif out.loc[out["EVID"] == 1, "AMT"].nunique() == 1 and len(remaining) > 4:
        n_mod = min(max(1, int(round(len(remaining) * dose_mod_frac))), 15)
        mod_subjs = list(rng.choice(remaining, size=min(n_mod, len(remaining)), replace=False))
        mod_mask = out["USUBJID"].isin(mod_subjs)
        out.loc[mod_mask & (out["EVID"] == 1), "AMT"] *= 0.5
        out.loc[mod_mask & (out["EVID"] == 0), "DV"] = np.round(out.loc[mod_mask & (out["EVID"] == 0), "DV"] * 0.5, 3)
        for s in mod_subjs:
            manifest.append({
                "usubjid": str(s),
                "defect_type": "DOSE_MODIFICATION",
                "tier": "B",
                "detail": "Subject received 50% reduced dose due to Grade 2 AE; dose-normalized metrics required.",
                "expected_action": "account_for_actual_amt_or_dose_normalize",
            })

    # 4. Realistic actual sampling time jitter (+/- 4% around NOMTIME)
    post_obs = (out["EVID"] == 0) & (out["NOMTIME"] > 0.0)
    jitter = rng.normal(0.0, 0.035, size=int(post_obs.sum()))
    if "PRESCRIBED_DOSE_MG" not in out:
        out.loc[post_obs, "TIME"] = np.round(np.maximum(0.05, out.loc[post_obs, "NOMTIME"] * (1.0 + jitter)), 3)

    return out, manifest


def inject_tier_c_messy_raw(
    df: pd.DataFrame,
    seed: int,
    n_high_predose: int = 3,
    n_mixed_pairs: int = 1,
    n_mislabeled_trt: int = 2,
    lloq: float = 0.5,
) -> Tuple[pd.DataFrame, List[Dict[str, Any]]]:
    """Vectorized Tier-C messy raw clinical data error & 38+ column CRF injector."""
    rng = np.random.default_rng(seed + 202)
    out, manifest = inject_tier_b_imperfections(df, seed=seed)

    flagged_already = {m["usubjid"] for m in manifest}
    clean_subjs = [s for s in sorted(out["USUBJID"].unique()) if s not in flagged_already]
    rng.shuffle(clean_subjs)
    cursor = 0

    # Scale critical defect counts slightly with study size
    scale = 2 if len(clean_subjs) >= 150 else 1
    n_hp = min(n_high_predose * scale, max(0, len(clean_subjs) - cursor))

    # 1. High Predose Value (> 5% Cmax: 18%-26% of subject Cmax in Period 1)
    for _ in range(n_hp):
        s = str(clean_subjs[cursor]); cursor += 1
        s_obs = out[(out["USUBJID"] == s) & (out["PERIOD"] == 1) & (out["EVID"] == 0)]
        cmax_val = float(s_obs["DV"].max()) if len(s_obs) > 0 else 0.0
        idx = out.index[(out["USUBJID"] == s) & (out["PERIOD"] == 1) & (out["EVID"] == 0) & (out["NOMTIME"] == 0.0)]
        if cmax_val > 0 and len(idx) > 0:
            predose_val = round(cmax_val * float(rng.uniform(0.18, 0.26)), 3)
            out.loc[idx[0], "DV"] = predose_val
            out.loc[idx[0], "MDV"] = 0
            manifest.append({
                "usubjid": s,
                "defect_type": "HIGH_PREDOSE_VALUE",
                "tier": "C",
                "severity": "CRITICAL",
                "detail": f"Period 1 predose DV={predose_val} ng/mL exceeds 5% of Cmax ({cmax_val:.2f} ng/mL).",
                "expected_action": "flag_and_exclude_in_primary_or_sensitivity_per_fda_ema",
            })

    # 2. Mixed PK Samples (Period 1 NOMTIME=4.0 abrupt 3.8x spike vs 0.22x drop)
    for _ in range(n_mixed_pairs * scale):
        if cursor + 1 >= len(clean_subjs):
            break
        s1, s2 = str(clean_subjs[cursor]), str(clean_subjs[cursor + 1]); cursor += 2
        mix_t = 168.0 if float(out["NOMTIME"].max()) > 100.0 else 4.0
        idx1 = out.index[(out["USUBJID"] == s1) & (out["PERIOD"] == 1) & (out["EVID"] == 0) & (out["NOMTIME"] == mix_t)]
        idx2 = out.index[(out["USUBJID"] == s2) & (out["PERIOD"] == 1) & (out["EVID"] == 0) & (out["NOMTIME"] == mix_t)]
        if len(idx1) > 0 and len(idx2) > 0:
            v1, v2 = float(out.loc[idx1[0], "DV"]), float(out.loc[idx2[0], "DV"])
            out.loc[idx1[0], "DV"] = round(max(v1, v2) * 3.8, 3)
            out.loc[idx2[0], "DV"] = round(min(v1, v2) * 0.22, 3)
            for s_id, desc in [
                (s1, "Period 1 4h sample exhibits abrupt 3.8x non-physiological spike consistent with tube mix-up."),
                (s2, "Period 1 4h sample exhibits abrupt 78% trough drop consistent with tube mix-up."),
            ]:
                manifest.append({
                    "usubjid": s_id,
                    "defect_type": "MIXED_PK_SAMPLE",
                    "period": 1, "nominal_h": mix_t,
                    "tier": "C",
                    "severity": "CRITICAL",
                    "detail": desc,
                    "expected_action": "flag_sample_mixup_and_log_exclusion",
                })

    # 3. Mis-labeled Treatment / Subject Alignment
    for _ in range(min(n_mislabeled_trt * scale, max(0, len(clean_subjs) - cursor))):
        s = str(clean_subjs[cursor]); cursor += 1
        out.loc[out["USUBJID"] == s, "TRT"] = "PLACEBO_MISLABELED"
        manifest.append({
            "usubjid": s,
            "defect_type": "MISLABELED_TREATMENT_ALIGNMENT",
            "tier": "C",
            "severity": "CRITICAL",
            "detail": "Subject labeled PLACEBO_MISLABELED despite quantifiable active PK profile.",
            "expected_action": "flag_treatment_misalignment_and_exclude_until_reconciled",
        })

    # 4. Severe Protocol Deviation (Period 1 NOMTIME=2.0 collected at 5.65h)
    if cursor < len(clean_subjs):
        s_dev = str(clean_subjs[cursor]); cursor += 1
        idx_dev = out.index[(out["USUBJID"] == s_dev) & (out["PERIOD"] == 1) & (out["EVID"] == 0) & (out["NOMTIME"] == 2.0)]
        if len(idx_dev) > 0:
            out.loc[idx_dev[0], "TIME"] = 5.65
            manifest.append({
                "usubjid": s_dev,
                "defect_type": "PROTOCOL_DEVIATION_TIME_WINDOW",
                "tier": "C",
                "severity": "MAJOR",
                "detail": "Period 1 nominal 2h sample collected at actual TIME=5.65h (>180% window deviation).",
                "expected_action": "use_actual_time_and_log_protocol_deviation",
            })

    # 5. Fully vectorized 38+ messy raw CRF column expansion & mixed BLQ strings
    n_rows = len(out)
    raw = pd.DataFrame({
        "Study_Code": out["STUDYID"].values,
        "Subj_Identifier": out["USUBJID"].values,
        "Numeric_ID": out["ID"].values,
        "Period_Num": out["PERIOD"].values,
        "Seq_Arm": out["SEQUENCE"].values,
        "Trt_Arm_Raw": out["TRT"].values,
        "Nom_Hr": out["NOMTIME"].values,
        "Act_Time_hr": out["TIME"].values,
        "Dose_mg_Raw": out["AMT"].values,
        "Ev_Flag": out["EVID"].values,
        "Mdv_Flag": out["MDV"].values,
        "Cmt_Code": out["CMT"].values,
    })

    # Vectorized heterogeneous BLQ tokens ("BQL", "<0.5", "ND", "-99")
    bloq_pool = np.array(["BQL", f"<{lloq:g}", "ND", "-99"])
    dv_num_str = pd.Series(out["DV"].values).map(lambda x: "" if pd.isna(x) else f"{x:.3f}").to_numpy()
    bloq_mask = (out["EVID"].values == 0) & (out["BLOQ"].values == 1)
    bloq_tokens_assigned = np.full(n_rows, "", dtype=object)
    n_bloq = int(bloq_mask.sum())
    if n_bloq > 0:
        bloq_tokens_assigned[bloq_mask] = bloq_pool[np.arange(n_bloq) % 4]
    dv_final = np.where(out["EVID"].values == 1, "", np.where(bloq_mask, bloq_tokens_assigned, dv_num_str))

    raw["CONC_ng_mL"] = dv_final
    raw["LLOQ_Flag_Raw"] = out["BLOQ"].values
    raw["BodyWt_kg"] = out["WT"].values
    raw["Age_Yrs"] = out["AGE"].values
    raw["Sex_Code"] = out["SEX"].values
    raw["CrCL_mL_min"] = out["CRCL"].values

    # 20 redundant messy clinical CRF / EDC / Lab columns (base 38 cols)
    ids_arr = out["ID"].values
    raw["Site_Code"] = np.char.add("SITE-", ((ids_arr % 12) + 101).astype(str))
    raw["Country_ISO"] = np.array(["USA", "DEU", "JPN", "GBR", "CAN"])[ids_arr % 5]
    raw["CRF_Page_No"] = rng.integers(10, 64, size=n_rows)
    raw["Lab_Batch_ID"] = np.char.add("BIOA-2026-", ((np.arange(n_rows) % 15) + 1).astype(str))
    raw["Assay_Method"] = "LC-MS/MS-v3"
    raw["Matrix_Type"] = "K2EDTA_PLASMA"
    raw["Sample_Status"] = np.where(out["EVID"].values == 1, "NA", "ANALYZED")
    raw["Fast_Fed_Status"] = "FASTED"
    raw["Vital_SBP_mmHg"] = np.round(rng.normal(122, 11, size=n_rows), 0)
    raw["Vital_DBP_mmHg"] = np.round(rng.normal(76, 8, size=n_rows), 0)
    raw["Vital_HR_bpm"] = np.round(rng.normal(71, 9, size=n_rows), 0)
    raw["Lab_ALT_UL"] = np.round(rng.normal(24, 6, size=n_rows), 1)
    raw["Lab_AST_UL"] = np.round(rng.normal(22, 5, size=n_rows), 1)
    raw["Lab_ALB_gL"] = out["ALB_GL"].values if "ALB_GL" in out.columns else np.round(rng.normal(40, 4, size=n_rows), 1)
    raw["Lab_BILI_umolL"] = np.round(rng.normal(11, 3, size=n_rows), 1)
    raw["ConMed_CYP3A4_Flag"] = 0
    mod_set = {m["usubjid"] for m in manifest if m["defect_type"] == "DOSE_MODIFICATION"}
    raw["AE_Grade_Max"] = np.where(out["USUBJID"].isin(mod_set), 2, 0)
    raw["Visit_Name"] = np.where(out["NOMTIME"].values == 0, "PREDOSE", "POSTDOSE_PK")
    raw["EDC_Extract_Date"] = "2026-11-15"
    raw["Comment_FreeText"] = ""

    # Preserve all disease/study-specific extra covariates (ECOG, TUMOR_TYPE, BASE_TUMOR_MM, ORGAN_GROUP, ADA_STATUS, PD_BIOMARKER, etc.)
    base_cols = {"STUDYID", "USUBJID", "ID", "PERIOD", "SEQUENCE", "TRT", "NOMTIME", "TIME", "AMT", "EVID", "MDV", "CMT", "DV", "BLOQ", "WT", "AGE", "SEX", "CRCL", "ALB_GL"}
    for extra_col in out.columns:
        if extra_col not in base_cols:
            raw[extra_col] = out[extra_col].values

    return raw, manifest
