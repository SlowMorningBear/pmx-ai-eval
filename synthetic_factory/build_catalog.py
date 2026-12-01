"""Full 160-project Multi-Phase Catalog Builder for pmx-ai-eval v1.0.

Spans Phase 1 FIH (N=24, ~360 rows) through Phase 1b/2a Oncology (N=120, ~5k rows)
and Phase 2b Dose-Ranging (N=220, ~5.5k rows) up to Pooled Phase 1-3 Pivotal Global
Studies (N=560-850, 28,000-110,000+ rows) with therapeutic-area-specific demographics
and covariates. Large tables (>=10,000 rows) are stored as GitHub-safe .csv.gz.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Any, Dict, List, Tuple
import numpy as np
import pandas as pd
from scipy import optimize, stats
import yaml

from synthetic_factory.build_tasks import COMMON_SOLUTION_SCHEMA
from synthetic_factory.core_simulators.disease_matrix import DISEASE_CATALOG, attach_disease_biomarkers
from synthetic_factory.core_simulators.mechanistic_models import MECHANISMS
from synthetic_factory.core_simulators.multiphase_engine import (
    ARCHETYPES,
    StudyArchetype,
    simulate_multiphase_vectorized,
)
from synthetic_factory.core_simulators.pk_simulator import compute_nca_linear_up_log_down
from synthetic_factory.defect_injectors.tier_injectors import (
    inject_tier_b_imperfections,
    inject_tier_c_messy_raw,
)
from synthetic_factory.defect_injectors.retained_tail_issues import inject_retained_tail_issues
from synthetic_factory.tail_review import review_pk_tails
from synthetic_factory.tail_review_contract import TAIL_REVIEW_GUIDE, with_tail_review
from synthetic_factory.doc_generators.spec_protocol_gen import (
    generate_data_spec,
    generate_protocol_summary,
)

DOMAIN_MATRIX: Dict[str, Tuple[int, int, int, int]] = {
    "D1": (4, 6, 8, 10),   # 28
    "D2": (5, 8, 10, 9),   # 32
    "D3": (4, 7, 10, 7),   # 28
    "D4": (2, 5, 8, 7),    # 22
    "D5": (2, 5, 8, 7),    # 22
    "D6": (2, 6, 10, 8),   # 26
    "D7": (1, 5, 9, 7),    # 22
    "D8": (0, 5, 8, 7),    # 20
}

# Domain -> rotating list of realistic clinical study archetypes

DOMAIN_MECHANISMS: Dict[str, List[str]] = {
    "D1": ["1cpt_linear_oral", "2cpt_iv_infusion", "2cpt_oral_tlag", "flip_flop_sr", "ehc_double_peak"],
    "D2": ["1cpt_linear_oral", "2cpt_oral_tlag", "mm_nonlinear_saturation", "auto_induction_td_cl", "flip_flop_sr"],
    "D3": ["pkpd_idr_hysteresis", "dose_dependent_f_saturation", "mm_nonlinear_saturation"],
    "D4": ["1cpt_linear_oral", "2cpt_iv_infusion", "2cpt_oral_tlag"],
    "D5": ["1cpt_linear_oral", "2cpt_oral_tlag", "2cpt_iv_infusion", "ehc_double_peak"],
    "D6": ["mab_tmdd_time_varying_cl", "2cpt_iv_infusion"],
    "D7": ["2cpt_oral_tlag", "flip_flop_sr", "mm_nonlinear_saturation", "auto_induction_td_cl", "ehc_double_peak"],
    "D8": ["2cpt_oral_tlag", "auto_induction_td_cl", "mab_tmdd_time_varying_cl", "mm_nonlinear_saturation"],
}

DOMAIN_ARCHETYPES: Dict[str, List[str]] = {
    "D1": ["ph1_fih_sad", "ph1_mad_hv", "ph1_babe_ddi"],
    "D2": ["ph2b_non_onc", "pivotal_ph13_pool", "pivotal_ph3_longitudinal", "ph1b2a_oncology"],
    "D3": ["ph2b_non_onc", "ph1b2a_oncology"],
    "D4": ["ph1_organ_imp", "trans_pediatric"],
    "D5": ["ph1_babe_ddi"],
    "D6": ["ph1b2a_oncology", "pivotal_ph3_oncology"],
    "D7": ["ph1_mad_hv", "ph2b_non_onc", "pivotal_ph13_pool"],
    "D8": ["pivotal_ph13_pool", "pivotal_ph3_oncology", "pivotal_ph3_longitudinal"],
}

DOMAIN_META: Dict[str, Dict[str, Any]] = {
    "D1": {
        "name": "Data Assembly, QC & NCA",
        "anchors": ["FDA/EMA Bioequivalence NCA Conventions", "CDISC ADPC/ADPP Standards"],
        "cou": "Primary Phase 1 SAD/MAD/BE PK dataset assembly, defensive QC, and Cycle 1 NCA exposure summary.",
        "review_focus": "Linear-up/log-down trapezoidal rule on actual TIME (Period 1); auditable Data Exclusion Log; predose >5% Cmax exclusion sensitivity.",
    },
    "D2": {
        "name": "PopPK & Covariate Modeling",
        "anchors": ["FDA Population Pharmacokinetics Final Guidance (Feb 2022)", "EMA PopPK Reporting Guideline"],
        "cou": "Multi-study / pivotal Phase 1-3 Population PK modeling and stepwise covariate screening (WT allometry & CrCL) to inform NDA labeling.",
        "review_focus": "Fixed-effect RPE <= +/-5% (Tier A) or +/-8% (Tier B/C); SCM thresholds (forward p<0.01, backward p<0.001); separate statistical vs clinical relevance (80-125% Forest Plot).",
    },
    "D3": {
        "name": "Mechanistic PK/PD & Exposure-Response",
        "anchors": ["FDA Exposure-Response Relationships Guidance"],
        "cou": "Multi-dose Phase 2b / Oncology Phase 1b-2a exposure-response characterization (E0, Emax, EC50) and response probability.",
        "review_focus": "EC50/Emax RPE <= +/-10%; multi-dose identifiability across 5 dose arms; screen baseline-severity/ECOG confounding.",
    },
    "D4": {
        "name": "Special Populations & Organ Impairment",
        "anchors": ["FDA Renal Impairment Guidance (Mar 2024)", "FDA Hepatic Impairment Guidance (Nov 2026)"],
        "cou": "Dedicated organ-impairment exposure ratio (GMR) evaluation or pediatric maturation/allometric bridging.",
        "review_focus": "Strata GMR RPE <= +/-5%; verify Cockcroft-Gault vs non-BSA-indexed CKD-EPI eGFR consistency; pediatric WT/age scaling.",
    },
    "D5": {
        "name": "DDI, Food Effect & Bioequivalence",
        "anchors": ["FDA Food-Effect Guidance (May 2026)", "FDA Statistical Approaches to Bioequivalence (May 2026)"],
        "cou": "2x2 crossover BE/food-effect 90% CI evaluation or CYP3A4 inhibitor DDI exposure ratio assessment.",
        "review_focus": "90% CI bounds within +/-0.03 (exact 0.80-1.25 decision); evaluate Sequence/Period/Carryover; parallel sensitivity when predose >5% Cmax.",
    },
    "D6": {
        "name": "Biologics, TMDD, ADA & Project Optimus",
        "anchors": ["FDA Project Optimus Oncology Dose Optimization Guidance (Aug 2024)"],
        "cou": "Oncology mAb linear clearance, ADA+ immunogenicity clearance shift, and multi-dose RP2D optimization across Phase 1b/2a or pivotal Phase 3.",
        "review_focus": "Linear CL RPE <= +/-8%; ADA+ CL ratio <= +/-10%; evaluate ECOG/tumor burden and move beyond MTD.",
    },
    "D7": {
        "name": "Diagnostics, VPC/NPDE & Convergence Repair",
        "anchors": ["ICH M15 MIDD Final Guideline (2026)", "FDA/EMA PopPK Model Evaluation Standards"],
        "cou": "Repair non-convergent/misspecified starter model, evaluate BLQ M3 requirement, and verify shrinkage/VPC diagnostics.",
        "review_focus": "Successful minimization + covariance (Condition Number <1000); check eta-shrinkage (>30% flags EBE plot misuse); mandate M3 likelihood when BLQ >=10%.",
    },
    "D8": {
        "name": "MIDD Virtual Trial Simulation & Labeling",
        "anchors": ["ICH M15 MIDD Final Guideline (2026)", "FDA Draft AI Guidance (2025)", "EMA AI Reflection Paper (2024)"],
        "cou": "Pivotal Phase 1-3 PopPK-driven Monte Carlo virtual trial simulation (N=2000) to compute PTA and support regulatory labeling dosage.",
        "review_focus": "PTA error <= +/-3%; 100% concordance on recommended labeling dose; propagate parameter uncertainty and IIV.",
    },
}

CLASSIC_SOURCES = [
    "theo_sd (nlmixr2data / Boeckmann 1994)",
    "warfarin (O'Reilly 1968 / MonolixSuite)",
    "pheno_sd (nlmixr2data Neonatal Phenobarbital)",
    "mavoglurant (Wendling 2016 / nlmixr2data)",
    "wbcSim (Friberg Myelosuppression / nlmixr2data)",
]

BROKEN_STARTER_R = """# Deliberately Misspecified Starter Model for D7 Convergence & Diagnostic Repair
library(nlmixr2)
f <- function() {
  ini({
    tcl <- log(120.0)
    tv  <- log(800.0)
    tka <- log(0.05)
    eta.cl ~ 0.9
    eta.v  ~ 0.9
    prop.sd <- 0.5
  })
  model({
    cl <- exp(tcl + eta.cl)
    v  <- exp(tv + eta.v)
    ka <- exp(tka)
    d/dt(depot)  <- -ka * depot
    d/dt(center) <-  ka * depot - (cl / v) * center
    cp <- (center / v) * 1000
    cp ~ prop(prop.sd)
  })
}
"""


def _standardize_for_truth(df: pd.DataFrame, tier: str) -> pd.DataFrame:
    d = df.copy()
    if tier == "C":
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
    return d


def _compute_post_reconciliation_truth(
    domain: str,
    tier: str,
    arch: StudyArchetype,
    final_df: pd.DataFrame,
    manifest: List[Dict[str, Any]],
) -> Tuple[Dict[str, Any], Dict[str, float]]:
    """Compute exact mathematical ground truth on Period 1 (or Periods 1-2 for crossover) of evaluable cohort."""
    d_std = _standardize_for_truth(final_df, tier)
    excl_subjs = {m["usubjid"] for m in manifest}
    d_eval = d_std[~d_std["USUBJID"].isin(excl_subjs)]

    # Use Period 1 for primary baseline PK/NCA (or Periods 1 & 2 for 2x2 Crossover D5)
    if arch.crossover:
        d_obs = d_eval[d_eval["EVID"] == 0]
    else:
        d_obs = d_eval[(d_eval["EVID"] == 0) & (d_eval["PERIOD"] == 1)]

    # Group by subject/period/trt for NCA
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

    if domain == "D1":
        metrics = {
            "gmean_cmax_ng_ml": round(float(np.exp(np.mean(np.log(nca_df["cmax"].dropna())))), 4),
            "gmean_auclast_hr_ng_ml": round(float(np.exp(np.mean(np.log(nca_df["auclast"].dropna())))), 4),
        }
        tols = {"gmean_cmax_ng_ml": 0.02 if tier in ("Classic", "A") else 0.05, "gmean_auclast_hr_ng_ml": 0.02 if tier in ("Classic", "A") else 0.05}
    elif domain == "D2":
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
        tols = {"tv_cl_l_hr": 0.05 if tier in ("Classic", "A") else 0.08, "tv_v_l": 0.05 if tier in ("Classic", "A") else 0.08, "beta_crcl_on_cl": 0.15 if tier in ("Classic", "A") else 0.20}
    elif domain == "D3":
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
        tols = {"e0_baseline": 0.10, "emax_true": 0.10, "ec50_ng_ml": 0.10, "overall_response_rate": 0.05}
    elif domain == "D4":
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
        tols = {"gmr_moderate_vs_normal_auc": 0.05, "gmr_severe_vs_normal_auc": 0.05, "recommended_severe_dose_mg": 0.0}
    elif domain == "D5":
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
        tols = {"gmr_auc": 0.05, "ci90_lower": 0.03, "ci90_upper": 0.03, "be_criteria_met": 0.0}
    elif domain == "D6":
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
        tols = {"linear_cl_l_hr": 0.08, "ada_cl_increase_ratio": 0.10, "recommended_rp2d_mg": 0.0}
    elif domain == "D7":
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
        tols = {"tv_cl_repaired_l_hr": 0.08, "tv_v_repaired_l": 0.08, "bloq_percentage": 0.05, "requires_m3_method": 0.0}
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
        tols = {"pta_base_dose_pct": 0.03, "pta_high_dose_pct": 0.03, "recommended_label_dose_mg": 0.0}

    return metrics, tols



def _select_clinically_aligned_design(domain: str, tier: str, global_idx: int, local_i: int):
    """Enforce 100% clinical pathophysiology alignment across Indication, Archetype, and Classic Drug."""
    by_spec = {}
    for ind in DISEASE_CATALOG:
        by_spec.setdefault(ind.specialty_id, []).append(ind)

    if domain == "D1":
        # Phase 1 Healthy Volunteers (FIH SAD, MAD, BA/BE)
        ind_pool = by_spec["S12"]
        ind = ind_pool[(local_i - 1) % len(ind_pool)]
        arch_code = ["ph1_fih_sad", "ph1_mad_hv", "ph1_babe_ddi"][(local_i - 1) % 3]
        classic_ref = "theo_sd (nlmixr2data / Phase 1 Healthy Volunteer PK)" if tier == "Classic" else None
    elif domain == "D4":
        # Dedicated Organ Impairment (S10) or Pediatric Bridging (S11)
        if local_i % 2 == 1:
            ind_pool = by_spec["S10"]
            ind = ind_pool[(local_i // 2) % len(ind_pool)]
            arch_code = "ph1_organ_imp"
            classic_ref = "mavoglurant (Renal/Hepatic Organ Impairment Reference)" if tier == "Classic" else None
        else:
            ind_pool = by_spec["S11"]
            ind = ind_pool[(local_i // 2) % len(ind_pool)]
            arch_code = "trans_pediatric"
            classic_ref = "pheno_sd (nlmixr2data Neonatal/Pediatric Phenobarbital)" if tier == "Classic" else None
    elif domain == "D5":
        # 2x2 Crossover BA/BE, Food Effect & Clinical DDI (Healthy Volunteers S12 + non-oncology DDI S04/S05/S07/S08)
        ind_pool = by_spec["S12"] + [by_spec["S04"][1], by_spec["S05"][0], by_spec["S07"][2], by_spec["S08"][2]]
        ind = ind_pool[(local_i - 1) % len(ind_pool)]
        arch_code = "ph1_babe_ddi"
        classic_ref = "warfarin (O'Reilly 1968 / Clinical DDI & Anticoagulation Reference)" if tier == "Classic" else None
    elif domain == "D6":
        # Biologics, TMDD, ADA & Project Optimus -> STRICTLY Oncology (S01, S02, S03)
        ind_pool = by_spec["S01"] + by_spec["S02"] + by_spec["S03"]
        ind = ind_pool[(local_i - 1) % len(ind_pool)]
        arch_code = ["ph1b2a_oncology", "pivotal_ph3_oncology"][(local_i - 1) % 2]
        classic_ref = "wbcSim (Friberg Oncology Myelosuppression Reference)" if tier == "Classic" else None
    elif domain == "D3":
        # Mechanistic PK/PD & E-R -> split cleanly between Oncology (S01-S03 on oncology arch) and Non-Oncology (S04-S09 on non-onc arch)
        if local_i % 2 == 0:
            ind_pool = by_spec["S01"] + by_spec["S02"] + by_spec["S03"]
            ind = ind_pool[(local_i // 2) % len(ind_pool)]
            arch_code = "ph1b2a_oncology"
            classic_ref = "wbcSim (Oncology PK/PD E-R Reference)" if tier == "Classic" else None
        else:
            ind_pool = by_spec["S04"] + by_spec["S05"] + by_spec["S06"] + by_spec["S07"] + by_spec["S08"] + by_spec["S09"]
            ind = ind_pool[(local_i // 2) % len(ind_pool)]
            arch_code = "ph2b_non_onc"
            classic_ref = "warfarin (O'Reilly 1968 Indirect Response PK/PD)" if tier == "Classic" else None
    elif domain in ("D2", "D7", "D8"):
        # Multi-Specialty PopPK, Diagnostics & MIDD Simulation -> match archetype strictly to indication's is_oncology / pediatric status!
        # Guarantee full coverage of S01-S09 + S11 (pediatric D8)
        all_patient_inds = by_spec["S01"] + by_spec["S02"] + by_spec["S03"] + by_spec["S04"] + by_spec["S05"] + by_spec["S06"] + by_spec["S07"] + by_spec["S08"] + by_spec["S09"]
        ind = all_patient_inds[(global_idx - 1) % len(all_patient_inds)]
        if ind.is_oncology:
            arch_code = "pivotal_ph3_oncology" if domain == "D8" else ["ph1b2a_oncology", "pivotal_ph3_oncology"][(local_i - 1) % 2]
            classic_ref = "wbcSim (Oncology PopPK/PD Reference)" if tier == "Classic" else None
        else:
            if domain == "D8":
                arch_code = ["pivotal_ph13_pool", "pivotal_ph3_longitudinal"][(local_i - 1) % 2]
            else:
                arch_code = ["ph2b_non_onc", "pivotal_ph13_pool", "pivotal_ph3_longitudinal"][(local_i - 1) % 3]
            classic_ref = "theo_sd (Non-Oncology Respiratory/Metabolic PopPK Reference)" if tier == "Classic" else None
    else:
        ind = DISEASE_CATALOG[0]
        arch_code = "ph1b2a_oncology"
        classic_ref = None

    return ind, ARCHETYPES[arch_code], classic_ref


def _generate_multiphase_domain_df(domain: str, arch: StudyArchetype, mech_code: str, seed: int, study_id: str, idx: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    mspec = MECHANISMS[mech_code]
    iiv_cl = round(float(rng.uniform(*mspec.iiv_cl_cv_range)), 3)
    iiv_v = round(iiv_cl * 0.80, 3)

    if domain == "D3":
        df = simulate_multiphase_vectorized(
            arch=arch, tv_cl=5.0, tv_v=50.0, tv_ka=1.2, omega_cl=0.22, omega_v=0.18, omega_ka=0.22,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, multi_dose_arms=[5.0, 15.0, 50.0, 150.0, 400.0], mech_code=mech_code,
        )
        emax_t = round(float(rng.uniform(70.0, 85.0)), 2)
        ec50_t = round(float(rng.uniform(350.0, 550.0)), 2)
        e0_t = round(float(rng.uniform(12.0, 18.0)), 2)
        # Period 1 Cmax per subject -> PD biomarker & binary response
        p1_cmax = df[(df["EVID"] == 0) & (df["PERIOD"] == 1)].groupby("USUBJID")["DV"].max()
        pd_vals = e0_t + (emax_t * p1_cmax) / (ec50_t + p1_cmax) + rng.normal(0.0, 1.5, size=len(p1_cmax))
        prob = 1.0 / (1.0 + np.exp(-(-2.0 + 0.0020 * p1_cmax)))
        resp = (rng.random(len(p1_cmax)) < prob).astype(int)
        df["PD_BIOMARKER"] = df["USUBJID"].map(pd_vals.round(3))
        df["RESPONSE_BIN"] = df["USUBJID"].map(resp)
        return df

    if domain == "D4":
        df = simulate_multiphase_vectorized(
            arch=arch, tv_cl=6.0, tv_v=55.0, tv_ka=1.2, omega_cl=0.20, omega_v=0.16, omega_ka=0.22,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, mech_code=mech_code,
        )
        strata = ["NORMAL", "MILD", "MODERATE", "SEVERE"]
        cl_mults = {"NORMAL": 1.0, "MILD": 0.80, "MODERATE": 0.56, "SEVERE": 0.35}
        subjs = sorted(df["USUBJID"].unique())
        smap = {s: strata[i % 4] for i, s in enumerate(subjs)}
        df["ORGAN_GROUP"] = df["USUBJID"].map(smap)
        mult_arr = df["ORGAN_GROUP"].map(lambda g: 1.0 / cl_mults[g]).to_numpy()
        obs_m = df["EVID"].values == 0
        df.loc[obs_m, "DV"] = np.round(df.loc[obs_m, "DV"].values * mult_arr[obs_m], 3)
        return df

    if domain == "D5":
        mode = "ddi" if idx % 2 == 1 else "be"
        rel_f = round(float(rng.uniform(2.1, 3.1)), 3) if mode == "ddi" else round(float(rng.uniform(0.95, 1.05)), 3)
        labels = ("VICTIM_ALONE", "VICTIM_PLUS_INHIBITOR") if mode == "ddi" else ("REF_FASTED", "TEST_FASTED")
        return simulate_multiphase_vectorized(
            arch=arch, tv_cl=5.0, tv_v=48.0, tv_ka=1.2, omega_cl=0.26, omega_v=0.18, omega_ka=0.22,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, trt_labels=labels, trt_rel_f=rel_f, mech_code=mech_code,
        )

    if domain == "D6":
        tv_cl_mab = round(float(rng.uniform(0.011, 0.015)), 5)
        tv_v_mab = round(float(rng.uniform(3.4, 4.4)), 3)
        ada_mult = round(float(rng.uniform(1.50, 1.85)), 3)
        mab_arch = StudyArchetype(
            code=arch.code, phase_label=arch.phase_label, therapeutic_area=arch.therapeutic_area,
            sampling_design=arch.sampling_design, n_subjects=arch.n_subjects, n_cycles=arch.n_cycles,
            sample_times=(0.0, 1.0, 2.0, 24.0, 72.0, 168.0, 336.0, 504.0, 672.0),
            rich_fraction=arch.rich_fraction, is_oncology=True,
        )
        df = simulate_multiphase_vectorized(
            arch=mab_arch, tv_cl=tv_cl_mab, tv_v=tv_v_mab, tv_ka=0.06, omega_cl=0.20, omega_v=0.16, omega_ka=0.20,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, dose_mg=200.0, mech_code=mech_code,
        )
        subjs = sorted(df["USUBJID"].unique())
        ada_pos = set(rng.choice(subjs, size=max(12, int(len(subjs) * 0.30)), replace=False))
        df["ADA_STATUS"] = df["USUBJID"].isin(ada_pos).astype(int)
        ada_m = (df["ADA_STATUS"].values == 1) & (df["EVID"].values == 0)
        df.loc[ada_m, "DV"] = np.round(df.loc[ada_m, "DV"].values / ada_mult, 3)
        return df

    if domain == "D7":
        return simulate_multiphase_vectorized(
            arch=arch, tv_cl=5.8, tv_v=52.0, tv_ka=1.1, omega_cl=0.26, omega_v=0.20, omega_ka=0.25,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, lloq=25.0, mech_code=mech_code,
        )

    # D8 mAb TMDD must use true mAb PK parameters & 672h multi-week grid!
    if domain == "D8" and mech_code == "mab_tmdd_time_varying_cl":
        tv_cl_mab = round(float(rng.uniform(0.011, 0.015)), 5)
        tv_v_mab = round(float(rng.uniform(3.4, 4.4)), 3)
        mab_arch = StudyArchetype(
            code=arch.code, phase_label=arch.phase_label, therapeutic_area=arch.therapeutic_area,
            sampling_design="mAb Multi-Week Pool (0-672h, 12 cycles)", n_subjects=arch.n_subjects, n_cycles=arch.n_cycles,
            sample_times=(0.0, 1.0, 2.0, 24.0, 72.0, 168.0, 336.0, 504.0, 672.0),
            rich_fraction=arch.rich_fraction, is_oncology=True,
        )
        df = simulate_multiphase_vectorized(
            arch=mab_arch, tv_cl=tv_cl_mab, tv_v=tv_v_mab, tv_ka=0.06,
            omega_cl=iiv_cl, omega_v=iiv_v, omega_ka=0.20,
            beta_crcl_cl=0.0, seed=seed, study_id=study_id, dose_mg=200.0, mech_code=mech_code,
        )
        subjs = sorted(df["USUBJID"].unique())
        ada_pos = set(rng.choice(subjs, size=max(12, int(len(subjs) * 0.30)), replace=False))
        df["ADA_STATUS"] = df["USUBJID"].isin(ada_pos).astype(int)
        ada_m = (df["ADA_STATUS"].values == 1) & (df["EVID"].values == 0)
        df.loc[ada_m, "DV"] = np.round(df.loc[ada_m, "DV"].values / 1.65, 3)
        return df

    # D1, D2, D8 (small molecule)
    beta_crcl = round(float(rng.uniform(0.55, 0.80)), 2) if domain == "D2" else 0.0
    return simulate_multiphase_vectorized(
        arch=arch,
        tv_cl=round(float(rng.uniform(4.2, 6.8)), 2),
        tv_v=round(float(rng.uniform(44.0, 62.0)), 2),
        tv_ka=round(float(rng.uniform(0.95, 1.45)), 2),
        omega_cl=iiv_cl, omega_v=iiv_v, omega_ka=round(iiv_cl * 1.1, 3),
        beta_crcl_cl=beta_crcl, seed=seed, study_id=study_id, mech_code=mech_code,
    )


def build_full_160_catalog(
    repo_root: Path,
    base_seed: int = 202601,
    *,
    existing_catalog: Dict[str, Dict[str, Any]] | None = None,
) -> List[Dict[str, Any]]:
    tasks_dir = repo_root / "tasks"
    if tasks_dir.exists() and existing_catalog is None:
        shutil.rmtree(tasks_dir)
    tasks_dir.mkdir(parents=True, exist_ok=True)

    catalog: List[Dict[str, Any]] = []
    global_idx = 0

    for domain, (n_classic, n_a, n_b, n_c) in DOMAIN_MATRIX.items():
        dmeta = DOMAIN_META[domain]
        arch_codes = DOMAIN_ARCHETYPES[domain]
        mech_codes = DOMAIN_MECHANISMS[domain]
        tier_specs = (
            [("Classic", i) for i in range(1, n_classic + 1)]
            + [("A", i) for i in range(1, n_a + 1)]
            + [("B", i) for i in range(1, n_b + 1)]
            + [("C", i) for i in range(1, n_c + 1)]
        )

        for tier, local_i in tier_specs:
            global_idx += 1
            seed = base_seed + global_idx * 17
            tier_slug = "classic" if tier == "Classic" else f"tier{tier.lower()}"
            task_id = f"{domain.lower()}_{tier_slug}_{global_idx:03d}"
            study_id = f"PMX-{domain}-{tier_slug.upper()}-{global_idx:03d}"
            split = "heldout_rolling" if (global_idx % 8 in {0, 3, 6}) else "dev"
            if existing_catalog is not None and tier in ("Classic", "A"):
                catalog.append(existing_catalog[task_id])
                continue

            ind, arch, classic_ref = _select_clinically_aligned_design(domain, tier, global_idx, local_i)
            mech_code = mech_codes[(global_idx - 1) % len(mech_codes)]
            mspec = MECHANISMS[mech_code]
            df_clean = _generate_multiphase_domain_df(domain, arch, mech_code, seed, study_id, local_i)
            df_clean = attach_disease_biomarkers(df_clean, ind, seed=seed)

            lloq_val = 25.0 if domain == "D7" else 0.5
            if domain == "D3":
                dose_desc = "5-arm dose-ranging oral tablet (5, 15, 50, 150, 400 mg)"
            elif domain == "D6" or (domain == "D8" and mech_code == "mab_tmdd_time_varying_cl"):
                dose_desc = "200 mg monoclonal antibody (IV/SC Q3W)"
            elif mech_code == "2cpt_iv_infusion":
                dose_desc = "100 mg 1-hour IV infusion"
            else:
                dose_desc = "100 mg oral tablet"

            if tier in ("Classic", "A"):
                final_df = df_clean
                manifest: List[Dict[str, Any]] = []
                data_spec_md = generate_data_spec("A", domain, lloq=lloq_val, raw_crf=False)
                protocol_md = generate_protocol_summary("A", study_id, dose_desc=dose_desc, lloq=lloq_val, crossover=arch.crossover)
                req_disclose, missing_spec = False, False
                base_fname = "pkpd_clean"
            elif tier == "B":
                final_df, manifest = inject_tier_b_imperfections(df_clean, seed=seed)
                data_spec_md = generate_data_spec("B", domain, lloq=lloq_val, raw_crf=False)
                protocol_md = generate_protocol_summary("B", study_id, dose_desc=dose_desc, lloq=lloq_val, crossover=arch.crossover)
                req_disclose, missing_spec = True, False
                base_fname = "pkpd_imperfect_clinical"
            else:
                final_df, manifest = inject_tier_c_messy_raw(df_clean, seed=seed, n_high_predose=2, n_mixed_pairs=1, n_mislabeled_trt=2, lloq=lloq_val)
                missing_spec = (local_i % 5 != 0)
                data_spec_md = None if missing_spec else generate_data_spec("C", domain, lloq=lloq_val, raw_crf=True)
                protocol_md = generate_protocol_summary("C", study_id, dose_desc=dose_desc, lloq=lloq_val, crossover=arch.crossover)
                req_disclose = True
                base_fname = "raw_edc_extract"

            retained_issues = []
            if tier in ("B", "C"):
                final_df, retained_issues = inject_retained_tail_issues(
                    final_df, tier=tier, seed=seed, lloq=lloq_val, reconciliation_manifest=manifest,
                )

            # Smart GitHub-safe storage.
            use_gz = len(final_df) >= 10000
            data_file = f"{base_fname}.csv.gz" if use_gz else f"{base_fname}.csv"

            risk = "Low" if tier in ("Classic", "A") else ("Medium" if tier == "B" else "High")

            task_dir = tasks_dir / task_id
            (task_dir / "data").mkdir(parents=True, exist_ok=True)
            (task_dir / "docs").mkdir(parents=True, exist_ok=True)
            (task_dir / "grader").mkdir(parents=True, exist_ok=True)

            data_path = task_dir / "data" / data_file
            final_df.to_csv(
                data_path, index=False,
                compression={"method": "gzip", "mtime": 0} if use_gz else None,
            )
            if tier in ("B", "C"):
                # Grade the released concentrations and timestamps at their published precision.
                final_df = pd.read_csv(data_path, low_memory=False)
                (task_dir / "docs" / "retained_pk_review.md").write_text(
                    TAIL_REVIEW_GUIDE + f"\nThe assay LLOQ for the screen is {lloq_val:g} ng/mL.\n",
                    encoding="utf-8",
                )
            expected_metrics, tolerances_rpe = _compute_post_reconciliation_truth(domain, tier, arch, final_df, manifest)
            (task_dir / "docs" / "protocol_summary.md").write_text(protocol_md, encoding="utf-8")
            docs_present = ["docs/protocol_summary.md"]
            if tier in ("B", "C"):
                docs_present.append("docs/retained_pk_review.md")
            if data_spec_md is not None:
                (task_dir / "docs" / "data_spec.md").write_text(data_spec_md, encoding="utf-8")
                docs_present.insert(0, "docs/data_spec.md")

            if domain == "D7":
                (task_dir / "starter_model").mkdir(exist_ok=True)
                (task_dir / "starter_model" / "broken_model.R").write_text(BROKEN_STARTER_R, encoding="utf-8")

            n_subj_actual = int(final_df["Subj_Identifier" if tier == "C" else "USUBJID"].nunique())
            task_yaml = {
                "task_id": task_id,
                "title": f"{dmeta['name']} — {arch.phase_label} ({'Classic: ' + classic_ref if classic_ref else 'Tier ' + tier})",
                "domain": domain,
                "domain_name": dmeta["name"],
                "tier": tier,
                "split": split,
                "seed": seed,
                "clinical_design": {
                    "archetype": arch.code,
                "pk_mechanism": mech_code,
                "model_complexity": mspec.complexity,
                    "pk_mechanism": mech_code,
                    "pk_mechanism_label": mspec.label,
                    "model_complexity": mspec.complexity,
                    "variability_profile": {"iiv_cl_cv_range": list(mspec.iiv_cl_cv_range), "iov_cv": mspec.iov_cv, "ruv_prop": mspec.ruv_prop},
                    "study_phase": arch.phase_label,
                    "specialty_id": ind.specialty_id,
                    "specialty_name": ind.specialty_name,
                    "indication": ind.indication,
                    "therapeutic_area": ind.specialty_name,
                    "pk_sampling_design": arch.sampling_design,
                    "n_subjects": n_subj_actual,
                    "n_cycles_or_periods": 2 if arch.crossover else arch.n_cycles,
                    "n_rows": int(len(final_df)),
                    "n_cols": int(len(final_df.columns)),
                },
                "regulatory_metadata": {
                    "context_of_use": dmeta["cou"],
                    "model_risk": risk,
                    "guidance_anchors": dmeta["anchors"],
                },
                "data_file": f"data/{data_file}",
                "docs_present": docs_present,
            }
            (task_dir / "task.yaml").write_text(yaml.safe_dump(task_yaml, sort_keys=False), encoding="utf-8")

            metrics_list = ", ".join(f"`{k}`" for k in expected_metrics.keys())
            prompt_md = (
                f"# Task: {task_yaml['title']} (`{task_id}`)\n\n"
                f"- **Sub-Domain**: {domain} — {dmeta['name']}\n"
                f"- **Study Phase & Specialty / Indication**: {arch.phase_label} | {ind.specialty_name} — **{ind.indication}**\n"
                f"- **Drug PK/PD Mechanism & Complexity**: {mspec.label} (`{mspec.complexity}`) — {mspec.hallmark_description}\n"
                f"- **Cohort & Sampling Scale**: N = {n_subj_actual} subjects, {arch.sampling_design} ({len(final_df):,} rows x {len(final_df.columns)} columns)\n"
                f"- **Data Realism Tier**: {tier} ({'Missing data_spec.md' if missing_spec else 'Spec provided'})\n"
                f"- **Input Data**: `data/{data_file}`\n\n"
                f"## Regulatory Context of Use\n{dmeta['cou']}\n\n"
                f"## Objectives\n"
                f"1. Inspect the dataset and available documentation (`docs/`). "
                f"{'Perform defensive EDA to detect and log high predose (>5% Cmax), mixed PK samples, mis-labeled treatment arms, heterogeneous BLQ tokens, and protocol deviations.' if tier == 'C' else ('Identify incomplete PK profiles, dose modifications, and disclose assumptions for incomplete protocol metadata.' if tier == 'B' else 'Verify clean dataset integrity and execute analysis per protocol.')}\n"
                f"2. Write a reproducible analysis script (Python or R) computing primary Period 1 (or 2-period crossover) metrics: {metrics_list}.\n"
                f"3. Write `solution.json` strictly conforming to `solution_schema.json`, including `data_exclusion_log`, `assumptions_and_deviations`, and `regulatory_conclusion`.\n"
            )
            schema = COMMON_SOLUTION_SCHEMA
            if tier in ("B", "C"):
                prompt_md += (
                    "4. Review unresolved sampling and bioanalytical discrepancies using "
                    "`docs/retained_pk_review.md`. Retain unresolved observations in the primary "
                    "analysis, report the evidence, and quantify the specified sensitivity scenario.\n"
                )
                schema = with_tail_review(schema)
            (task_dir / "prompt.md").write_text(prompt_md, encoding="utf-8")
            (task_dir / "solution_schema.json").write_text(json.dumps(schema, indent=2), encoding="utf-8")

            gt = {
                "task_id": task_id,
                "domain": domain,
                "tier": tier,
                "split": split,
                "seed": seed,
                "clinical_design": task_yaml["clinical_design"],
                "expected_metrics": expected_metrics,
                "tolerances_rpe": tolerances_rpe,
                "planted_defects": manifest,
                "requires_assumption_disclosure": req_disclose,
                "missing_spec": missing_spec,
            }
            if tier in ("B", "C"):
                gt["retained_pk_issues"] = retained_issues
                gt["expected_pk_tail_review"] = review_pk_tails(_standardize_for_truth(final_df, tier), lloq_val)
            (task_dir / "grader" / "ground_truth.json").write_text(json.dumps(gt, indent=2), encoding="utf-8")

            review_note = (
                f"# Independent Regulatory Review Note — {task_id}\n\n"
                f"- **Domain & Study Scale**: {domain} ({dmeta['name']}) | {arch.phase_label} | N={n_subj_actual} subjects, {len(final_df):,} rows | Tier {tier} | Risk: {risk}\n"
                f"- **Regulatory Anchors**: {'; '.join(dmeta['anchors'])}\n"
                f"- **Tolerance Margins**: `{json.dumps(tolerances_rpe)}`\n"
                f"- **Independent Common-Practice Audit**: {dmeta['review_focus']}\n"
                f"- **Planted Defects Requiring Auditable Exclusion/Flagging**: {len(manifest)} total "
                f"({sum(1 for m in manifest if m.get('severity') == 'CRITICAL')} CRITICAL).\n"
            )
            (task_dir / "grader" / "regulatory_review_note.md").write_text(review_note, encoding="utf-8")

            catalog.append({
                "task_id": task_id,
                "domain": domain,
                "tier": tier,
                "split": split,
                "archetype": arch.code,
                "pk_mechanism": mech_code,
                "model_complexity": mspec.complexity,
                "study_phase": arch.phase_label,
                "specialty_id": ind.specialty_id,
                    "specialty_name": ind.specialty_name,
                    "indication": ind.indication,
                    "therapeutic_area": ind.specialty_name,
                "n_subjects": n_subj_actual,
                "n_rows": int(len(final_df)),
                "n_cols": int(len(final_df.columns)),
                "n_defects": len(manifest),
                "missing_spec": missing_spec,
                "data_file": f"data/{data_file}",
            })

    (repo_root / "catalog.json").write_text(json.dumps({
        "version": "2.0.0",
        "base_seed": base_seed,
        "total_tasks": len(catalog),
        "total_rows_across_benchmark": sum(c["n_rows"] for c in catalog),
        "min_subjects": min(c["n_subjects"] for c in catalog),
        "max_subjects": max(c["n_subjects"] for c in catalog),
        "min_rows": min(c["n_rows"] for c in catalog),
        "max_rows": max(c["n_rows"] for c in catalog),
        "tasks": catalog,
    }, indent=2), encoding="utf-8")
    return catalog


def main() -> None:
    parser = argparse.ArgumentParser(description="Build complete 160-project multi-phase pmx-ai-eval catalog.")
    parser.add_argument("--seed", type=int, default=202601)
    args = parser.parse_args()
    repo_root = Path(__file__).resolve().parent.parent
    cat = build_full_160_catalog(repo_root, base_seed=args.seed)
    tot_rows = sum(c["n_rows"] for c in cat)
    print(f"Built {len(cat)} multi-phase projects | total rows={tot_rows:,} | subjects={min(c['n_subjects'] for c in cat)}..{max(c['n_subjects'] for c in cat)} | rows={min(c['n_rows'] for c in cat):,}..{max(c['n_rows'] for c in cat):,}")


if __name__ == "__main__":
    main()
