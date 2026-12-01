"""Domain-specific pharmacometrics simulators covering all 8 sub-domains (D1-D8).

Every simulator is designed for full mathematical identifiability from the raw
agent-visible dataset and adheres to FDA/EMA/ICH M15 cohort & design standards.
"""

from __future__ import annotations

from typing import Any, Dict, Tuple
import numpy as np
import pandas as pd

from synthetic_factory.core_simulators.pk_simulator import (
    OneCptOralParams,
    simulate_one_cpt_study,
)

SAMPLE_TIMES_STD = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0]


def simulate_d3_pkpd_er(
    n_subjects: int,
    seed: int,
    study_id: str,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate a 5-arm dose-ranging Phase 2 PK/PD Emax & E-R study (fully identifiable E0/Emax/EC50)."""
    rng = np.random.default_rng(seed)
    n_tot = max(45, n_subjects)
    doses = [5.0, 15.0, 50.0, 150.0, 400.0]
    params = OneCptOralParams(tv_cl=5.0, tv_v=50.0, tv_ka=1.2, omega_cl=0.22, omega_v=0.18, omega_ka=0.22, sigma_prop=0.06, sigma_add=0.02)
    df, truth = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=100.0, sample_times=SAMPLE_TIMES_STD,
        params=params, seed=seed, study_id=study_id,
    )

    emax_true = round(float(rng.uniform(70.0, 85.0)), 2)
    ec50_true = round(float(rng.uniform(350.0, 550.0)), 2)
    e0_true = round(float(rng.uniform(12.0, 18.0)), 2)

    subjs = sorted(df["USUBJID"].unique())
    dose_map = {s: doses[i % len(doses)] for i, s in enumerate(subjs)}

    # Scale AMT and DV proportionally to assigned dose arm so Cmax spans ~60 to ~6000 ng/mL
    for s, d_arm in dose_map.items():
        scale = d_arm / 100.0
        s_mask = df["USUBJID"] == s
        df.loc[s_mask & (df["EVID"] == 1), "AMT"] = d_arm
        df.loc[s_mask & (df["EVID"] == 0), "DV"] = np.round(df.loc[s_mask & (df["EVID"] == 0), "DV"] * scale, 3)
        df.loc[s_mask, "TRT"] = f"DOSE_{int(d_arm)}MG"

    subj_pd = {}
    for _, row in truth.iterrows():
        s = row["USUBJID"]
        cmax_scaled = float(row["cmax"]) * (dose_map[s] / 100.0)
        pd_obs = e0_true + (emax_true * cmax_scaled) / (ec50_true + cmax_scaled) + float(rng.normal(0.0, 1.5))
        prob_resp = 1.0 / (1.0 + np.exp(-(-2.0 + 0.0020 * cmax_scaled)))
        resp_bin = int(rng.random() < prob_resp)
        subj_pd[s] = (round(pd_obs, 3), resp_bin)

    df["PD_BIOMARKER"] = df["USUBJID"].map(lambda s: subj_pd[s][0])
    df["RESPONSE_BIN"] = df["USUBJID"].map(lambda s: subj_pd[s][1])
    return df, {"generating_params": {"e0_baseline": e0_true, "emax_true": emax_true, "ec50_ng_ml": ec50_true}}


def simulate_d4_special_pop(
    n_subjects: int,
    seed: int,
    study_id: str,
    organ: str = "renal",
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate FDA-aligned Renal/Hepatic Impairment study (8-10 subjects per stratum)."""
    n_tot = max(40, n_subjects)
    strata = ["NORMAL", "MILD", "MODERATE", "SEVERE"]
    cl_mults = {"NORMAL": 1.0, "MILD": 0.80, "MODERATE": 0.56, "SEVERE": 0.35}
    params = OneCptOralParams(tv_cl=6.0, tv_v=55.0, tv_ka=1.2, omega_cl=0.20, omega_v=0.16, omega_ka=0.22)
    df, _ = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=100.0, sample_times=SAMPLE_TIMES_STD,
        params=params, seed=seed, study_id=study_id,
    )
    subjs = sorted(df["USUBJID"].unique())
    strata_map = {s: strata[i % len(strata)] for i, s in enumerate(subjs)}
    df["ORGAN_GROUP"] = df["USUBJID"].map(strata_map)
    for s, grp in strata_map.items():
        auc_scale = 1.0 / cl_mults[grp]
        obs_mask = (df["USUBJID"] == s) & (df["EVID"] == 0)
        df.loc[obs_mask, "DV"] = np.round(df.loc[obs_mask, "DV"] * auc_scale, 3)

    return df, {"generating_params": {"organ": organ, "cl_multipliers": cl_mults}}


def simulate_d5_ddi_be(
    n_subjects: int,
    seed: int,
    study_id: str,
    mode: str = "be",
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate 2x2 Crossover Bioequivalence or CYP3A4 DDI study."""
    rng = np.random.default_rng(seed)
    n_tot = max(28, n_subjects)
    if mode == "ddi":
        rel_f = round(float(rng.uniform(2.1, 3.1)), 3)
        labels = ("VICTIM_ALONE", "VICTIM_PLUS_INHIBITOR")
    else:
        rel_f = round(float(rng.uniform(0.95, 1.05)), 3)
        labels = ("REF_FASTED", "TEST_FASTED")

    params = OneCptOralParams(tv_cl=5.0, tv_v=48.0, tv_ka=1.2, omega_cl=0.26, omega_v=0.18, omega_ka=0.22)
    df, _ = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=100.0, sample_times=SAMPLE_TIMES_STD,
        params=params, seed=seed, study_id=study_id,
        crossover=True, period_effect=1.01, iov_cl=0.09, trt_labels=labels, trt_rel_f=rel_f,
    )
    return df, {"generating_params": {"mode": mode, "rel_f": rel_f, "labels": list(labels)}}


def simulate_d6_biologics_optimus(
    n_subjects: int,
    seed: int,
    study_id: str,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate mAb PK with ADA+ clearance increase across the full dosing interval."""
    rng = np.random.default_rng(seed)
    n_tot = max(44, n_subjects)
    tv_cl_mab = round(float(rng.uniform(0.011, 0.015)), 5)
    tv_v_mab = round(float(rng.uniform(3.4, 4.4)), 3)
    ada_cl_mult = round(float(rng.uniform(1.50, 1.85)), 3)

    params = OneCptOralParams(tv_cl=tv_cl_mab, tv_v=tv_v_mab, tv_ka=0.06, omega_cl=0.20, omega_v=0.16, omega_ka=0.20)
    mab_times = [0.0, 2.0, 24.0, 72.0, 168.0, 336.0, 504.0, 672.0]
    df, _ = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=200.0, sample_times=mab_times,
        params=params, seed=seed, study_id=study_id,
    )
    subjs = sorted(df["USUBJID"].unique())
    ada_pos = set(rng.choice(subjs, size=max(10, int(len(subjs) * 0.30)), replace=False))
    df["ADA_STATUS"] = df["USUBJID"].map(lambda s: 1 if s in ada_pos else 0)
    # Apply consistent ADA+ clearance elevation across the dosing profile
    ada_obs = (df["ADA_STATUS"] == 1) & (df["EVID"] == 0)
    df.loc[ada_obs, "DV"] = np.round(df.loc[ada_obs, "DV"] / ada_cl_mult, 3)

    return df, {"generating_params": {"linear_cl_l_hr": tv_cl_mab, "ada_cl_increase_ratio": ada_cl_mult}}


def simulate_d7_diagnostics_repair(
    n_subjects: int,
    seed: int,
    study_id: str,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate a high-BLQ PopPK dataset paired with a deliberately broken starter model."""
    n_tot = max(40, n_subjects)
    params = OneCptOralParams(tv_cl=5.8, tv_v=52.0, tv_ka=1.1, omega_cl=0.26, omega_v=0.20, omega_ka=0.25, lloq=12.0)
    df, _ = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=100.0, sample_times=SAMPLE_TIMES_STD,
        params=params, seed=seed, study_id=study_id,
    )
    return df, {"generating_params": {"tv_cl": params.tv_cl, "tv_v": params.tv_v, "lloq": params.lloq}}


def simulate_d8_midd_trial_sim(
    n_subjects: int,
    seed: int,
    study_id: str,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Simulate Phase 2/3 PopPK dataset for N=2000 Monte Carlo PTA & labeling dose justification."""
    n_tot = max(54, n_subjects)
    params = OneCptOralParams(tv_cl=5.0, tv_v=50.0, tv_ka=1.2, omega_cl=0.26, omega_v=0.20, omega_ka=0.25)
    df, _ = simulate_one_cpt_study(
        n_subjects=n_tot, dose_mg=100.0, sample_times=SAMPLE_TIMES_STD,
        params=params, seed=seed, study_id=study_id,
    )
    return df, {"generating_params": {"tv_cl": params.tv_cl, "omega_cl": params.omega_cl, "target_auc": 15000.0}}
