"""Vectorized Multi-Phase Clinical Trial PK/PD Generator (Phase 1 FIH to Pivotal Phase 3).

Supports realistic clinical pharmacology study archetypes with distinct sample sizes
(N = 20 to 850+ subjects), sampling densities (intensive rich, crossover, multi-cycle
oncology, sparse pediatric, and hybrid Phase 1-3 longitudinal pools yielding 300 to
120,000+ rows), and disease-specific demographic/covariate distributions.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Tuple
import numpy as np
import pandas as pd

from synthetic_factory.core_simulators.clinical_events import actual_dose_matrix, cohort_assignment, dose_assignment
from synthetic_factory.core_simulators.mechanistic_models import MECHANISMS, simulate_mechanism_ipred


@dataclass(frozen=True)
class StudyArchetype:
    code: str
    phase_label: str
    therapeutic_area: str
    sampling_design: str
    n_subjects: int
    n_cycles: int                # >1 for multi-cycle oncology or longitudinal Phase 3
    sample_times: Tuple[float, ...]
    rich_fraction: float         # Fraction of subjects with rich profile (rest get sparse)
    crossover: bool = False
    is_oncology: bool = False
    is_pediatric: bool = False
    is_organ_impairment: bool = False


ARCHETYPES: Dict[str, StudyArchetype] = {
    "ph1_fih_sad": StudyArchetype(
        code="ph1_fih_sad",
        phase_label="Phase 1 FIH SAD (Healthy Volunteers)",
        therapeutic_area="Healthy Volunteer",
        sampling_design="Intensive Rich (14 pts, 0-72h)",
        n_subjects=24, n_cycles=1,
        sample_times=(0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0, 48.0, 72.0),
        rich_fraction=1.0,
    ),
    "ph1_mad_hv": StudyArchetype(
        code="ph1_mad_hv",
        phase_label="Phase 1 MAD Multi-Day (Healthy Volunteers)",
        therapeutic_area="Healthy Volunteer",
        sampling_design="Day 1 Rich + Days 2-7 Troughs + Day 7 Rich (3 cycles)",
        n_subjects=36, n_cycles=3,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=1.0,
    ),
    "ph1_babe_ddi": StudyArchetype(
        code="ph1_babe_ddi",
        phase_label="Phase 1 2x2 Crossover BA/BE or DDI",
        therapeutic_area="Healthy Volunteer",
        sampling_design="2-Period Crossover Intensive (14 pts/period)",
        n_subjects=32, n_cycles=1,
        sample_times=(0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=1.0, crossover=True,
    ),
    "ph1_organ_imp": StudyArchetype(
        code="ph1_organ_imp",
        phase_label="Phase 1 Dedicated Organ Impairment (Renal/Hepatic)",
        therapeutic_area="Renal/Hepatic Impairment",
        sampling_design="4-Strata Intensive Extended (15 pts, 0-96h)",
        n_subjects=40, n_cycles=1,
        sample_times=(0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0, 72.0, 96.0),
        rich_fraction=1.0, is_organ_impairment=True,
    ),
    "trans_pediatric": StudyArchetype(
        code="trans_pediatric",
        phase_label="Translational / Pediatric Bridging Study",
        therapeutic_area="Pediatrics",
        sampling_design="Adult Rich Reference + Pediatric Sparse Opportunistic (6 pts)",
        n_subjects=48, n_cycles=1,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.35, is_pediatric=True,
    ),
    "ph1b2a_oncology": StudyArchetype(
        code="ph1b2a_oncology",
        phase_label="Phase 1b/2a Oncology Dose Escalation & Expansion (Project Optimus)",
        therapeutic_area="Oncology (NSCLC/CRC/Breast)",
        sampling_design="Multi-Cycle Q3W (5 cycles: C1 Rich + C2-C5 Sparse)",
        n_subjects=120, n_cycles=5,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.45, is_oncology=True,
    ),
    "ph2b_non_onc": StudyArchetype(
        code="ph2b_non_onc",
        phase_label="Phase 2b Non-Oncology Dose-Ranging (Cardiometabolic/Immunology)",
        therapeutic_area="Cardiometabolic (T2DM/HF)",
        sampling_design="5-Arm Multi-Visit (3 visits: 30% Rich + 70% Sparse)",
        n_subjects=220, n_cycles=3,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.30,
    ),
    "pivotal_ph13_pool": StudyArchetype(
        code="pivotal_ph13_pool",
        phase_label="Pooled Phase 1-3 Pivotal NDA PopPK/E-R Dataset (Non-Oncology)",
        therapeutic_area="Cardiometabolic / Immunology Global Pool",
        sampling_design="Hybrid Pool: Ph1 Rich + Ph2 Semi-Rich + Ph3 Longitudinal (6 visits)",
        n_subjects=560, n_cycles=6,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.18,
    ),
    "pivotal_ph3_oncology": StudyArchetype(
        code="pivotal_ph3_oncology",
        phase_label="Pooled Phase 1b-3 Pivotal Oncology BLA/NDA Dataset",
        therapeutic_area="Oncology (Global Multi-Regional)",
        sampling_design="Longitudinal Multi-Cycle Oncology (12 cycles, >75k-115k rows)",
        n_subjects=750, n_cycles=12,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.15, is_oncology=True,
    ),
    "pivotal_ph3_longitudinal": StudyArchetype(
        code="pivotal_ph3_longitudinal",
        phase_label="Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology)",
        therapeutic_area="Cardiometabolic (Global Multi-Regional Ph3)",
        sampling_design="Hybrid Ph1 Rich + Ph2/3 16-Visit Longitudinal (>105,000 rows)",
        n_subjects=850, n_cycles=16,
        sample_times=(0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0),
        rich_fraction=0.12,
    ),
}


def generate_demographics(arch: StudyArchetype, rng: np.random.Generator, study_id: str) -> pd.DataFrame:
    """Generate realistic therapeutic-area-specific subject demographics & covariates."""
    n = arch.n_subjects
    ids = np.arange(1, n + 1)
    usubjids = [f"{study_id}-{i:04d}" for i in ids]
    sex = rng.choice(["M", "F"], size=n, p=[0.52, 0.48])

    if arch.is_pediatric:
        # 35% adult reference, 65% pediatric across infant/child/adolescent
        n_adult = int(n * 0.35)
        age = np.concatenate([
            np.round(rng.uniform(20, 50, size=n_adult), 1),
            np.round(rng.uniform(0.5, 17.5, size=n - n_adult), 1),
        ])
        wt = np.where(age >= 18, np.clip(rng.normal(72, 11, n), 50, 105), np.clip(6.0 + 3.1 * age + rng.normal(0, 3.0, n), 4.5, 68.0))
        crcl = np.clip(rng.normal(105, 18, n), 55, 145)
        alb = np.clip(rng.normal(42, 3, n), 34, 50)
    elif arch.is_oncology:
        age = np.round(np.clip(rng.normal(63, 10, n), 36, 85), 0)
        wt = np.clip(rng.normal(70, 14, n), 42, 118)
        crcl = np.clip(rng.normal(78, 24, n), 25, 140)
        alb = np.clip(rng.normal(36, 4.5, n), 24, 46)
    elif arch.is_organ_impairment:
        age = np.round(np.clip(rng.normal(58, 11, n), 32, 79), 0)
        wt = np.clip(rng.normal(76, 14, n), 48, 120)
        crcl = np.clip(rng.normal(68, 34, n), 14, 135)
        alb = np.clip(rng.normal(35, 5.5, n), 22, 46)
    elif "Cardiometabolic" in arch.therapeutic_area:
        age = np.round(np.clip(rng.normal(56, 12, n), 26, 82), 0)
        wt = np.clip(rng.normal(86, 18, n), 48, 148)
        crcl = np.clip(rng.normal(84, 24, n), 24, 145)
        alb = np.clip(rng.normal(41, 3.5, n), 30, 50)
    else:  # Healthy Volunteer
        age = np.round(np.clip(rng.normal(34, 9, n), 18, 55), 0)
        wt = np.clip(rng.normal(73, 10, n), 52, 98)
        crcl = np.clip(rng.normal(108, 14, n), 82, 140)
        alb = np.clip(rng.normal(44, 2.2, n), 38, 50)

    demo = pd.DataFrame({
        "ID": ids,
        "USUBJID": usubjids,
        "AGE": age,
        "SEX": sex,
        "WT": np.round(wt, 1),
        "CRCL": np.round(crcl, 1),
        "ALB_GL": np.round(alb, 1),
        "RACE": rng.choice(["WHITE", "ASIAN", "BLACK", "OTHER"], size=n, p=[0.58, 0.24, 0.12, 0.06]),
        "REGION": rng.choice(["NA", "EU", "APAC", "LATAM"], size=n, p=[0.40, 0.30, 0.22, 0.08]),
    })

    if arch.is_pediatric:
        demo["PED_COHORT"] = np.where(demo["AGE"] >= 18, "ADULT_REF", np.where(demo["AGE"] >= 12, "ADOLESCENT", np.where(demo["AGE"] >= 2, "CHILD", "INFANT")))

    return demo


def simulate_multiphase_vectorized(
    arch: StudyArchetype,
    tv_cl: float,
    tv_v: float,
    tv_ka: float,
    omega_cl: float,
    omega_v: float,
    omega_ka: float,
    beta_crcl_cl: float,
    seed: int,
    study_id: str,
    dose_mg: float = 100.0,
    lloq: float = 0.5,
    trt_labels: Tuple[str, str] = ("REF_100MG", "TEST_100MG"),
    trt_rel_f: float = 1.0,
    multi_dose_arms: List[float] | None = None,
    mech_code: str = "1cpt_linear_oral",
    *,
    tier: str = "A",
    organ_design: str | None = None,
    renal_fraction: float = .5,
    trt_cl_multiplier: float = 1.0,
    export_ipred: bool = False,
    heterogeneous_clinical_pk: bool = False,
) -> pd.DataFrame:
    """Fully vectorized multi-phase / multi-cycle PK simulation (runs 100k+ rows in <0.2s)."""
    rng = np.random.default_rng(seed)
    demo = generate_demographics(arch, rng, study_id)
    n = len(demo)

    # Assign study pool identifiers for pooled Phase 1-3 datasets
    if arch.code.startswith("pivotal"):
        n_ph1 = max(24, int(n * 0.08))
        n_ph2 = max(60, int(n * 0.22))
        study_pool = (
            [f"{study_id}-PH1"] * n_ph1
            + [f"{study_id}-PH2"] * n_ph2
            + [f"{study_id}-PH3"] * (n - n_ph1 - n_ph2)
        )
        demo["STUDYID"] = study_pool
        is_rich = np.array([True] * n_ph1 + [False] * (n - n_ph1))
    else:
        demo["STUDYID"] = study_id
        n_rich = max(12, int(round(n * arch.rich_fraction)))
        is_rich = np.array([True] * n_rich + [False] * (n - n_rich))

    demo["PK_DENSITY"] = np.where(is_rich, "RICH", "SPARSE")

    if organ_design == "renal":
        # Prespecified strata from the actual simulated renal measurements.
        strata_rng = np.random.default_rng(seed + 8351)
        strata = strata_rng.permutation(np.resize(np.arange(4), n))
        renal_bounds = np.asarray([(90, 132), (60, 89.9), (30, 59.9), (15, 29.9)])
        limits = renal_bounds[strata]
        demo["EGFR_ABS_ML_MIN"] = np.round(strata_rng.uniform(limits[:, 0], limits[:, 1]), 1)
        demo["CRCL"] = demo["EGFR_ABS_ML_MIN"]
        demo["ORGAN_GROUP"] = np.asarray(["NORMAL", "MILD", "MODERATE", "SEVERE"])[strata]
    if organ_design == "hepatic":
        strata_rng = np.random.default_rng(seed + 8351)
        strata = strata_rng.permutation(np.resize(np.arange(4), n))
        score_bounds = np.asarray([(0, 0), (5, 6), (7, 9), (10, 14)])[strata]
        demo["CHILD_PUGH_SCORE"] = strata_rng.integers(score_bounds[:, 0], score_bounds[:, 1] + 1)
        demo["ORGAN_GROUP"] = np.asarray(["NORMAL", "MILD", "MODERATE", "SEVERE"])[strata]
        demo["ALB_GL"] = np.round(np.clip(demo["ALB_GL"].to_numpy() + 7 - 4 * strata, 20, 50), 1)
    # Individual PK parameters
    eta_cl = rng.normal(0.0, omega_cl, size=n)
    eta_v = rng.normal(0.0, omega_v, size=n)
    eta_ka = rng.normal(0.0, omega_ka, size=n)

    cl_i = tv_cl * ((demo["WT"].values / 70.0) ** 0.75) * ((demo["CRCL"].values / 90.0) ** beta_crcl_cl) * np.exp(eta_cl)
    if organ_design == "renal":
        cl_i *= (1 - renal_fraction) + renal_fraction * np.minimum(demo["EGFR_ABS_ML_MIN"].to_numpy() / 100, 1.2)
    if organ_design == "hepatic":
        score = demo["CHILD_PUGH_SCORE"].to_numpy()
        cl_i *= np.exp(-.065 * np.maximum(score - 3, 0))
    if organ_design == "pediatric":
        pma_weeks = 40 + demo["AGE"].to_numpy() * 52
        cl_i *= 1.0 / (1.0 + (47.0 / pma_weeks) ** 3.2)
        demo["PMA_WKS"] = np.round(pma_weeks, 1)
    v_i = tv_v * (demo["WT"].values / 70.0) * np.exp(eta_v)
    ka_i = tv_ka * np.exp(eta_ka)
    clinical_rng = np.random.default_rng(seed + 56629)
    f_i = np.ones(n)
    if heterogeneous_clinical_pk:
        # Study-wide mixture of slower and faster disposition, independent
        # of allocation and stable across each participant's PK occasions.
        clearance_group = clinical_rng.choice([.52, 1.0, 1.85], n, p=[.08, .82, .10])
        cl_i *= clearance_group * np.exp(np.clip(clinical_rng.normal(0., .24, n), -.65, .65))
        v_i *= np.exp(np.clip(clinical_rng.normal(0., .27, n), -.65, .65))
        if mech_code != "2cpt_iv_infusion":
            rate_group = clinical_rng.choice([.25, 1., 2.1], n, p=[.14, .76, .10])
            ka_i *= rate_group * np.exp(np.clip(clinical_rng.normal(0., .24, n), -.60, .60))
            f_i = clinical_rng.uniform(.80, 1., n)
            limited_absorption = clinical_rng.random(n) < .13
            f_i[limited_absorption] = clinical_rng.uniform(.28, .62, limited_absorption.sum())

    # Multi-dose arm assignment (e.g., Phase 2b D3)
    if multi_dose_arms:
        subj_dose = dose_assignment(n, multi_dose_arms, seed)
        subj_trt = np.array([f"DOSE_{int(d)}MG" for d in subj_dose])
    else:
        subj_dose = np.full(n, dose_mg, dtype=float)
        subj_trt = np.full(n, trt_labels[0])

    if organ_design == "pediatric":
        subj_dose = np.round(np.minimum(dose_mg, dose_mg * demo["WT"].to_numpy() / 70), 3)
        subj_trt = np.full(n, "WEIGHT_BASED")
    periods = [1, 2] if arch.crossover else list(range(1, arch.n_cycles + 1))
    amounts = actual_dose_matrix(subj_dose, len(periods), tier, seed)
    sequence = np.where(dose_assignment(n, [0.0, 1.0], seed + 3) == 0, "RT", "TR")
    randomized = arch.crossover or multi_dose_arms is not None
    demo["ANALYSIS_COHORT"] = cohort_assignment(
        n, randomized, randomized and tier in {"B", "C"}, seed,
    )
    rich_times = np.array(arch.sample_times, dtype=float)
    # Sparse subjects get a realistic 6-point subset (0, 1, 2, 4, 6, 24h) preserving 2/4/6h & terminal elimination
    if float(np.max(rich_times)) > 100.0:
        # mAb multi-week sparse schedule preserving 1h/2h peak, 168h interior, and 672h terminal phase
        sparse_times = np.array([0.0, 1.0, 2.0, 24.0, 168.0, 336.0, 672.0], dtype=float)
    else:
        sparse_times = np.array([0.0, 1.0, 2.0, 4.0, 6.0, 24.0, 48.0], dtype=float)

    blocks = []
    for per in periods:
        # Cycle 1 uses rich/sparse split; cycles >= 2 in longitudinal studies use full or trough/peak schedule
        if arch.crossover:
            seq = sequence
            trt_per = np.where(((seq == "RT") & (per == 1)) | ((seq == "TR") & (per == 2)), trt_labels[0], trt_labels[1])
            f_mult = np.where(trt_per == trt_labels[0], 1.0, trt_rel_f)
            kappa = rng.normal(0.0, MECHANISMS[mech_code].iov_cv, size=n)
        else:
            seq = np.full(n, f"CYCLE_{per}" if arch.n_cycles > 1 else "SINGLE")
            trt_per = subj_trt
            f_mult = np.ones(n)
            kappa = rng.normal(0.0, MECHANISMS[mech_code].iov_cv * 0.7, size=n) if per > 1 else np.zeros(n)

        cl_p = cl_i * np.exp(kappa)
        if arch.crossover:
            cl_p = cl_p * np.where(trt_per == trt_labels[0], 1.0, trt_cl_multiplier)
        # Dosing block (EVID=1)
        dose_blk = demo.copy()
        dose_blk["PERIOD"] = per
        dose_blk["SEQUENCE"] = seq
        dose_blk["TRT"] = trt_per
        dose_blk["NOMTIME"] = 0.0
        dose_blk["TIME"] = 0.0
        dose_blk["AMT"] = amounts[:, per - 1]
        dose_blk["PRESCRIBED_DOSE_MG"] = subj_dose
        dose_blk["EVID"] = 1
        dose_blk["MDV"] = 1
        dose_blk["CMT"] = 1
        dose_blk["DV"] = np.nan
        dose_blk["BLOQ"] = 0
        blocks.append(dose_blk)

        # Observation block (EVID=0): Cycle 1 uses rich vs sparse; later longitudinal cycles use sparse (or rich for Ph1 MAD)
        use_times_rich = rich_times if (per == 1 or arch.crossover or arch.code == "ph1_mad_hv") else sparse_times
        for density_flag, t_vec in [(True, use_times_rich), (False, sparse_times)]:
            idx_sub = np.where(is_rich == density_flag)[0]
            if len(idx_sub) == 0:
                continue
            m = len(t_vec)
            k = len(idx_sub)
            t_grid = np.tile(t_vec, k)
            rep_idx = np.repeat(idx_sub, m)

            mspec = MECHANISMS[mech_code]
            d_sub = amounts[idx_sub, per - 1] * f_mult[idx_sub]
            cl_sub = cl_p[idx_sub]
            v_sub = v_i[idx_sub]
            ka_sub = ka_i[idx_sub]
            f_sub = np.minimum(f_i[idx_sub], 1 / f_mult[idx_sub])
            if heterogeneous_clinical_pk:
                # Real collection time varies within the visit windows.
                # Interpolate a symmetric local PK grid rather than treating
                # legitimately off-schedule samples as transcription errors.
                gaps = np.diff(t_vec)
                widths = np.r_[0., .32 * np.minimum(gaps[:-1], gaps[1:]), .32 * gaps[-1]]
                bias = clinical_rng.normal(0., .16, (k, 1))
                offsets = np.clip(bias + clinical_rng.normal(0., .32, (k, m)), -.98, .98)
                t_actual = np.round(t_vec + offsets * widths, 3)
                grid = np.unique((t_vec[:, None] + widths[:, None] * np.linspace(-1.01, 1.01, 11)).ravel())
                prediction = simulate_mechanism_ipred(
                    mech_code, grid, d_sub, cl_sub, v_sub, ka_sub, period=per, oral_fraction=f_sub,
                )
                ipred_mat = np.array([np.interp(times, grid, values) for times, values in zip(t_actual, prediction)])
                actual_flat = t_actual.reshape(-1)
            else:
                ipred_mat = simulate_mechanism_ipred(mech_code, t_vec, d_sub, cl_sub, v_sub, ka_sub, period=per)
                actual_flat = t_grid
            ipred = ipred_mat.reshape(-1)

            eps_p = rng.normal(0.0, mspec.ruv_prop, size=len(t_grid))
            if heterogeneous_clinical_pk:
                eps_p += clinical_rng.standard_t(5, len(t_grid)) * .08
            eps_a = rng.normal(0.0, 0.04, size=len(t_grid))
            obs = np.where(t_grid == 0.0, 0.0, np.maximum(ipred * (1.0 + eps_p) + eps_a, 0.0))
            bloq = np.where((t_grid > 0.0) & (obs < lloq), 1, 0)
            dv = np.where(bloq == 1, 0.0, np.round(obs, 3))

            obs_blk = demo.iloc[rep_idx].copy().reset_index(drop=True)
            obs_blk["PERIOD"] = per
            obs_blk["SEQUENCE"] = seq[rep_idx]
            obs_blk["TRT"] = trt_per[rep_idx]
            obs_blk["NOMTIME"] = t_grid
            obs_blk["TIME"] = actual_flat
            obs_blk["AMT"] = 0.0
            obs_blk["PRESCRIBED_DOSE_MG"] = subj_dose[rep_idx]
            if export_ipred:
                obs_blk["_IPRED"] = ipred
            obs_blk["EVID"] = 0
            obs_blk["MDV"] = np.where(bloq == 1, 1, 0)
            obs_blk["CMT"] = 2
            obs_blk["DV"] = dv
            obs_blk["BLOQ"] = bloq
            blocks.append(obs_blk)

    df = pd.concat(blocks, ignore_index=True)
    df = df.sort_values(["ID", "PERIOD", "NOMTIME", "EVID"], ascending=[True, True, True, False]).reset_index(drop=True)
    return df
