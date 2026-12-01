"""Seed-locked analytical PK/PD simulator and regulatory NCA ground-truth engine.

All synthetic datasets in pmx-ai-eval are generated deterministically from known
population parameters (theta, Omega, sigma) so that agent parameter estimates
and NCA metrics can be graded against exact mathematical ground truth.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class OneCptOralParams:
    tv_cl: float = 5.0       # Typical clearance (L/h)
    tv_v: float = 50.0       # Typical volume of distribution (L)
    tv_ka: float = 1.2       # Absorption rate constant (1/h)
    omega_cl: float = 0.25   # IIV SD on log(CL)
    omega_v: float = 0.20    # IIV SD on log(V)
    omega_ka: float = 0.30   # IIV SD on log(KA)
    sigma_prop: float = 0.10 # Proportional residual error SD
    sigma_add: float = 0.05  # Additive residual error SD (ng/mL)
    beta_wt_cl: float = 0.75 # Allometric exponent of WT on CL
    beta_wt_v: float = 1.00  # Allometric exponent of WT on V
    beta_crcl_cl: float = 0.0 # Exponent of CRCL on CL
    lloq: float = 0.5        # Lower limit of quantification (ng/mL)


def one_cpt_oral_conc(
    times: np.ndarray,
    dose_mg: float,
    cl: float,
    v: float,
    ka: float,
) -> np.ndarray:
    """Exact analytical 1-compartment first-order oral concentration (ng/mL).

    Units: dose in mg, CL in L/h, V in L, time in h -> mg/L = ug/mL = 1000 ng/mL.
    """
    ke = cl / v
    t = np.maximum(times, 0.0)
    if abs(ka - ke) < 1e-6:
        ke = ke * 0.999
    # mg/L * 1000 -> ng/mL
    conc = (dose_mg * 1000.0 / v) * (ka / (ka - ke)) * (np.exp(-ke * t) - np.exp(-ka * t))
    conc = np.where(times <= 0.0, 0.0, np.maximum(conc, 0.0))
    return conc


def compute_nca_linear_up_log_down(times: np.ndarray, concs: np.ndarray) -> Dict[str, float]:
    """Compute regulatory-standard linear-up / log-down trapezoidal NCA metrics."""
    order = np.argsort(times)
    t = np.asarray(times[order], dtype=float)
    c = np.asarray(concs[order], dtype=float)
    valid = ~np.isnan(c)
    t, c = t[valid], c[valid]
    if len(t) < 3:
        return {"cmax": float("nan"), "tmax": float("nan"), "auclast": float("nan"), "aucinf": float("nan"), "half_life": float("nan")}

    cmax_idx = int(np.argmax(c))
    cmax = float(c[cmax_idx])
    tmax = float(t[cmax_idx])

    # Linear-up / log-down trapezoidal AUClast
    pos_idx = np.where(c > 0)[0]
    if len(pos_idx) == 0:
        return {"cmax": 0.0, "tmax": float("nan"), "auclast": 0.0, "aucinf": float("nan"), "half_life": float("nan")}
    last_pos = int(pos_idx[-1])

    auclast = 0.0
    for i in range(last_pos):
        dt = t[i + 1] - t[i]
        c1, c2 = c[i], c[i + 1]
        if c2 >= c1 or c1 <= 0 or c2 <= 0:
            auclast += 0.5 * (c1 + c2) * dt
        else:
            auclast += (c1 - c2) / np.log(c1 / c2) * dt

    # Terminal elimination rate lambda_z from last 3 positive post-Cmax points
    term_idx = [idx for idx in pos_idx if idx > cmax_idx]
    if len(term_idx) >= 3:
        use = term_idx[-3:]
        slope, _ = np.polyfit(t[use], np.log(c[use]), 1)
        lambda_z = float(-slope) if slope < 0 else float("nan")
    else:
        lambda_z = float("nan")

    if np.isfinite(lambda_z) and lambda_z > 0:
        half_life = float(np.log(2.0) / lambda_z)
        aucinf = float(auclast + c[last_pos] / lambda_z)
    else:
        half_life = float("nan")
        aucinf = float("nan")

    return {
        "cmax": round(cmax, 4),
        "tmax": round(tmax, 4),
        "auclast": round(auclast, 4),
        "aucinf": round(aucinf, 4) if np.isfinite(aucinf) else float("nan"),
        "half_life": round(half_life, 4) if np.isfinite(half_life) else float("nan"),
    }


def simulate_one_cpt_study(
    n_subjects: int,
    dose_mg: float,
    sample_times: List[float],
    params: OneCptOralParams,
    seed: int,
    study_id: str = "PMX-SYN-001",
    crossover: bool = False,
    period_effect: float = 1.0,
    iov_cl: float = 0.0,
    trt_labels: Tuple[str, str] = ("REF_100MG", "TEST_100MG"),
    trt_rel_f: float = 1.0,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Simulate a clean Tier-A single-dose or 2-period crossover PK dataset.

    Returns:
        df: Clean NONMEM/CDISC-style observation + dosing table.
        subject_truth: Subject-level true PK parameters and exact NCA metrics.
    """
    rng = np.random.default_rng(seed)
    rows = []
    truth_rows = []
    periods = [1, 2] if crossover else [1]

    for subj_i in range(1, n_subjects + 1):
        usubjid = f"{study_id}-{subj_i:03d}"
        wt = float(np.clip(rng.normal(72.0, 12.0), 45.0, 115.0))
        age = int(np.clip(rng.normal(46.0, 13.0), 19, 78))
        sex = "F" if rng.random() < 0.48 else "M"
        crcl = float(np.clip(rng.normal(92.0, 22.0), 28.0, 145.0))

        eta_cl = rng.normal(0.0, params.omega_cl)
        eta_v = rng.normal(0.0, params.omega_v)
        eta_ka = rng.normal(0.0, params.omega_ka)

        seq = "RT" if subj_i % 2 == 1 else "TR"

        for per in periods:
            kappa_cl = rng.normal(0.0, iov_cl) if (crossover and iov_cl > 0) else 0.0
            if crossover:
                trt = trt_labels[0] if ((seq == "RT" and per == 1) or (seq == "TR" and per == 2)) else trt_labels[1]
                f_bio = 1.0 if trt == trt_labels[0] else trt_rel_f
                per_mult = 1.0 if per == 1 else period_effect
            else:
                trt = trt_labels[0]
                f_bio = 1.0
                per_mult = 1.0

            cl_i = (
                params.tv_cl
                * ((wt / 70.0) ** params.beta_wt_cl)
                * ((crcl / 90.0) ** params.beta_crcl_cl)
                * np.exp(eta_cl + kappa_cl)
            )
            v_i = params.tv_v * ((wt / 70.0) ** params.beta_wt_v) * np.exp(eta_v)
            ka_i = params.tv_ka * np.exp(eta_ka)

            # Dosing record (EVID=1)
            rows.append({
                "STUDYID": study_id,
                "USUBJID": usubjid,
                "ID": subj_i,
                "PERIOD": per,
                "SEQUENCE": seq if crossover else "SINGLE",
                "TRT": trt,
                "NOMTIME": 0.0,
                "TIME": 0.0,
                "AMT": dose_mg,
                "EVID": 1,
                "MDV": 1,
                "CMT": 1,
                "DV": np.nan,
                "BLOQ": 0,
                "WT": round(wt, 1),
                "AGE": age,
                "SEX": sex,
                "CRCL": round(crcl, 1),
            })

            t_arr = np.array(sample_times, dtype=float)
            ipred = one_cpt_oral_conc(t_arr, dose_mg * f_bio * per_mult, cl_i, v_i, ka_i)
            eps_prop = rng.normal(0.0, params.sigma_prop, size=len(t_arr))
            eps_add = rng.normal(0.0, params.sigma_add, size=len(t_arr))
            obs = np.where(t_arr == 0.0, 0.0, np.maximum(ipred * (1.0 + eps_prop) + eps_add, 0.0))

            bloq_flags = np.where((t_arr > 0.0) & (obs < params.lloq), 1, 0)
            dv_reported = np.where(bloq_flags == 1, 0.0, np.round(obs, 3))

            # Regulatory NCA rule: pre-first-quantifiable BLQ = 0, terminal BLQ = NaN
            nca_concs = dv_reported.copy().astype(float)
            pos = np.where(nca_concs > 0)[0]
            if len(pos) > 0:
                last_p = int(pos[-1])
                for idx in range(last_p + 1, len(nca_concs)):
                    if bloq_flags[idx] == 1:
                        nca_concs[idx] = np.nan

            nca = compute_nca_linear_up_log_down(t_arr, nca_concs)
            truth_rows.append({
                "USUBJID": usubjid,
                "ID": subj_i,
                "PERIOD": per,
                "TRT": trt,
                "WT": round(wt, 1),
                "CRCL": round(crcl, 1),
                "CL_TRUE": round(float(cl_i), 4),
                "V_TRUE": round(float(v_i), 4),
                "KA_TRUE": round(float(ka_i), 4),
                **nca,
            })

            for t_nom, dv_val, bloq in zip(t_arr, dv_reported, bloq_flags):
                rows.append({
                    "STUDYID": study_id,
                    "USUBJID": usubjid,
                    "ID": subj_i,
                    "PERIOD": per,
                    "SEQUENCE": seq if crossover else "SINGLE",
                    "TRT": trt,
                    "NOMTIME": float(t_nom),
                    "TIME": float(t_nom),
                    "AMT": 0.0,
                    "EVID": 0,
                    "MDV": 1 if bloq == 1 else 0,
                    "CMT": 2,
                    "DV": float(dv_val),
                    "BLOQ": int(bloq),
                    "WT": round(wt, 1),
                    "AGE": age,
                    "SEX": sex,
                    "CRCL": round(crcl, 1),
                })

    return pd.DataFrame(rows), pd.DataFrame(truth_rows)
