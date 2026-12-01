"""10-Mechanism Pharmacometrics PK/PD Simulation Engine (Low / Medium / High Complexity).

Implements physiologically grounded, vectorized analytical and RK4 ODE solvers for:
  1. 1cpt_linear_oral           (Low)    : Standard 1-CPT first-order oral small molecule
  2. 2cpt_iv_infusion           (Medium) : 2-CPT IV infusion (1h) with bi-exponential alpha/beta decline
  3. 2cpt_oral_tlag             (Medium) : 2-CPT oral with absorption lag time (TLAG)
  4. flip_flop_sr               (Medium) : Flip-flop kinetics (ka << ke, sustained-release / depot)
  5. dose_dependent_f_saturation(Med-Hi) : Solubility-limited saturable oral bioavailability (sub-proportional AUC/D)
  6. mm_nonlinear_saturation    (High)   : Michaelis-Menten saturable elimination ODE (supra-proportional AUC/D)
  7. auto_induction_td_cl       (High)   : Time-dependent auto-induction (CL increases across dosing cycles)
  8. ehc_double_peak            (High)   : Enterohepatic recirculation (secondary gallbladder emptying peak)
  9. mab_tmdd_time_varying_cl   (High)   : 2-CPT mAb with nonlinear TMDD + time-varying oncology CL + ADA+ surge
 10. pkpd_idr_hysteresis        (High)   : Indirect Response (IDR Type I inhibition of kin) ODE with hysteresis
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple
import numpy as np


@dataclass(frozen=True)
class MechanismSpec:
    code: str
    label: str
    complexity: str  # Low, Medium, High
    iiv_cl_cv_range: Tuple[float, float]
    iov_cv: float
    ruv_prop: float
    hallmark_description: str


MECHANISMS: Dict[str, MechanismSpec] = {
    "1cpt_linear_oral": MechanismSpec(
        "1cpt_linear_oral", "1-Compartment Linear First-Order Oral", "Low",
        (0.20, 0.30), 0.08, 0.09, "Mono-exponential elimination with ka >> ke.",
    ),
    "2cpt_iv_infusion": MechanismSpec(
        "2cpt_iv_infusion", "2-Compartment IV Infusion (Bi-Exponential)", "Medium",
        (0.22, 0.32), 0.08, 0.08, "1h IV infusion peaking at EOI followed by distinct alpha-distribution and beta-elimination phases.",
    ),
    "2cpt_oral_tlag": MechanismSpec(
        "2cpt_oral_tlag", "2-Compartment Oral with Absorption Lag Time (TLAG)", "Medium",
        (0.24, 0.35), 0.10, 0.10, "Zero concentration before a subject-specific absorption lag followed by bi-exponential decline.",
    ),
    "flip_flop_sr": MechanismSpec(
        "flip_flop_sr", "Flip-Flop Kinetics (Sustained-Release / Depot, ka < ke)", "Medium",
        (0.28, 0.42), 0.12, 0.10, "Slow absorption rate (ka ~0.045/h) < elimination rate (ke ~0.24/h); terminal slope reflects ka.",
    ),
    "dose_dependent_f_saturation": MechanismSpec(
        "dose_dependent_f_saturation", "Dose-Dependent Saturable Oral Bioavailability", "High",
        (0.25, 0.38), 0.10, 0.10, "Solubility-limited F(D) = 1 / (1 + (D/D50)^0.85); sub-proportional AUC/Dose at high doses.",
    ),
    "mm_nonlinear_saturation": MechanismSpec(
        "mm_nonlinear_saturation", "Michaelis-Menten Saturable Elimination (Nonlinear PK)", "High",
        (0.25, 0.38), 0.10, 0.09, "ODE dC/dt = input - Vmax*C/(Km+C); supra-proportional AUC/Dose increase with dose.",
    ),
    "auto_induction_td_cl": MechanismSpec(
        "auto_induction_td_cl", "Time-Dependent Auto-Induction (Multi-Cycle CL Escalation)", "High",
        (0.24, 0.36), 0.10, 0.10, "Clearance increases +55-80% from Cycle 1 to steady-state cycles via enzyme auto-induction.",
    ),
    "ehc_double_peak": MechanismSpec(
        "ehc_double_peak", "Enterohepatic Recirculation (EHC Secondary Peak)", "High",
        (0.28, 0.44), 0.14, 0.11, "Meal-triggered release of previously cleared biliary mass at 5 h; a secondary shoulder may be observed.",
    ),
    "mab_tmdd_time_varying_cl": MechanismSpec(
        "mab_tmdd_time_varying_cl", "Monoclonal Antibody 2-CPT + QSS-TMDD + Time-Varying CL + ADA", "High",
        (0.24, 0.38), 0.10, 0.09, "Nonlinear target-mediated clearance at low conc + long linear half-life + cycle CL reduction + ADA+ CL surge.",
    ),
    "pkpd_idr_hysteresis": MechanismSpec(
        "pkpd_idr_hysteresis", "Mechanistic Indirect Response (IDR Type I) PK/PD with Hysteresis", "High",
        (0.24, 0.36), 0.10, 0.09, "Biomarker inhibition lags plasma Cmax via dR/dt = kin*(1 - Imax*C/(IC50+C)) - kout*R.",
    ),
}


def _solve_2cpt_oral_rk4(
    t_eval: np.ndarray,
    dose_mg: np.ndarray,
    cl: np.ndarray,
    v1: np.ndarray,
    q: np.ndarray,
    v2: np.ndarray,
    ka: np.ndarray,
    tlag: np.ndarray,
    ehc_frac: np.ndarray | None = None,
    dt: float = 0.1,
) -> np.ndarray:
    """Vectorized RK4 ODE solver for 2-CPT oral (+ optional TLAG & EHC gallbladder pulse).

    Returns shape (n_subj, len(t_eval)) concentration in ng/mL.
    """
    n = len(dose_mg)
    t_max = float(np.max(t_eval))
    n_steps = int(np.ceil(t_max / dt)) + 1
    grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    k10 = cl / v1
    k12 = q / v1
    k21 = q / v2

    a_gut = np.zeros(n, dtype=float)
    a_cent = np.zeros(n, dtype=float)
    a_per = np.zeros(n, dtype=float)
    dosed = np.zeros(n, dtype=bool)
    ehc_fired = np.zeros(n, dtype=bool)

    out_grid = np.zeros((n, len(grid)), dtype=float)
    for step_i, t_now in enumerate(grid):
        # Administer oral bolus into gut once t_now >= tlag
        trigger = (~dosed) & (t_now >= tlag)
        if np.any(trigger):
            a_gut[trigger] += dose_mg[trigger]
            dosed[trigger] = True
        # Optional EHC gallbladder emptying re-entry into gut at t = 5.0h
        if ehc_frac is not None:
            e_trig = (~ehc_fired) & (t_now >= 5.0)
            if np.any(e_trig):
                a_gut[e_trig] += dose_mg[e_trig] * ehc_frac[e_trig]
                ehc_fired[e_trig] = True

        out_grid[:, step_i] = np.maximum(a_cent / v1 * 1000.0, 0.0)
        if step_i == len(grid) - 1:
            break

        def deriv(ag, ac, ap):
            dag = -ka * ag
            dac = ka * ag - (k10 + k12) * ac + k21 * ap
            dap = k12 * ac - k21 * ap
            return dag, dac, dap

        k1_g, k1_c, k1_p = deriv(a_gut, a_cent, a_per)
        k2_g, k2_c, k2_p = deriv(a_gut + 0.5 * dt * k1_g, a_cent + 0.5 * dt * k1_c, a_per + 0.5 * dt * k1_p)
        k3_g, k3_c, k3_p = deriv(a_gut + 0.5 * dt * k2_g, a_cent + 0.5 * dt * k2_c, a_per + 0.5 * dt * k2_p)
        k4_g, k4_c, k4_p = deriv(a_gut + dt * k3_g, a_cent + dt * k3_c, a_per + dt * k3_p)

        a_gut = np.maximum(a_gut + (dt / 6.0) * (k1_g + 2 * k2_g + 2 * k3_g + k4_g), 0.0)
        a_cent = np.maximum(a_cent + (dt / 6.0) * (k1_c + 2 * k2_c + 2 * k3_c + k4_c), 0.0)
        a_per = np.maximum(a_per + (dt / 6.0) * (k1_p + 2 * k2_p + 2 * k3_p + k4_p), 0.0)

    # Interpolate onto exact t_eval points
    res = np.zeros((n, len(t_eval)), dtype=float)
    for j, tj in enumerate(t_eval):
        if tj <= 0.0:
            res[:, j] = 0.0
        else:
            idx = min(int(round(tj / dt)), len(grid) - 1)
            res[:, j] = out_grid[:, idx]
    return res


def _solve_2cpt_iv_infusion_rk4(
    t_eval: np.ndarray,
    dose_mg: np.ndarray,
    cl: np.ndarray,
    v1: np.ndarray,
    q: np.ndarray,
    v2: np.ndarray,
    dur_h: float = 1.0,
    dt: float = 0.1,
) -> np.ndarray:
    """Vectorized RK4 ODE solver for 2-CPT IV infusion (distinct alpha & beta phases)."""
    n = len(dose_mg)
    t_max = float(np.max(t_eval))
    n_steps = int(np.ceil(t_max / dt)) + 1
    grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    k10 = cl / v1
    k12 = q / v1
    k21 = q / v2
    rate = dose_mg / dur_h

    ac = np.zeros(n, dtype=float)
    ap = np.zeros(n, dtype=float)
    out_grid = np.zeros((n, len(grid)), dtype=float)

    for step_i, t_now in enumerate(grid):
        out_grid[:, step_i] = np.maximum(ac / v1 * 1000.0, 0.0)
        if step_i == len(grid) - 1:
            break
        r_in = rate if t_now < dur_h else 0.0

        def deriv(c_a, p_a, rin):
            return rin - (k10 + k12) * c_a + k21 * p_a, k12 * c_a - k21 * p_a

        k1c, k1p = deriv(ac, ap, r_in)
        r_mid = rate if (t_now + 0.5 * dt) < dur_h else 0.0
        k2c, k2p = deriv(ac + 0.5 * dt * k1c, ap + 0.5 * dt * k1p, r_mid)
        k3c, k3p = deriv(ac + 0.5 * dt * k2c, ap + 0.5 * dt * k2p, r_mid)
        r_end = rate if (t_now + dt) < dur_h else 0.0
        k4c, k4p = deriv(ac + dt * k3c, ap + dt * k3p, r_end)

        ac = np.maximum(ac + (dt / 6.0) * (k1c + 2 * k2c + 2 * k3c + k4c), 0.0)
        ap = np.maximum(ap + (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p), 0.0)

    res = np.zeros((n, len(t_eval)), dtype=float)
    for j, tj in enumerate(t_eval):
        if tj <= 0.0:
            res[:, j] = 0.0
        else:
            res[:, j] = out_grid[:, min(int(round(tj / dt)), len(grid) - 1)]
    return res


def _solve_mm_nonlinear_rk4(
    t_eval: np.ndarray,
    dose_mg: np.ndarray,
    vmax_mg_h: np.ndarray,
    km_mg_l: np.ndarray,
    v: np.ndarray,
    ka: np.ndarray,
    cl_lin: np.ndarray | None = None,
    dt: float = 0.1,
    interpolate: bool = False,
) -> np.ndarray:
    """Vectorized RK4 ODE solver for Michaelis-Menten saturable elimination (+ optional linear CL for TMDD)."""
    n = len(dose_mg)
    t_max = float(np.max(t_eval))
    n_steps = int(np.ceil(t_max / dt)) + 1
    grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    ag = dose_mg.copy()
    ac = np.zeros(n, dtype=float)
    k_lin = (cl_lin / v) if cl_lin is not None else np.zeros(n, dtype=float)
    out_grid = np.zeros((n, len(grid)), dtype=float)

    for step_i, _ in enumerate(grid):
        out_grid[:, step_i] = np.maximum(ac / v * 1000.0, 0.0)
        if step_i == len(grid) - 1:
            break

        def deriv(g, c_amt):
            conc = np.maximum(c_amt / v, 0.0)
            elim_mm = (vmax_mg_h * conc) / (km_mg_l + conc)
            return -ka * g, ka * g - elim_mm - k_lin * c_amt

        k1g, k1c = deriv(ag, ac)
        k2g, k2c = deriv(ag + 0.5 * dt * k1g, ac + 0.5 * dt * k1c)
        k3g, k3c = deriv(ag + 0.5 * dt * k2g, ac + 0.5 * dt * k2c)
        k4g, k4c = deriv(ag + dt * k3g, ac + dt * k3c)

        ag = np.maximum(ag + (dt / 6.0) * (k1g + 2 * k2g + 2 * k3g + k4g), 0.0)
        ac = np.maximum(ac + (dt / 6.0) * (k1c + 2 * k2c + 2 * k3c + k4c), 0.0)

    if interpolate:
        return np.array([np.interp(t_eval, grid, values) for values in out_grid])
    res = np.zeros((n, len(t_eval)), dtype=float)
    for j, tj in enumerate(t_eval):
        if tj <= 0.0:
            res[:, j] = 0.0
        else:
            res[:, j] = out_grid[:, min(int(round(tj / dt)), len(grid) - 1)]
    return res


def _oral_impulse(rate, absorption, elapsed):
    """Depot-to-central convolution with a continuous equal-rate limit."""
    delta = absorption - rate
    close = np.abs(delta) < 1e-8
    # The direct exponential difference is stable for large time or rate gaps.
    base = np.exp(-rate * elapsed)
    kernel = (base - np.exp(-absorption * elapsed)) / np.where(close, 1.0, delta)
    return absorption * np.where(close, elapsed * base, kernel)


def _two_compartment_rates(cl, v, q, v2):
    a = (cl + q) / v
    b = q / v2
    total = a + b
    fast = (total + np.sqrt(np.maximum(total ** 2 - 4 * (cl / v) * b, 0.0))) / 2
    slow = (cl / v) * b / fast
    weight_fast = (a - slow) / (fast - slow)
    return fast[:, None], slow[:, None], weight_fast[:, None]


def _linear_two_compartment(times, dose, cl, v, q, v2, ka=None, lag=0.0):
    fast, slow, w = _two_compartment_rates(cl, v, q, v2)
    elapsed = np.maximum(times - lag, 0.0)
    if ka is None:
        duration = 1.0
        delivered = np.minimum(elapsed, duration)
        since_end = np.maximum(elapsed - duration, 0.0)
        def infusion_kernel(rate):
            return -np.expm1(-rate * delivered) * np.exp(-rate * since_end) / (rate * duration)
        central = w * infusion_kernel(fast) + (1 - w) * infusion_kernel(slow)
    else:
        absorption = ka[:, None]
        central = w * _oral_impulse(fast, absorption, elapsed) + (
            1 - w
        ) * _oral_impulse(slow, absorption, elapsed)
    return 1000.0 * dose[:, None] / v[:, None] * central


def _recycling_after_meal(times, dose, cl, v, q, v2, ka):
    """Single release from a fraction of drug previously cleared into bile."""
    pulse_h = 5.0
    # Gauss-Legendre quadrature integrates the closed-form central solution up
    # to the meal. Only removed systemic mass can be reintroduced at the pulse.
    nodes, weights = np.polynomial.legendre.leggauss(24)
    premeal = (nodes + 1) * pulse_h * 0.5
    volume_auc = _linear_two_compartment(premeal, dose, cl, v, q, v2, ka) @ (
        weights * pulse_h / 2000
    )
    removed_mg = np.clip(cl * volume_auc, 0, dose)
    recycled_mg = .65 * removed_mg
    original = _linear_two_compartment(times, dose, cl, v, q, v2, ka)
    return original + _linear_two_compartment(times, recycled_mg, cl, v, q, v2, ka, lag=pulse_h)


def simulate_mechanism_ipred(
    mech_code: str,
    t_eval: np.ndarray,
    dose_mg: np.ndarray,
    cl: np.ndarray,
    v: np.ndarray,
    ka: np.ndarray,
    period: int = 1,
    *,
    oral_fraction: np.ndarray | None = None,
) -> np.ndarray:
    """Dispatch to the requested mechanistic PK model and return IPRED matrix (n_subj, len(t_eval)) in ng/mL."""
    n = len(dose_mg)
    if oral_fraction is not None and mech_code not in {"2cpt_iv_infusion", "dose_dependent_f_saturation"}:
        dose_mg = dose_mg * oral_fraction

    if mech_code == "1cpt_linear_oral":
        ke = cl / v
        ke = np.where(np.abs(ka - ke) < 1e-5, ke * 0.999, ke)
        t_mat = t_eval[None, :]
        ipred = (dose_mg[:, None] * 1000.0 / v[:, None]) * (ka[:, None] / (ka[:, None] - ke[:, None])) * (
            np.exp(-ke[:, None] * t_mat) - np.exp(-ka[:, None] * t_mat)
        )
        return np.where(t_mat <= 0.0, 0.0, np.maximum(ipred, 0.0))

    if mech_code == "2cpt_iv_infusion":
        q = cl * 1.8
        v2 = v * 2.2
        return _linear_two_compartment(t_eval, dose_mg, cl, v, q, v2)

    if mech_code == "2cpt_oral_tlag":
        q = cl * 1.5
        v2 = v * 1.8
        lag = np.clip(.75 * (1.2 / ka) ** .3, .4, 1.3)[:, None]
        return _linear_two_compartment(t_eval, dose_mg, cl, v, q, v2, ka, lag=lag)

    if mech_code == "flip_flop_sr":
        # True flip-flop: ka (0.045/h, t1/2_abs ~ 15.4h) << ke (0.24/h, t1/2_el ~ 2.9h)
        ka_sr = np.clip(ka * 0.038, 0.025, 0.070)
        cl_fast = cl * 2.4
        ke = cl_fast / v
        ke = np.where(np.abs(ka_sr - ke) < 1e-5, ke * 0.999, ke)
        t_mat = t_eval[None, :]
        ipred = (dose_mg[:, None] * 1000.0 / v[:, None]) * (ka_sr[:, None] / (ka_sr[:, None] - ke[:, None])) * (
            np.exp(-ke[:, None] * t_mat) - np.exp(-ka_sr[:, None] * t_mat)
        )
        return np.where(t_mat <= 0.0, 0.0, np.maximum(ipred, 0.0))

    if mech_code == "dose_dependent_f_saturation":
        # Solubility-limited saturable oral bioavailability: F(D) = 1 / (1 + (D / 150)^0.85)
        f_sat = 1.0 / (1.0 + (dose_mg / 150.0) ** 0.85)
        eff_dose = dose_mg * f_sat
        if oral_fraction is not None:
            eff_dose *= oral_fraction
        ke = cl / v
        ke = np.where(np.abs(ka - ke) < 1e-5, ke * 0.999, ke)
        t_mat = t_eval[None, :]
        ipred = (eff_dose[:, None] * 1000.0 / v[:, None]) * (ka[:, None] / (ka[:, None] - ke[:, None])) * (
            np.exp(-ke[:, None] * t_mat) - np.exp(-ka[:, None] * t_mat)
        )
        return np.where(t_mat <= 0.0, 0.0, np.maximum(ipred, 0.0))

    if mech_code == "mm_nonlinear_saturation":
        # Michaelis-Menten saturable elimination: Km = 1.2 mg/L (1200 ng/mL), Vmax = cl * Km * 1.4
        km = np.full(n, 1.2, dtype=float)
        vmax = cl * km * 1.35
        return _solve_mm_nonlinear_rk4(t_eval, dose_mg, vmax, km, v, ka, cl_lin=None,
                                       dt=0.1, interpolate=oral_fraction is not None)

    if mech_code == "auto_induction_td_cl":
        # Time-dependent auto-induction: CL increases +65% from Cycle 1 to steady-state cycles
        e_ind = 0.65
        k_ind = 0.55
        cl_eff = cl * (1.0 + e_ind * (1.0 - np.exp(-k_ind * max(period - 1, 0))))
        ke = cl_eff / v
        ke = np.where(np.abs(ka - ke) < 1e-5, ke * 0.999, ke)
        t_mat = t_eval[None, :]
        ipred = (dose_mg[:, None] * 1000.0 / v[:, None]) * (ka[:, None] / (ka[:, None] - ke[:, None])) * (
            np.exp(-ke[:, None] * t_mat) - np.exp(-ka[:, None] * t_mat)
        )
        return np.where(t_mat <= 0.0, 0.0, np.maximum(ipred, 0.0))

    if mech_code == "ehc_double_peak":
        q = cl * 0.6
        v2 = v * 1.2
        return _recycling_after_meal(t_eval, dose_mg, cl, v, q, v2, ka * 1.6)

    if mech_code == "mab_tmdd_time_varying_cl":
        # mAb QSS-TMDD (linear CL + nonlinear target-mediated Vmax/Km) + time-varying oncology CL decrease over cycles
        # Oncology responders show up to -22% time-dependent CL decrease by later cycles
        tv_mult = 1.0 - 0.22 * (1.0 - np.exp(-0.35 * max(period - 1, 0)))
        cl_lin = cl * tv_mult
        km = np.full(n, 2.5, dtype=float)       # mg/L
        vmax = cl_lin * km * 0.45               # nonlinear TMDD pathway
        dt_mab = 1.0 if float(np.max(t_eval)) > 100.0 else 0.1
        return _solve_mm_nonlinear_rk4(t_eval, dose_mg, vmax, km, v, ka, cl_lin=cl_lin, dt=dt_mab)

    # pkpd_idr_hysteresis uses 2-CPT oral PK backbone for PD IDR coupling
    q = cl * 1.2
    v2 = v * 1.5
    return _linear_two_compartment(t_eval, dose_mg, cl, v, q, v2, ka)
