"""Event-aligned synthetic antibody PK designs and calibration checks.

The designs are synthetic. Adult antibody orders of magnitude are anchored to FDA
and EMA clinical pharmacology for infliximab, adalimumab, rituximab, pembrolizumab,
lecanemab, and dupilumab. They are not product models or dosing recommendations.
The nonlinear term is a saturable clearance surrogate for target-mediated
elimination. It does not simulate receptor or antibody–target complex dynamics.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Literal

import numpy as np


@dataclass(frozen=True)
class BiologicDesign:
    route: Literal["IV", "SC"]
    infusion_duration_h: float
    interval_h: float
    dose_levels: tuple[float, ...]
    dose_basis: Literal["mg", "mg/kg"]
    rich_times_h: tuple[float, ...]
    sparse_times_h: tuple[float, ...]
    assay_lloq_ng_ml: float
    typical_cl_l_h: float
    typical_vc_l: float
    typical_vp_l: float
    typical_q_l_h: float
    ka_h_inv: float
    bioavailability: float
    km_mg_l: float
    nonlinear_low_conc_cl_fraction: float
    long_term_cl_decline: float
    cl_decline_half_time_h: float
    ada_incidence: float
    ada_cl_multiplier: float
    single_dose_only: bool = False

    def planned_dose_mg(self, arm_index: np.ndarray, weights_kg: np.ndarray) -> np.ndarray:
        """Return individual planned doses for zero-based arm allocations."""
        arm = np.asarray(arm_index)
        weights = np.asarray(weights_kg, dtype=float)
        if arm.shape != weights.shape or not np.issubdtype(arm.dtype, np.integer):
            raise ValueError("Arm index and weight must have the same shape and arms must be integers")
        if np.any((arm < 0) | (arm >= len(self.dose_levels))):
            raise ValueError("Arm index is outside the dose-level table")
        if np.any(~np.isfinite(weights) | (weights <= 0)):
            raise ValueError("Weight must be finite and positive")
        dose = np.asarray(self.dose_levels)[arm]
        return dose * weights if self.dose_basis == "mg/kg" else dose


@dataclass(frozen=True)
class BiologicPopulation:
    cl_l_h: np.ndarray
    vc_l: np.ndarray
    vp_l: np.ndarray
    q_l_h: np.ndarray
    ka_h_inv: np.ndarray
    bioavailability: np.ndarray
    km_mg_l: np.ndarray
    vmax_mg_h: np.ndarray


@dataclass(frozen=True)
class BiologicSimulation:
    concentrations_ng_ml: np.ndarray
    cumulative_auc_ng_h_ml: np.ndarray
    ada_active: np.ndarray
    systemic_input_mg: np.ndarray
    final_body_amount_mg: np.ndarray
    eliminated_mg: np.ndarray

    @property
    def mass_balance_error_mg(self) -> np.ndarray:
        return self.systemic_input_mg - self.final_body_amount_mg - self.eliminated_mg


def biologic_design(domain: str, mechanism: str, indication: str = "") -> BiologicDesign:
    """Choose an explicit synthetic route, dose set and within-interval sampling grid."""
    if domain not in {"D6", "D8"} or mechanism not in {
        "2cpt_iv_infusion", "mab_tmdd_time_varying_cl",
    }:
        raise ValueError("Unknown biologic domain or mechanism")
    design = BiologicDesign(
        route="IV",
        infusion_duration_h=1.0,
        interval_h=504.0,
        dose_levels=(120.0, 220.0, 360.0) if domain == "D6" else (160.0, 240.0, 360.0),
        dose_basis="mg",
        rich_times_h=(0., 0.5, 1., 2., 6., 24., 72., 168., 336., 504.),
        sparse_times_h=(0., 1., 24., 168., 504.),
        assay_lloq_ng_ml=50.0,
        typical_cl_l_h=0.0108,
        typical_vc_l=3.3,
        typical_vp_l=3.3,
        typical_q_l_h=0.029,
        ka_h_inv=0.0,
        bioavailability=1.0,
        km_mg_l=5.0,
        nonlinear_low_conc_cl_fraction=0.45 if mechanism == "mab_tmdd_time_varying_cl" else 0.0,
        long_term_cl_decline=0.18 if mechanism == "mab_tmdd_time_varying_cl" else 0.0,
        cl_decline_half_time_h=1008.0,
        ada_incidence=0.10 if domain == "D6" else 0.08,
        ada_cl_multiplier=1.55 if domain == "D6" else 1.35,
    )
    indication_lower = indication.casefold()
    if domain == "D8" and "alzheimer" in indication_lower:
        return replace(
            design, interval_h=336.0, dose_levels=(7.5, 11.0, 14.0), dose_basis="mg/kg",
            rich_times_h=(0., 0.5, 1., 2., 6., 24., 72., 168., 240., 336.),
            sparse_times_h=(0., 1., 24., 168., 336.),
            typical_cl_l_h=0.0150, typical_vc_l=3.2, typical_vp_l=0.8, typical_q_l_h=0.018,
            nonlinear_low_conc_cl_fraction=0.15, long_term_cl_decline=0.0,
            ada_incidence=0.06,
        )
    if domain == "D8" and "copd" in indication_lower:
        return replace(
            design, route="SC", infusion_duration_h=0.0, interval_h=336.0,
            dose_levels=(180.0, 260.0, 340.0),
            rich_times_h=(0., 24., 48., 72., 120., 168., 240., 336.),
            sparse_times_h=(0., 72., 168., 336.),
            typical_cl_l_h=0.0095, typical_vc_l=3.1, typical_vp_l=3.0, typical_q_l_h=0.026,
            ka_h_inv=0.010, bioavailability=0.65, nonlinear_low_conc_cl_fraction=0.55,
            long_term_cl_decline=0.0, ada_incidence=0.06,
        )
    if domain == "D8" and "uti" in indication_lower:
        # This is an investigational single-dose PK scenario without a licensed mAb regimen.
        return replace(
            design, interval_h=1008.0, dose_levels=(150.0, 260.0, 400.0), single_dose_only=True,
            rich_times_h=(0., 0.5, 1., 2., 6., 24., 72., 168., 336., 504., 672., 1008.),
            sparse_times_h=(0., 1., 24., 168., 504., 1008.),
            long_term_cl_decline=0.0, ada_incidence=0.0, ada_cl_multiplier=1.0,
        )
    return design


def draw_biologic_population(
    design: BiologicDesign, weights_kg: np.ndarray, rng: np.random.Generator,
    *, heterogeneous_clinical_pk: bool = False,
) -> BiologicPopulation:
    """Draw correlated disposition parameters scaled to individual body weight."""
    weights = np.asarray(weights_kg, dtype=float)
    if weights.ndim != 1 or not weights.size or np.any(~np.isfinite(weights) | (weights <= 0)):
        raise ValueError("Weights must be a nonempty vector of finite positive values")
    n = weights.size
    size = weights / 70.0
    cl_effect, vc_effect, vp_effect, q_effect, ka_effect = rng.standard_normal((5, n))
    cl = design.typical_cl_l_h * size**0.75 * np.exp(0.26 * cl_effect)
    vc = design.typical_vc_l * size * np.exp(0.17 * vc_effect)
    vp = design.typical_vp_l * size * np.exp(0.20 * (0.4 * vc_effect + np.sqrt(0.84) * vp_effect))
    q = design.typical_q_l_h * size**0.75 * np.exp(0.22 * q_effect)
    ka = design.ka_h_inv * np.exp(0.22 * ka_effect)
    availability = np.full(n, design.bioavailability)
    if heterogeneous_clinical_pk:
        cl *= rng.choice([.48, 1., 2.15], n, p=[.09, .80, .11]) * np.exp(np.clip(rng.normal(0., .23, n), -.55, .55))
        fluid_effect = np.exp(np.clip(rng.normal(0., .28, n), -.60, .60))
        vc *= fluid_effect
        vp *= fluid_effect**.5
        if design.route == "SC":
            ka *= rng.choice([.42, 1., 1.8], n, p=[.13, .77, .10])
            availability = np.clip(availability * np.exp(rng.normal(0., .24, n)), .23, .95)
    return BiologicPopulation(
        cl_l_h=cl, vc_l=vc, vp_l=vp, q_l_h=q,
        ka_h_inv=ka,
        bioavailability=availability,
        km_mg_l=np.full(n, design.km_mg_l),
        vmax_mg_h=cl * design.km_mg_l * design.nonlinear_low_conc_cl_fraction,
    )


def draw_ada_onsets(
    design: BiologicDesign, n_subjects: int, rng: np.random.Generator,
) -> np.ndarray:
    """Draw latent treatment-emergent onset times. Infinity denotes no onset."""
    develops = rng.random(n_subjects) < design.ada_incidence
    onset = rng.uniform(1.0, 4.0, n_subjects) * design.interval_h
    return np.where(develops, onset, np.inf)


def _subject_matrix(values: np.ndarray, n: int, name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 1:
        return np.broadcast_to(arr, (n, arr.size))
    if arr.ndim != 2 or arr.shape[0] != n:
        raise ValueError(f"{name} must be a common vector or one row per subject")
    return arr


def simulate_biologic(
    design: BiologicDesign,
    sample_times_h: np.ndarray,
    dose_times_h: np.ndarray,
    dose_mg: np.ndarray,
    population: BiologicPopulation,
    ada_onset_h: np.ndarray | None = None,
    *,
    max_step_h: float = 6.0,
) -> BiologicSimulation:
    """Integrate every administered dose on an absolute clock with carried PK states.

    Each clock is a common vector or N × events. Dose amounts may also be a
    scalar. Missing samples can use NaN, and an amount of zero omits a dose.
    Duplicate sample times are allowed. Concentration is continuous at infusion
    start/stop and SC injection. Observations at a new dose can thus serve as
    predose samples. Cumulative AUC is from absolute time zero.
    """
    cl, vc, vp, q, ka, f_abs, km, vmax = (
        np.asarray(getattr(population, name), dtype=float)
        for name in ("cl_l_h", "vc_l", "vp_l", "q_l_h", "ka_h_inv", "bioavailability", "km_mg_l", "vmax_mg_h")
    )
    n = cl.size
    params = (cl, vc, vp, q, ka, f_abs, km, vmax)
    if not n or any(p.shape != (n,) or np.any(~np.isfinite(p)) for p in params):
        raise ValueError("Population parameters must be matching finite subject vectors")
    if any(np.any(p <= 0) for p in (vc, vp, km)) or any(np.any(p < 0) for p in (cl, q, ka, vmax)):
        raise ValueError("Volumes and Km must be positive and rates must be nonnegative")
    if np.any((f_abs < 0) | (f_abs > 1)):
        raise ValueError("Bioavailability must lie between zero and one")
    if not np.isfinite(max_step_h) or max_step_h <= 0:
        raise ValueError("Maximum integration step must be finite and positive")
    duration = design.infusion_duration_h
    if design.route == "IV":
        if not np.isfinite(duration) or duration <= 0:
            raise ValueError("An IV infusion must have a positive duration")
    elif design.route != "SC" or duration != 0:
        raise ValueError("Use an IV infusion or an instantaneous SC injection into the depot")
    if (not 0 <= design.long_term_cl_decline < 1 or not np.isfinite(design.cl_decline_half_time_h)
            or design.cl_decline_half_time_h <= 0 or not np.isfinite(design.ada_cl_multiplier)
            or design.ada_cl_multiplier < 1):
        raise ValueError("Clearance modifiers or their time scale are invalid")

    obs = _subject_matrix(sample_times_h, n, "Sample clock")
    dose_clock = _subject_matrix(dose_times_h, n, "Dose clock")
    amt = (
        np.full(dose_clock.shape, dose_mg, dtype=float) if np.ndim(dose_mg) == 0
        else _subject_matrix(dose_mg, n, "Dose amount")
    )
    if (dose_clock.shape != amt.shape or np.any(~np.isfinite(amt) | (amt < 0))
            or np.any((~np.isfinite(dose_clock) | (dose_clock < 0)) & (amt > 0))):
        raise ValueError("Each positive dose must have a finite nonnegative time")
    if design.single_dose_only and np.any(np.count_nonzero(amt, axis=1) > 1):
        raise ValueError("This design admits only one dose per subject")
    observed = ~np.isnan(obs)
    if not observed.any() or np.any(~np.isfinite(obs[observed]) | (obs[observed] < 0)):
        raise ValueError("Include at least one observation at a finite nonnegative time")
    onset = np.full(n, np.inf) if ada_onset_h is None else np.asarray(ada_onset_h, dtype=float)
    if onset.shape != (n,) or np.any(np.isnan(onset) | (onset < 0)):
        raise ValueError("ADA onset must contain one nonnegative time or infinity per subject")
    end = float(obs[observed].max())
    selected = (amt > 0) & (dose_clock <= end)
    dose_subject, _ = np.nonzero(selected)
    starts = dose_clock[selected]
    amounts = amt[selected]
    stops = starts + duration if design.route == "IV" else np.empty(0)

    times = np.unique(np.concatenate((
        [0.0], obs[observed], starts, stops[stops <= end], onset[onset <= end],
    )))
    # Precompute ranges of matching observations/doses/ADA events on the clock.
    raw_obs = obs.ravel()
    obs_order = np.argsort(raw_obs)
    obs_bounds = np.searchsorted(raw_obs[obs_order], times)
    obs_ends = np.searchsorted(raw_obs[obs_order], times, side="right")
    dose_order = np.argsort(starts)
    start_bounds = np.searchsorted(starts[dose_order], times)
    start_ends = np.searchsorted(starts[dose_order], times, side="right")
    if design.route == "IV":
        stop_bounds = np.searchsorted(stops[dose_order], times)
        stop_ends = np.searchsorted(stops[dose_order], times, side="right")
    onset_order = np.argsort(onset)
    onset_bounds = np.searchsorted(onset[onset_order], times)
    onset_ends = np.searchsorted(onset[onset_order], times, side="right")

    # Rows are depot, central, peripheral, eliminated mass (mg), and AUC (mg·h/L).
    state = np.zeros((5, n))
    out = np.full(obs.size, np.nan)
    auc = np.full(obs.size, np.nan)
    input_rate = np.zeros(n)
    ada_multiplier = np.ones(n)
    k12, k21 = q / vc, q / vp
    max_rate = float(np.max(np.maximum.reduce((
        ka, k21, k12 + (cl * design.ada_cl_multiplier + vmax / km) / vc,
    ))))
    step_limit = min(max_step_h, 0.45 / max_rate) if max_rate > 0 else max_step_h
    first_dose = np.min(np.where(amt > 0, dose_clock, np.inf), axis=1, initial=np.inf)
    decline = design.long_term_cl_decline
    decline_rate = np.log(2.0) / design.cl_decline_half_time_h

    def derivative(t: float, y: np.ndarray) -> np.ndarray:
        depot, central, peripheral, _, _ = y
        conc = central / vc
        absorption = ka * depot
        distribution = k12 * central - k21 * peripheral
        elapsed = np.maximum(0.0, t - first_dose)
        cl_t = cl * (1.0 + decline * np.expm1(-decline_rate * elapsed)) * ada_multiplier
        eliminated = cl_t * conc + vmax * conc / (km + conc)
        return np.array((
            -absorption, input_rate + absorption - distribution - eliminated,
            distribution, eliminated, conc,
        ))

    last = 0.0
    for j, now in enumerate(times):
        if now > last:
            steps = int(np.ceil((now - last) / step_limit))
            step = (now - last) / steps
            for index in range(steps):
                t = last + index * step
                slope1 = derivative(t, state)
                slope2 = derivative(t + step / 2, state + step * slope1 / 2)
                slope3 = derivative(t + step / 2, state + step * slope2 / 2)
                slope4 = derivative(t + step, state + step * slope3)
                state += step * (slope1 + 2 * slope2 + 2 * slope3 + slope4) / 6
        indices = obs_order[obs_bounds[j]:obs_ends[j]]
        subjects = indices // obs.shape[1]
        out[indices] = state[1, subjects] / vc[subjects] * 1000
        auc[indices] = state[4, subjects] * 1000

        newly_positive = onset_order[onset_bounds[j]:onset_ends[j]]
        ada_multiplier[newly_positive] = design.ada_cl_multiplier
        added = dose_order[start_bounds[j]:start_ends[j]]
        if design.route == "IV":
            ended = dose_order[stop_bounds[j]:stop_ends[j]]
            np.add.at(input_rate, dose_subject[ended], -amounts[ended] / duration)
            np.add.at(input_rate, dose_subject[added], amounts[added] / duration)
        else:
            np.add.at(state[0], dose_subject[added], amounts[added] * f_abs[dose_subject[added]])
        last = float(now)

    systemic = (
        amounts * np.clip((end - starts) / duration, 0.0, 1.0) if design.route == "IV"
        else amounts * f_abs[dose_subject]
    )
    return BiologicSimulation(
        concentrations_ng_ml=out.reshape(obs.shape),
        cumulative_auc_ng_h_ml=auc.reshape(obs.shape),
        ada_active=observed & (obs >= onset[:, None]),
        systemic_input_mg=np.bincount(dose_subject, weights=systemic, minlength=n),
        final_body_amount_mg=state[:3].sum(axis=0),
        eliminated_mg=state[3].copy(),
    )


def typical_plausibility_bands(
    route: Literal["IV", "SC"],
) -> dict[str, tuple[float, float]]:
    """Return broad comparison bands for typical adult synthetic antibody scenarios.

    These are order-of-magnitude envelopes for cohort centers, never inclusion
    rules for individuals. Use first-dose Cmax and AUCinf at comparable doses.
    The half-life band refers to the observed terminal interval, so it is only
    interpretable with long, adequate and quantifiable disposition samples.
    """
    common = {"linear_cl_l_h": (0.005, 0.025), "terminal_half_life_h": (120.0, 840.0)}
    if route == "IV":
        return common | {"peak_ug_ml_per_mg": (0.18, 0.55), "aucinf_ug_h_ml_per_mg": (45.0, 165.0)}
    if route == "SC":
        return common | {
            "peak_ug_ml_per_mg": (0.045, 0.20), "aucinf_ug_h_ml_per_mg": (25.0, 120.0),
            "typical_peak_time_h": (72.0, 240.0),
        }
    raise ValueError("Route must be IV or SC")
