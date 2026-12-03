"""Fit and independently verify a synthetic single-dose IV PopPK pilot."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.optimize import brentq, minimize
from scipy.special import logsumexp, ndtr, roots_hermitenorm, roots_legendre

SEED = 233041
TIMES_H = (0.25, 1., 2., 4., 8., 12.)
OBSERVATIONS = ("subject_id", "dose_mg", "time_h", "concentration_mg_l")
LOG_SQRT_2PI = 0.5 * np.log(2 * np.pi)
LIKELIHOOD_NODES = 1024
PREDICTION_NODES = 256


@dataclass(frozen=True)
class Parameters:
    typical_cl_l_h: float
    volume_l: float
    omega_cl_log_sd: float
    residual_log_sd: float

    def __post_init__(self):
        values = (self.typical_cl_l_h, self.volume_l, self.omega_cl_log_sd, self.residual_log_sd)
        if not np.isfinite(values).all() or min(values) < 0 or min(self.volume_l, self.residual_log_sd) <= 0:
            raise ValueError("Use finite nonnegative parameters and positive volume and residual variability")
        if self.typical_cl_l_h == 0. and self.omega_cl_log_sd > 0.:
            raise ValueError("Log clearance variability requires positive typical clearance")


SIMULATION_TRUTH = Parameters(4., 24., .33, .15)
FIT_BOUNDS = ((.6, 15.), (12., 60.), (.08, .8), (.07, .6))
FIT_STARTS = (Parameters(3., 30., .25, .20), Parameters(6., 20., .45, .32),
              Parameters(2., 40., .15, .35))
LOG_BOUNDS = np.log(FIT_BOUNDS)


@dataclass(frozen=True)
class PilotStudy:
    seed: int
    longitudinal: pd.DataFrame
    time_zero_only: pd.DataFrame


def generate_study(seed=SEED, n_train=96, n_holdout=24):
    """Generate two observation schedules with an identical patient split."""
    if n_train < 2 or n_holdout < 1:
        raise ValueError("Use at least two training patients and one holdout patient")
    n = n_train + n_holdout
    design_rng, effects_rng, residual_rng = map(np.random.default_rng, np.random.SeedSequence(seed).spawn(3))
    ids = np.array([f"PK-{i + 1:04}" for i in range(n)])
    dose = design_rng.choice([80., 100., 120.], n)
    partition = np.full(n, "train", dtype="<U7")
    partition[design_rng.permutation(n)[:n_holdout]] = "holdout"
    clearance = SIMULATION_TRUTH.typical_cl_l_h * np.exp(
        effects_rng.normal(0, SIMULATION_TRUTH.omega_cl_log_sd, n)
    )
    time = np.array((0., *TIMES_H))
    volume = SIMULATION_TRUTH.volume_l
    log_conc = (
        np.log(dose[:, None] / volume)
        - clearance[:, None] / volume * time
        + residual_rng.normal(0, SIMULATION_TRUTH.residual_log_sd, (n, len(time)))
    )
    frame = pd.DataFrame({
        "subject_id": np.repeat(ids, len(time)), "dose_mg": np.repeat(dose, len(time)),
        "time_h": np.tile(time, n), "concentration_mg_l": np.exp(log_conc).ravel(),
        "partition": np.repeat(partition, len(time)),
    })
    return PilotStudy(
        seed,
        frame.loc[frame.time_h.gt(0)].reset_index(drop=True),
        frame.loc[frame.time_h.eq(0)].reset_index(drop=True),
    )


@dataclass(frozen=True)
class _Profiles:
    ids: pd.Index
    times: np.ndarray
    log_conc_over_dose: np.ndarray
    observed: np.ndarray


def _profiles(data):
    frame = data[list(OBSERVATIONS)]
    numeric = frame.iloc[:, 1:].to_numpy(dtype=float)
    if frame.empty or frame.subject_id.isna().any() or not np.isfinite(numeric).all():
        raise ValueError("Each observation needs an ID and finite dose, time and concentration")
    dose, time, concentration = numeric.T
    if (dose <= 0).any() or (concentration <= 0).any() or (time < 0).any():
        raise ValueError("Dose and concentration must be positive and elapsed time must be nonnegative")
    groups = frame.groupby("subject_id", sort=False, observed=True)
    if groups.dose_mg.nunique().gt(1).any() or frame.duplicated(["subject_id", "time_h"]).any():
        raise ValueError("Each patient must have one dose and unique elapsed observation times")
    counts = groups.size()
    shape = (len(counts), counts.max())
    slots = (groups.ngroup(), groups.cumcount())
    times, log_conc_over_dose = np.zeros(shape), np.zeros(shape)
    observed = np.zeros(shape, dtype=bool)
    times[slots] = time
    log_conc_over_dose[slots] = np.log(concentration) - np.log(dose)
    observed[slots] = True
    return _Profiles(counts.index, times, log_conc_over_dose, observed)


class _MarginalLikelihood:
    """Integrate over log elimination rate with fixed Gauss–Legendre nodes."""

    def __init__(self, profiles):
        nodes, weights = roots_legendre(LIKELIHOOD_NODES)
        # Integrate log(CL/V) over [-10, 2]. The fitting range and an
        # independent integral are used to check this numerical approximation.
        self.log_rate = 6. * nodes - 4.
        self.rate = np.exp(self.log_rate)
        self.log_weights = np.log(6. * weights)
        t, y, observed = profiles.times, profiles.log_conc_over_dose, profiles.observed
        self.n = observed.sum(axis=1, keepdims=True)
        self.sy = y.sum(axis=1, keepdims=True)
        self.st = t.sum(axis=1, keepdims=True)
        self.syy = np.square(y).sum(axis=1, keepdims=True)
        self.syt = (y * t).sum(axis=1, keepdims=True)
        self.stt = np.square(t).sum(axis=1, keepdims=True)

    def evaluate(self, theta, derivative=False):
        log_cl, log_vol, log_omega, log_sigma = theta
        omega, sigma = np.exp([log_omega, log_sigma])
        z = (self.log_rate - (log_cl - log_vol)) / omega
        intercept = self.syy + log_vol * (2. * self.sy + log_vol * self.n)
        slope = self.syt + log_vol * self.st
        squared_residual = intercept + self.rate * (2. * slope + self.rate * self.stt)
        log_joint = (
            -.5 * (squared_residual / sigma**2 + z**2)
            - self.n * (LOG_SQRT_2PI + log_sigma) - (LOG_SQRT_2PI + log_omega)
            + self.log_weights
        )
        by_patient = logsumexp(log_joint, axis=1, keepdims=True)
        if not derivative:
            return by_patient.ravel()
        weights = np.exp(log_joint - by_patient)
        clearance_score = z / omega
        volume_score = (
            -clearance_score - (self.sy + self.n * log_vol + self.st * self.rate) / sigma**2
        )
        return -float(by_patient.sum()), -np.array([
            (weights * clearance_score).sum(),
            (weights * volume_score).sum(),
            (weights * (z**2 - 1.)).sum(),
            (weights * (squared_residual / sigma**2 - self.n)).sum(),
        ])


def _theta(parameters):
    return np.log(tuple(asdict(parameters).values()))


def _independent_integral(profiles, theta):
    # A separate, adaptive integral over a standard-normal patient effect.
    # Compute every observation's direct residual before summing by patient.
    log_cl, log_vol, log_omega, log_sigma = theta
    omega, sigma = np.exp([log_omega, log_sigma])

    def log_integrand(z):
        rate = np.exp(log_cl - log_vol + omega * z)
        residual = (profiles.log_conc_over_dose + log_vol + rate * profiles.times) / sigma
        conditional = np.where(
            profiles.observed, -.5 * residual**2 - log_sigma - LOG_SQRT_2PI, 0.
        )
        return conditional.sum(axis=1) - .5 * z**2 - LOG_SQRT_2PI

    # Rescale by patient so a low density for one patient remains visible to
    # the vector integrator's error criterion.
    anchors = np.max([log_integrand(z) for z in np.linspace(-10., 10., 41)], axis=0)
    integrals, _, status = quad_vec(
        lambda z: np.exp(log_integrand(z) - anchors), -12., 12., norm="max",
        points=[-6., -3., 0., 3., 6.], epsabs=5e-10, epsrel=1e-9, full_output=True,
    )
    if not status.success or not (integrals > 0).all():
        raise RuntimeError("Independent integration failed")
    return np.log(integrals) + anchors


def subject_log_likelihood(data, parameters, *, independent=False):
    """Return marginal log densities on the log-concentration scale by patient."""
    profiles = _profiles(data)
    if parameters.omega_cl_log_sd == 0.:
        rate = parameters.typical_cl_l_h / parameters.volume_l
        sigma = parameters.residual_log_sd
        z = (profiles.log_conc_over_dose + np.log(parameters.volume_l) + profiles.times * rate) / sigma
        log_density = np.where(profiles.observed, -.5 * z**2 - np.log(sigma) - LOG_SQRT_2PI, 0.).sum(axis=1)
    else:
        theta = _theta(parameters)
        log_density = (
            _independent_integral(profiles, theta) if independent
            else _MarginalLikelihood(profiles).evaluate(theta)
        )
    return pd.Series(log_density, index=profiles.ids, name="log_likelihood")


def _fixed_parameters(profiles):
    selected = profiles.observed
    log_y = profiles.log_conc_over_dose[selected]
    time = profiles.times[selected]
    if np.ptp(time) == 0:
        intercept, rate = log_y.mean(), 0.
    else:
        intercept, slope = np.linalg.lstsq(
            np.column_stack((np.ones(len(time)), time)), log_y, rcond=None
        )[0]
        rate = max(0., -slope)
        intercept = np.mean(log_y + rate * time)
    volume = np.exp(-intercept)
    sigma = np.sqrt(np.mean(np.square(log_y - intercept + rate * time)))
    if sigma <= 0:
        raise ValueError("The fixed model requires nonzero residual variance")
    return Parameters(float(rate * volume), float(volume), 0., float(sigma))


def fit_poppk(data):
    """Estimate typical CL, V, interpatient CL log SD, and residual log SD."""
    profiles = _profiles(data)
    if not profiles.times.any():
        fixed = _fixed_parameters(profiles)
        return {
            "status": "ELIMINATION_NOT_IDENTIFIABLE",
            "estimates": dict(asdict(fixed), typical_cl_l_h=None, omega_cl_log_sd=None),
            "reason": (
                "At elapsed time zero the predicted concentration is dose divided by volume "
                "for every clearance value and every interpatient clearance variance."
            ),
        }

    likelihood = _MarginalLikelihood(profiles)
    objective = lambda theta: likelihood.evaluate(theta, derivative=True)
    attempts = [
        minimize(objective, _theta(start), jac=True, bounds=LOG_BOUNDS, method="L-BFGS-B",
                 options={"ftol": 1e-12, "gtol": 1e-6, "maxls": 50})
        for start in FIT_STARTS
    ]
    converged = [result for result in attempts if result.success]
    if not converged:
        return {"status": "OPTIMIZATION_FAILED", "estimates": None}
    optimum = min(converged, key=lambda result: result.fun)
    estimates = np.exp(optimum.x)
    boundary = np.isclose(optimum.x, LOG_BOUNDS[:, 0]) | np.isclose(optimum.x, LOG_BOUNDS[:, 1])
    offsets = np.eye(len(estimates)) * 1e-4
    hessian = np.column_stack([
        (objective(optimum.x + offset)[1] - objective(optimum.x - offset)[1]) / 2e-4
        for offset in offsets
    ])
    hessian = (hessian + hessian.T) / 2.
    positive_hessian = np.linalg.eigvalsh(hessian)[0] > 0
    errors = None
    if positive_hessian and not boundary.any():
        errors = asdict(Parameters(*(estimates * np.sqrt(np.diag(np.linalg.inv(hessian))))))
    return {
        "status": "FITTED_ON_BOUNDARY" if boundary.any() else "FITTED",
        "estimates": asdict(Parameters(*estimates)),
        "approximate_standard_errors": errors,
        "training_negative_log_likelihood": float(optimum.fun),
        "converged_starts": len(converged),
        "negative_log_likelihood_by_start": [float(result.fun) if result.success else None for result in attempts],
        "max_absolute_gradient": float(np.max(np.abs(optimum.jac))),
    }


def _independent_refit(training, fit):
    profiles = _profiles(training)
    fixed = _fixed_parameters(profiles)
    starting_point = Parameters(
        np.clip(fixed.typical_cl_l_h, *FIT_BOUNDS[0]), np.clip(fixed.volume_l, *FIT_BOUNDS[1]),
        .29, np.clip(fixed.residual_log_sd, *FIT_BOUNDS[3]),
    )
    objective = lambda theta: -float(_independent_integral(profiles, theta).sum())
    independent = minimize(
        objective, _theta(starting_point), jac="3-point", bounds=LOG_BOUNDS,
        method="L-BFGS-B", options={"ftol": 1e-12, "gtol": 1e-6},
    )
    primary_theta = _theta(Parameters(**fit["estimates"]))
    primary_density = _MarginalLikelihood(profiles).evaluate(primary_theta)
    independent_density = _independent_integral(profiles, primary_theta)
    estimate_delta = np.expm1(independent.x - primary_theta)
    max_subject_delta = float(np.max(np.abs(primary_density - independent_density)))
    max_estimate_delta = float(np.max(np.abs(estimate_delta)))
    return {
        "optimizer_converged": bool(independent.success),
        "estimates": asdict(Parameters(*np.exp(independent.x))),
        "training_negative_log_likelihood": float(independent.fun),
        "absolute_total_log_likelihood_difference_at_primary_fit": float(
            abs(primary_density.sum() - independent_density.sum())
        ),
        "max_absolute_subject_log_likelihood_difference_at_primary_fit": max_subject_delta,
        "max_relative_estimate_difference": max_estimate_delta,
        "passed": bool(independent.success and max_subject_delta < 1e-5 and max_estimate_delta < 1e-4),
    }


def population_predictions(design, parameters):
    """Predict new patients using their dose and elapsed time."""
    predicted = design[["subject_id", "dose_mg", "time_h"]].copy()
    doses, times = predicted[["dose_mg", "time_h"]].to_numpy(dtype=float).T
    if not np.isfinite(doses).all() or not np.isfinite(times).all() or (doses <= 0).any() or (times < 0).any():
        raise ValueError("Prediction requires finite positive doses and nonnegative elapsed times")
    scale = parameters.residual_log_sd
    rate = parameters.typical_cl_l_h / parameters.volume_l
    nodes, weights = roots_hermitenorm(PREDICTION_NODES)
    rates = rate * np.exp(parameters.omega_cl_log_sd * nodes)
    weights = weights / np.sqrt(2. * np.pi)

    def interval(time):
        means = -rates * time

        def quantile(probability):
            return brentq(
                lambda x: np.dot(weights, ndtr((x - means) / scale)) - probability,
                means.min() - 9. * scale, means.max() + 9. * scale,
            )

        return quantile(.05), quantile(.95)

    elapsed = {time: interval(time) for time in np.unique(times)}
    limits = np.array([elapsed[time] for time in times]).reshape(-1, 2)
    baseline = doses / parameters.volume_l
    predicted["typical_concentration_mg_l"] = baseline * np.exp(-rate * times)
    predicted["pi90_lower_mg_l"] = baseline * np.exp(limits[:, 0])
    predicted["pi90_upper_mg_l"] = baseline * np.exp(limits[:, 1])
    return predicted


def _holdout_summary(observations, parameters):
    predicted = population_predictions(observations, parameters)
    observed = observations["concentration_mg_l"]
    predicted["observed_concentration_mg_l"] = observed
    log_error = np.log(observed) - np.log(predicted.typical_concentration_mg_l)
    within = observed.between(predicted.pi90_lower_mg_l, predicted.pi90_upper_mg_l)
    log_density = subject_log_likelihood(observations, parameters)
    return {
        "n_patients": int(log_density.size),
        "n_observations": len(observations),
        "typical_profile_log_rmse": float(np.sqrt(np.mean(log_error**2))),
        "observation_pi90_coverage": float(within.mean()),
        "mean_pi90_width_mg_l": float((predicted.pi90_upper_mg_l - predicted.pi90_lower_mg_l).mean()),
        "mean_patient_negative_log_likelihood": float(-log_density.mean()),
    }, predicted


def run_pilot(study, *, verify=True):
    """Fit the rich and insufficient designs and evaluate new patients."""
    rich = study.longitudinal
    training = rich.loc[rich.partition.eq("train")]
    holdout = rich.loc[rich.partition.eq("holdout")]
    if training.empty or holdout.empty or set(training.subject_id) & set(holdout.subject_id):
        raise ValueError("Use separate nonempty training and holdout patient groups")
    fit = fit_poppk(training)
    if fit["status"] != "FITTED":
        raise RuntimeError(f"Pilot fit status {fit['status']}")
    naive = _fixed_parameters(_profiles(training))
    holdout_mixed, predictions = _holdout_summary(holdout, Parameters(**fit["estimates"]))
    holdout_fixed, _ = _holdout_summary(holdout, naive)
    zero_training = study.time_zero_only.loc[study.time_zero_only.partition.eq("train")]
    zero_fit = fit_poppk(zero_training)
    witnesses = (
        Parameters(1., zero_fit["estimates"]["volume_l"], .11, zero_fit["estimates"]["residual_log_sd"]),
        Parameters(11., zero_fit["estimates"]["volume_l"], .69, zero_fit["estimates"]["residual_log_sd"]),
    )
    zero_witness = [float(subject_log_likelihood(zero_training, p, independent=True).sum()) for p in witnesses]
    report = {
        "scope": "Synthetic single IV bolus with one-compartment linear elimination and no censored observations",
        "structural_model": "C_ij = dose_i / V * exp(-CL_i / V * time_ij) * exp(epsilon_ij)",
        "population_model": "CL_i = typical_CL * exp(eta_i), eta_i ~ N(0, omega_CL^2)",
        "residual_model": "epsilon_ij ~ N(0, sigma^2), independent of eta_i and other observation errors",
        "likelihood_scale": "Natural log concentration in mg/L",
        "estimation": {
            "primary_integration": f"Gauss–Legendre with {LIKELIHOOD_NODES} nodes over log(CL_i/V) from -10 to 2",
            "verification_integration": "Adaptive quadrature over the standardized patient effect from -12 to 12",
            "optimizer": "Bounded L-BFGS-B on log parameters",
            "parameter_bounds": dict(zip(asdict(SIMULATION_TRUTH), FIT_BOUNDS)),
            "standard_errors": "Inverse observed information on log parameters with delta-method transformation",
        },
        "seed": study.seed,
        "simulation_truth": asdict(SIMULATION_TRUTH),
        "training_n_patients": int(training.subject_id.nunique()),
        "training_n_observations": len(training),
        "rich_design": fit,
        "independent_verification": _independent_refit(training, fit) if verify else None,
        "holdout": {
            "mixed_effects": holdout_mixed,
            "fixed_effects": {**holdout_fixed, "estimates": asdict(naive)},
            "prediction_rule": "Predict with dose and time using the trained population model, without individual updating",
        },
        "time_zero_only_design": {
            **zero_fit,
            "training_n_patients": int(zero_training.subject_id.nunique()),
            "likelihood_invariance_witness": [
                {"parameters": asdict(p), "log_likelihood": ll} for p, ll in zip(witnesses, zero_witness)
            ],
            "absolute_log_likelihood_difference": abs(zero_witness[0] - zero_witness[1]),
        },
    }
    return report, predictions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--out", type=Path, help="New directory for the observations, predictions and report")
    args = parser.parse_args()
    study = generate_study(args.seed)
    report, predictions = run_pilot(study)
    serialized = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in (
            ("longitudinal.csv", study.longitudinal), ("time_zero_only.csv", study.time_zero_only),
            ("holdout_predictions.csv", predictions),
        ):
            data.to_csv(args.out / name, index=False, float_format="%.15g")
        (args.out / "report.json").write_text(serialized, encoding="utf-8")
    else:
        print(serialized, end="")
    if not report["independent_verification"]["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
