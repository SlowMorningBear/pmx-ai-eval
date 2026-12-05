"""Prospective calibration and prediction exercises for six fictional QSP studies."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.special import log_ndtr


_QSP_RELEASE_SLOTS = {
    "d3_tiera_067": ("A", "signaling_feedback"),
    "d3_tiera_070": ("A", "tumor_response_resistance"),
    "d3_tierb_076": ("B", "signaling_feedback"),
    "d3_tierb_079": ("B", "tumor_response_resistance"),
    "d3_tierc_082": ("C", "signaling_feedback"),
    "d3_tierc_085": ("C", "tumor_response_resistance"),
}
_QSP_RELEASE_SOURCES = ["qsp_schedule.csv", "qsp_calibration.csv"]
_QSP_RELEASE_ASSESSMENTS = (
    "PROFILE_INTERIOR_ON_GRID", "PROFILE_TOUCHES_GRID_BOUND", "INSUFFICIENT_CALIBRATION", "FIT_FAILED",
)


def _release_qsp_sections(model_id, context):
    numeric = {"type": ["number", "null"]}
    return {
        "model_scope": {
            "keys": ["model_id"],
            "properties": {
                "model_id": {"const": model_id}, "context": {"const": context},
                "profile_assessment": {"enum": list(_QSP_RELEASE_ASSESSMENTS)},
            },
        },
        "model_fit": {
            "keys": ["statistic"],
            "properties": {"statistic": {"type": "string"}, **dict.fromkeys(
                ("estimate", "support_min", "support_max"), numeric
            )},
            "absolute_tolerance": {"estimate": .005, "support_min": .005, "support_max": .005},
            "relative_tolerance": {"estimate": .01, "support_min": .01, "support_max": .01},
        },
        "model_prediction": {
            "keys": ["schedule_id", "time", "endpoint"],
            "properties": {
                "schedule_id": {"type": "string"}, "time": {"type": "number"}, "endpoint": {"type": "string"},
                **dict.fromkeys(("estimate", "support_min", "support_max"), numeric),
            },
            "absolute_tolerance": {"estimate": .002, "support_min": .002, "support_max": .002},
            "relative_tolerance": {"estimate": .01, "support_min": .01, "support_max": .01},
        },
    }


def _release_qsp_specification(tier, model_id):
    if model_id == "signaling_feedback":
        context = "FICTIONAL_SIGNALING_BIOMARKER_TURNOVER"
        model = {
            "title": "Delayed negative feedback in a fictional signaling pathway",
            "time_unit": "h",
            "equations": [
                "U is the upstream biomarker, D is the downstream biomarker, and F is a latent feedback state.",
                "I = Imax*C/(EC50+C). All three states start at 1. The states stay continuous at exposure changes.",
                "dU/dt = k_up*((1+gain)*(1-I)/(1+gain*F) - U)",
                "dD/dt = k_down*(U-D)",
                "dF/dt = k_feedback*(U-F)",
            ],
            "fixed_parameters": {"Imax": .86, "EC50": .72, "gain": 3.8},
            "parameter_names": ["k_up", "k_down", "k_feedback"],
            "parameter_units": {name: "1/h" for name in ("k_up", "k_down", "k_feedback")},
            "initial": [.24, .15], "lower": [.055, .03], "upper": [.82, .7],
            "profile_grid": [.025, .038, .052, .071, .088, .1, .11, .122, .135, .152, .175, .215, .285, .38, .5],
            "calibration_endpoints": ["upstream_ratio", "downstream_ratio"],
            "prediction_endpoints": ["upstream_ratio", "downstream_ratio"],
            "calibration_schedules": ["LOW_PULSE", "HIGH_PULSE"],
            "prediction_targets": [
                {"schedule_id": "HIGH_PULSE", "time": t} for t in (28., 36., 48.)
            ] + [{"schedule_id": "SPLIT_PULSE", "time": t} for t in (0., 4., 8., 12., 18., 24., 36., 48.)],
            "interpretation": "The measured endpoints are ratios to their respective baselines. The latent feedback rate is conditional on the stated mechanism and fixed constants. The task concerns fictional pathway predictions in the supplied exposure schedules.",
        }
        windows = {
            "LOW_PULSE": [(0., 5., .75)], "HIGH_PULSE": [(0., 10., 2.7)],
            "SPLIT_PULSE": {
                "A": [(0., 4., 1.45), (9., 16., 1.7)], "B": [(0., 4., 2.15), (9., 16., 1.25)],
                "C": [(0., 4., 1.6), (9., 16., 2.35)],
            }[tier],
        }
    else:
        context = "FICTIONAL_TUMOR_RESPONSE_BY_SENSITIVITY_CLASS"
        model = {
            "title": "Tumor regrowth with two fictional drug sensitivity classes",
            "time_unit": "day",
            "equations": [
                "S and R are drug-sensitive and less-responsive tumor burden in units of total baseline burden. B is a response biomarker ratio to baseline.",
                "At time 0 use S = 1-f_resistant, R = f_resistant, and B = 1. Tumor and biomarker states stay continuous at exposure changes.",
                "K = kill_max*C/(EC50+C); G = 1-(S+R)/capacity",
                "dS/dt = (growth_sensitive*G-K)*S",
                "dR/dt = (growth_less_responsive*G-relative_kill*K)*R",
                "dB/dt = k_biomarker*((S+relative_biomarker*R)/(1-f_resistant+relative_biomarker*f_resistant)-B)",
                "Tumor output is S+R. The modeled less-responsive fraction is R/(S+R).",
            ],
            "fixed_parameters": {
                "EC50": .75, "capacity": 7., "growth_sensitive": .105, "growth_less_responsive": .071,
                "relative_kill": .13, "relative_biomarker": .47,
            },
            "parameter_names": ["kill_max", "k_biomarker", "f_resistant"],
            "parameter_units": {"kill_max": "1/day", "k_biomarker": "1/day", "f_resistant": "fraction"},
            "initial": [.26, .2], "lower": [.08, .04], "upper": [.68, .9],
            "profile_grid": [.02, .045, .07, .095, .12, .15, .185, .225, .275, .335, .41],
            "calibration_endpoints": ["tumor_burden_ratio", "response_biomarker_ratio"],
            "prediction_endpoints": ["tumor_burden_ratio", "response_biomarker_ratio", "less_responsive_fraction"],
            "calibration_schedules": ["SUSTAINED", "INTERRUPTED"],
            "prediction_targets": [
                {"schedule_id": "SUSTAINED", "time": t} for t in (30., 36., 42.)
            ] + [{"schedule_id": "ALTERNATE", "time": t} for t in (0., 4., 8., 14., 20., 28., 36., 42.)],
            "interpretation": "Only total burden and the response biomarker are observed. The less-responsive fraction is a latent model prediction, conditional on fixed growth and sensitivity assumptions. The task concerns fictional schedule comparisons.",
        }
        windows = {
            "SUSTAINED": [(1., 14., 2.05)], "INTERRUPTED": [(1., 7., 2.55), (13., 19., 2.55)],
            "ALTERNATE": {
                "A": [(0., 8., 1.4), (13., 22., 1.4)], "B": [(0., 6., 1.7), (10., 19., 1.55)],
                "C": [(0., 6., 2.4), (9., 15., 2.4), (20., 27., 1.1)],
            }[tier],
        }
    model["context"] = context
    return model, windows


def _release_qsp_trajectory(plan, windows, times, parameters, *, rtol=2e-8, atol=2e-10):
    """Integrate continuous states in segments of constant input."""
    times = np.asarray(times, dtype=float)
    fixed = plan["fixed_parameters"]
    steering, turnover, profiled = parameters
    signaling = plan["model_id"] == "signaling_feedback"
    initial = (1., 1., 1.) if signaling else (1.-profiled, profiled, 1.)
    readouts = np.tile(initial, (len(times), 1))
    last_time = float(times.max())
    changes = sorted({0., last_time, *(t for start, stop, _ in windows for t in (start, stop) if t < last_time)})
    for start, stop in zip(changes[:-1], changes[1:]):
        exposure = sum(level for left, right, level in windows if left <= start < right)
        occupancy = exposure / (fixed["EC50"] + exposure)
        if signaling:
            drive = (1 + fixed["gain"]) * (1 - fixed["Imax"] * occupancy)

            def rhs(_, state):
                upstream, downstream, feedback = state
                return (
                    steering * (drive / (1 + fixed["gain"] * feedback) - upstream),
                    turnover * (upstream - downstream), profiled * (upstream - feedback),
                )
        else:
            kill = steering * occupancy
            baseline_biomarker = 1 - profiled + fixed["relative_biomarker"] * profiled

            def rhs(_, state):
                sensitive, less_responsive, biomarker = state
                growth_factor = 1 - (sensitive + less_responsive) / fixed["capacity"]
                target = (sensitive + fixed["relative_biomarker"] * less_responsive) / baseline_biomarker
                return (
                    (fixed["growth_sensitive"] * growth_factor - kill) * sensitive,
                    (fixed["growth_less_responsive"] * growth_factor - fixed["relative_kill"] * kill) * less_responsive,
                    turnover * (target - biomarker),
                )

        solved = solve_ivp(rhs, (start, stop), initial, dense_output=True, method="DOP853", rtol=rtol, atol=atol)
        if not solved.success:
            raise RuntimeError(f"QSP state integration failed on [{start}, {stop}]")
        selector = (times > start) & (times <= stop)
        if selector.any():
            readouts[selector] = solved.sol(times[selector]).T
        initial = solved.y[:, -1]
    if signaling:
        return readouts[:, :2]
    total = readouts[:, 0] + readouts[:, 1]
    return np.column_stack((total, readouts[:, 2], readouts[:, 1] / total))


def _release_qsp_source(plan, windows, tier):
    """Generate deterministic assay reports with explicit missingness and limits."""
    signaling = plan["model_id"] == "signaling_feedback"
    if signaling:
        generating = {"A": (.33, .135, .108), "B": (.29, .17, .134), "C": (.31, .12, .085)}[tier]
        times = {
            "A": (0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 17, 20, 24),
            "B": (0, 1, 3, 5, 7, 10, 13, 16, 20, 24), "C": (0, 2, 5, 10, 15, 21),
        }[tier]
        standard_deviations = {"A": (.014, .016), "B": (.031, .037), "C": (.07, .078)}[tier]
        limits = (.69, .73)
    else:
        generating = {"A": (.32, .18, .14), "B": (.30, .22, .109), "C": (.31, .16, .162)}[tier]
        times = {
            "A": (0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 21, 24, 28),
            "B": (0, 2, 5, 8, 11, 14, 18, 22, 27), "C": (0, 4, 8, 13, 17, 23),
        }[tier]
        standard_deviations = {"A": (.022, .023), "B": (.045, .061), "C": (.102, .123)}[tier]
        limits = (.54, .66)
    rng = np.random.default_rng(71609 + int(plan["task_id"][-3:]))
    records = []
    for i, name in enumerate(plan["calibration_schedules"]):
        simulated = _release_qsp_trajectory(plan, windows[name], times, generating)
        for j, endpoint in enumerate(plan["calibration_endpoints"]):
            for k, time in enumerate(times):
                error_sd = standard_deviations[j] * (1.3 if tier == "C" and k >= 4 else 1.)
                value = simulated[k, j] + rng.normal(0., error_sd)
                missing_b = tier == "B" and (i + 2*j + k) % 5 == 0
                missing_c = tier == "C" and (i + j + k) % 4 == 0
                if k > 0 and (missing_b or missing_c):
                    status, value, limit = "NOT_COLLECTED", None, None
                elif tier == "C" and value < limits[j]:
                    status, value, limit = "BELOW_LIMIT", None, limits[j]
                else:
                    status, value, limit = "QUANTIFIED", round(float(value), 6), None
                records.append({
                    "schedule_id": name, "time": float(time), "endpoint": endpoint,
                    "status": status, "reported_value": value, "assay_limit": limit, "measurement_sd": error_sd,
                })
    return pd.DataFrame(records)


def build_qsp_substudy(task_id, tier):
    """Build a public analysis plan, intervention ledger, and calibration source."""
    expected_tier, model_id = _QSP_RELEASE_SLOTS[task_id]
    if tier != expected_tier:
        raise ValueError(f"{task_id} uses tier {expected_tier}")
    model, windows = _release_qsp_specification(tier, model_id)
    instructions = [
        "Use the fixed parameters and equations in the plan, along with the synthetic exposure schedule ledger. C is the sum of unitless levels active at a given time, with each window active from its start inclusive to its end exclusive. C is zero outside the scheduled windows. Time starts at zero for each independent trajectory.",
        "Use rows from the calibration ledger on the listed calibration schedules and endpoints, excluding prediction targets. Include QUANTIFIED and BELOW_LIMIT rows and omit NOT_COLLECTED rows. Require at least two distinct positive quantified times for each calibration endpoint across the calibration schedules.",
        "Assume independent normal observation errors with the source measurement_sd. Minimize the sum of squared standardized residuals on quantified rows plus -2*log(Phi((assay_limit-prediction)/measurement_sd)) on each below-limit row. Phi is the standard normal cumulative distribution function. Omit the constant terms that do not depend on the model.",
        "At each ascending value of profile_grid, hold the last named parameter fixed and fit the first two parameters in the listed lower and upper bounds. The initial values apply to those first two parameters. Choose the minimum objective on the grid, breaking an exact tie by the smaller grid value. Retain all fitted grid points within 3.84 objective units of the best fit, including equality.",
        "Report one model_scope row using the specified model_id and context. Use PROFILE_TOUCHES_GRID_BOUND when the retained set includes the first or last grid point and PROFILE_INTERIOR_ON_GRID otherwise. Use INSUFFICIENT_CALIBRATION when the quantified time requirement fails, or FIT_FAILED if any grid fit fails to converge.",
        "Report model_fit rows keyed by each parameter name and by objective_deviance, supported_grid_points, quantified_rows, and censored_rows. Use estimate for the best grid fit and support_min and support_max for the range over retained conditional fits. Leave the support fields null for the four objective and count rows.",
        "Report model_prediction at each prediction_targets schedule and time for all prediction_endpoints. Use estimate for the best fit and support_min and support_max for the pointwise range over retained conditional fits. Prediction targets include late times and a schedule excluded from calibration.",
        "The support ranges describe conditional fits and their mean trajectories on the finite candidate grid, with fixed model constants. The profile assessment describes what this grid can resolve in the supplied study.",
        "If the calibration is insufficient or a fit fails, retain the quantified and censored counts. Report null for all other estimates and both support fields.",
    ]
    plan = {
        "task_id": task_id, "tier": tier, "family": "QSP", "model_id": model_id, **model,
        "goal": "Calibrate the fictional model, check profile support, and predict both held-out times and a separate exposure schedule.",
        "instructions": instructions, "source_files": list(_QSP_RELEASE_SOURCES), "profile_delta": 3.84,
        "model_sections": _release_qsp_sections(model_id, model["context"]),
    }
    schedule = pd.DataFrame([
        {"schedule_id": name, "start": start, "end": stop, "level": level}
        for name, slots in windows.items() for start, stop, level in slots
    ])
    return plan, {_QSP_RELEASE_SOURCES[0]: schedule, _QSP_RELEASE_SOURCES[1]: _release_qsp_source(plan, windows, tier)}


def _release_qsp_range(values):
    return float(np.min(values)), float(np.max(values))


def evaluate_qsp_substudy(plan, tables):
    """Replay the calibration-only objective and the prospective predictions."""
    schedule = tables[_QSP_RELEASE_SOURCES[0]]
    windows = {key: list(group[["start", "end", "level"]].itertuples(index=False, name=None))
               for key, group in schedule.groupby("schedule_id", sort=False)}
    source = tables[_QSP_RELEASE_SOURCES[1]]
    targets = pd.DataFrame(plan["prediction_targets"])
    study_times = pd.MultiIndex.from_frame(source[["schedule_id", "time"]])
    holdout_times = pd.MultiIndex.from_frame(targets[["schedule_id", "time"]])
    active = source.loc[
        source["schedule_id"].isin(plan["calibration_schedules"]) & source["endpoint"].isin(plan["calibration_endpoints"])
        & source["status"].isin(["QUANTIFIED", "BELOW_LIMIT"])
        & ~study_times.isin(holdout_times)
    ]
    quantified = active.loc[active["status"].eq("QUANTIFIED")]
    counts = quantified.loc[quantified["time"].gt(0)].groupby("endpoint")["time"].nunique()
    statistics = {
        "objective_deviance": None, "supported_grid_points": None,
        "quantified_rows": int(len(quantified)), "censored_rows": int(len(active) - len(quantified)),
    }
    profile_status, fitted = "INSUFFICIENT_CALIBRATION", []
    if all(counts.get(name, 0) >= 2 for name in plan["calibration_endpoints"]):
        calibration = []
        for name, group in active.groupby("schedule_id", sort=True):
            times, indices = np.unique(group["time"].to_numpy(float), return_inverse=True)
            columns = pd.Categorical(group["endpoint"], categories=plan["calibration_endpoints"]).codes
            calibration.append((windows[name], times, indices, columns, group["status"].eq("QUANTIFIED").to_numpy(),
                                group["reported_value"].to_numpy(float), group["assay_limit"].to_numpy(float),
                                group["measurement_sd"].to_numpy(float)))

        def residual(log_parameters, fixed_profile):
            parameters = (*np.exp(log_parameters), fixed_profile)
            pieces = []
            for window, times, indices, columns, measured, observed, limits, sd in calibration:
                prediction = _release_qsp_trajectory(plan, window, times, parameters)[indices, columns]
                pieces.append(np.where(
                    measured, (prediction-observed)/sd, np.sqrt(-2*log_ndtr((limits-prediction)/sd))
                ))
            return np.concatenate(pieces)

        profile_status = "FIT_FAILED"
        for fixed_profile in plan["profile_grid"]:
            fit = least_squares(residual, np.log(plan["initial"]), bounds=(np.log(plan["lower"]), np.log(plan["upper"])),
                                args=(fixed_profile,), ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=200)
            if not fit.success:
                fitted.clear()
                break
            fitted.append((float(fit.fun @ fit.fun), (*np.exp(fit.x), fixed_profile)))

    estimates = [(None, None, None)] * len(plan["parameter_names"])
    retained = []
    if fitted:
        best_objective, best = min(fitted, key=lambda point: point[0])
        retained = [p for objective, p in fitted if objective <= best_objective + plan["profile_delta"]]
        profile_status = ("PROFILE_TOUCHES_GRID_BOUND" if retained[0][-1] == plan["profile_grid"][0]
                          or retained[-1][-1] == plan["profile_grid"][-1] else "PROFILE_INTERIOR_ON_GRID")
        statistics.update(objective_deviance=best_objective, supported_grid_points=int(len(retained)))
        estimates = [(float(estimate), *_release_qsp_range(values)) for estimate, values in zip(best, np.asarray(retained).T)]

    predictions = []
    for name, rows in targets.groupby("schedule_id", sort=False):
        times = rows["time"].to_numpy(float)
        if retained:
            best_prediction = _release_qsp_trajectory(plan, windows[name], times, best)
            supported_predictions = np.array([_release_qsp_trajectory(plan, windows[name], times, p) for p in retained])
        for i, time in enumerate(times):
            for j, endpoint in enumerate(plan["prediction_endpoints"]):
                estimate, low, high = (None, None, None)
                if retained:
                    estimate = float(best_prediction[i, j])
                    low, high = _release_qsp_range(supported_predictions[:, i, j])
                predictions.append({"schedule_id": name, "time": float(time), "endpoint": endpoint,
                                    "estimate": estimate, "support_min": low, "support_max": high})
    return {
        "model_scope": [{"model_id": plan["model_id"], "context": plan["context"], "profile_assessment": profile_status}],
        "model_fit": [
            {"statistic": name, "estimate": estimate, "support_min": low, "support_max": high}
            for name, (estimate, low, high) in zip(plan["parameter_names"], estimates)
        ] + [{"statistic": name, "estimate": value, "support_min": None, "support_max": None}
             for name, value in statistics.items()],
        "model_prediction": predictions,
    }
