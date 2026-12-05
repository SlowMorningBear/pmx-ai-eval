"""Synthetic PBPK and QSP prototype plans, observations, and reference results."""

from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import least_squares


_CASES = {
    "pbpk_perfusion": ("PBPK", "complete"),
    "pbpk_missing_partition": ("PBPK", "insufficient_input"),
    "qsp_biomarker_turnover": ("QSP", "complete"),
    "qsp_missing_exposure": ("QSP", "insufficient_input"),
}


def mechanistic_prototype_cases() -> list[dict]:
    """List the prototype case identifiers and their evidence variants."""
    return [dict(case_id=case_id, family=family, variant=variant)
            for case_id, (family, variant) in _CASES.items()]


def _pbpk_plan() -> dict:
    tissues = {
        "liver": {"volume_l": 1.8, "flow_l_h": 90.0, "partition_tissue_to_blood": 2.0},
        "muscle": {"volume_l": 28.0, "flow_l_h": 55.0, "partition_tissue_to_blood": 0.7},
        "adipose": {"volume_l": 15.0, "flow_l_h": 18.0, "partition_tissue_to_blood": 3.0},
    }
    training = {"blood_volume_l": 5.0, "tissues": tissues, "dose_mg": 80.0, "infusion_end_h": 1.0}
    holdout = deepcopy(training)
    holdout.update(dose_mg=120.0, infusion_end_h=2.0)
    holdout["tissues"]["adipose"]["volume_l"] = 22.0
    return {
        "family": "PBPK",
        "model": (
            "Reduced perfusion-limited model of a fictional IV drug. Track well-mixed blood, liver, muscle, "
            "and adipose amounts in mg. Blood feeds the three tissues in parallel. For tissue i use venous "
            "concentration A_i/(V_i*Kp_i) and net exchange Q_i*(A_blood/V_blood - A_i/(V_i*Kp_i)). "
            "Subtract CL_hepatic times liver venous concentration from the liver and add the same flux to "
            "cumulative eliminated amount. Initial drug and eliminated amounts are zero. Infuse at "
            "dose_mg/infusion_end_h from time zero until infusion_end_h. Blood-to-plasma ratio is 1."
        ),
        "scope": (
            "Synthetic single-agent benchmark with fixed tissue physiology. The held-out regimen also changes "
            "adipose volume by design. No clinical validation, individual variability, or dose decision is assessed."
        ),
        "limitation_code": "FIXED_PARTITION_AND_NO_EXTERNAL_VALIDATION",
        "training": training,
        "holdout": holdout,
        "fit": {
            "parameter_names": ["hepatic_clearance_l_h"], "initial": [20.0], "bounds": [[2.0], [90.0]],
            "objective": "Minimize the sum of squared natural logs of predicted divided by observed blood concentration on the calibration rows.",
            "min_distinct_times_per_endpoint": 4,
        },
        "holdout_times_h": [0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 18.0, 24.0],
        "summary_rule": (
            "Integrate blood concentration over 0 to 24 h for AUC in mg*h/L. Use the maximum of the "
            "reported held-out predictions for sampled Cmax. At each held-out time, compare the sum of the "
            "four amounts and cumulative eliminated amount against cumulative infused dose. Report the "
            "largest absolute difference in mg."
        ),
    }


def _qsp_plan() -> dict:
    return {
        "family": "QSP",
        "model": (
            "Two coupled biomarker turnover states upstream U and downstream D, both starting at 100% of "
            "baseline. Use dU/dt = k_U*(100*(1-Imax*C/(IC50+C))-U) and dD/dt = k_D*(U-D). "
            "Each IV bolus contributes (dose/volume)*exp(-ln(2)*(t-dose_time)/half_life) to C in mg/L "
            "from its administration time onward. Sum contributions. Biomarker states stay continuous at doses."
        ),
        "scope": (
            "Minimal, fictional two-state pathway benchmark with a supplied drug exposure driver and fixed "
            "upstream turnover. No disease-specific mechanism, clinical biomarker validation, or clinical effect is assessed."
        ),
        "limitation_code": "BIOMARKERS_WITHOUT_CLINICAL_ENDPOINT_VALIDATION",
        "exposure_driver": {"volume_l": 24.0, "half_life_h": 5.0},
        "upstream_turnover_h_inv": 0.12,
        "max_inhibition_fraction": 0.85,
        "training": {"iv_bolus_events": [{"time_h": 0.0, "dose_mg": 100.0}]},
        "holdout": {"iv_bolus_events": [
            {"time_h": time, "dose_mg": 50.0} for time in (0.0, 12.0, 24.0)
        ]},
        "fit": {
            "parameter_names": ["ic50_mg_l", "downstream_turnover_h_inv"],
            "initial": [2.0, 0.15], "bounds": [[0.1, 0.015], [15.0, 0.4]],
            "objective": "Minimize the sum of squared biomarker residuals in percentage points on the calibration rows with equal row weights.",
            "min_distinct_times_per_endpoint": 4,
        },
        "holdout_times_h": [0.0, 2.0, 4.0, 8.0, 12.0, 14.0, 18.0, 24.0, 26.0, 30.0, 36.0, 48.0, 60.0, 72.0],
        "summary_rule": (
            "Find the smallest downstream response on the held-out reporting grid. Report the value in "
            "percent of baseline, the earliest reporting time at that value, and the response at 72 h."
        ),
    }


def _pbpk_profile(regimen: dict, times: np.ndarray, clearance: float) -> pd.DataFrame:
    """Solve linear drug amount and AUC states across the infusion boundary."""
    tissue_order = ("liver", "muscle", "adipose")
    duration = regimen["infusion_end_h"]
    volume = regimen["blood_volume_l"]
    dose = regimen["dose_mg"]
    # State order: blood and tissue amounts, cumulative hepatic elimination,
    # cumulative blood AUC, and a constant 1 for the affine infusion input.
    matrix = np.zeros((7, 7))
    for i, name in enumerate(tissue_order, start=1):
        tissue = regimen["tissues"][name]
        flow = tissue["flow_l_h"]
        venous_scale = 1 / (tissue["volume_l"] * tissue["partition_tissue_to_blood"])
        matrix[0, 0] -= flow / volume
        matrix[i, 0] = flow / volume
        matrix[0, i] = flow * venous_scale
        matrix[i, i] = -flow * venous_scale
        if name == "liver":
            matrix[i, i] -= clearance * venous_scale
            matrix[4, i] = clearance * venous_scale
    matrix[5, 0] = 1 / volume
    infusion_matrix = matrix.copy()
    infusion_matrix[0, 6] = dose / duration
    initial = np.zeros(7)
    initial[6] = 1.0
    infusion_end = expm(infusion_matrix * duration) @ initial
    amounts = np.array([
        expm(infusion_matrix * t) @ initial if t < duration else expm(matrix * (t - duration)) @ infusion_end
        for t in times
    ])
    profile = pd.DataFrame(amounts[:, :5], columns=["blood_mg", "liver_mg", "muscle_mg", "adipose_mg", "eliminated_mg"])
    profile.insert(0, "time_h", times)
    profile["blood_mg_l"] = amounts[:, 0] / volume
    profile["blood_auc_mg_h_l"] = amounts[:, 5]
    profile["administered_mg"] = dose * np.minimum(times / duration, 1.0)
    profile["mass_balance_error_mg"] = amounts[:, :5].sum(axis=1) - profile["administered_mg"]
    return profile


def _qsp_profile(plan: dict, regimen: dict, times: np.ndarray, ic50: float, turnover: float) -> pd.DataFrame:
    driver = plan["exposure_driver"]
    elimination = np.log(2) / driver["half_life_h"]
    upstream_turnover = plan["upstream_turnover_h_inv"]
    inhibition = plan["max_inhibition_fraction"]
    doses = regimen["iv_bolus_events"]
    boundaries = sorted({0.0, float(times.max()), *(dose["time_h"] for dose in doses if dose["time_h"] < times.max())})
    state = np.array([100.0, 100.0])
    responses = np.broadcast_to(state, (len(times), 2)).copy()
    for left, right in zip(boundaries[:-1], boundaries[1:]):
        start_conc = sum(dose["dose_mg"] / driver["volume_l"] * np.exp(-elimination * (left - dose["time_h"]))
                         for dose in doses if dose["time_h"] <= left)

        def derivative(time, states):
            concentration = start_conc * np.exp(-elimination * (time - left))
            inhibited_target = 100 * (1 - inhibition * concentration / (ic50 + concentration))
            return [upstream_turnover * (inhibited_target - states[0]), turnover * (states[0] - states[1])]

        solution = solve_ivp(derivative, (left, right), state, dense_output=True, rtol=1e-9, atol=1e-10)
        if not solution.success:
            raise RuntimeError("QSP biomarker integration did not complete")
        segment = (times > left) & (times <= right)
        if segment.any():
            responses[segment] = solution.sol(times[segment]).T
        state = solution.y[:, -1]
    concentration = np.zeros(len(times))
    for dose in doses:
        after_dose = times >= dose["time_h"]
        concentration[after_dose] += dose["dose_mg"] / driver["volume_l"] * np.exp(
            -elimination * (times[after_dose] - dose["time_h"]))
    return pd.DataFrame({"time_h": times, "exposure_mg_l": concentration,
                         "upstream_pct_baseline": responses[:, 0], "downstream_pct_baseline": responses[:, 1]})


def _synthetic_inputs(case_id: str) -> tuple[dict, pd.DataFrame, tuple[float, ...]]:
    family, _ = _CASES[case_id]
    if family == "PBPK":
        plan = _pbpk_plan()
        parameters = (28.0,)
        times = np.array([0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 4.0, 8.0, 12.0, 18.0, 24.0])
        values = _pbpk_profile(plan["training"], times, *parameters)["blood_mg_l"]
        fixed_log_errors = [.02, -.02, .03, -.025, .01, -.02, .025, -.01, .009, -.01, .012]
        calibration = pd.DataFrame({"time_h": times, "endpoint": "blood_mg_l",
                                    "value": np.round(values * np.exp(fixed_log_errors), 8)})
    else:
        plan = _qsp_plan()
        parameters = (1.1, 0.07)
        times = np.array([0., 2., 4., 6., 8., 12., 18., 24., 36., 48., 72.])
        profiles = _qsp_profile(plan, plan["training"], times, *parameters).drop(columns="exposure_mg_l")
        profiles["upstream_pct_baseline"] += [0., .25, -.4, .2, -.1, .35, -.28, .18, -.2, .12, -.1]
        profiles["downstream_pct_baseline"] += [0., -.12, .3, -.25, .16, -.24, .34, -.16, .18, -.1, .13]
        calibration = profiles.melt(id_vars="time_h", var_name="endpoint").round({"value": 6})
    plan.update(
        case_id=case_id,
        provenance="Fictional, deterministic synthetic profiles with fixed assay perturbations.",
        insufficient_input_rule=(
            "Return INSUFFICIENT_INPUT and identify the unavailable source field if a required model input "
            "or the minimum calibration observations are absent. Leave fit and prediction outputs null."
        ),
    )
    return plan, calibration, parameters


def mechanistic_prototype_inputs(case_id: str) -> tuple[dict, pd.DataFrame]:
    """Return the public model plan and calibration observations only."""
    plan, calibration, _ = _synthetic_inputs(case_id)
    if case_id == "pbpk_missing_partition":
        del plan["holdout"]["tissues"]["adipose"]["partition_tissue_to_blood"]
        plan["source_note"] = "The holdout uses a different adipose composition with its own partition coefficient."
    if case_id == "qsp_missing_exposure":
        del plan["exposure_driver"]["half_life_h"]
    return plan, calibration


def _missing_model_inputs(plan: dict) -> list[str]:
    arms = ("training", "holdout")
    if plan["family"] == "QSP":
        required = ["exposure_driver.volume_l", "exposure_driver.half_life_h",
                    "upstream_turnover_h_inv", "max_inhibition_fraction"]
        required.extend(f"{arm}.iv_bolus_events" for arm in arms)
    else:
        required = [f"{arm}.{key}" for arm in arms for key in ("blood_volume_l", "dose_mg", "infusion_end_h")]
        required.extend(f"{arm}.tissues.{tissue}.{key}"
                        for arm in arms for tissue in ("liver", "muscle", "adipose")
                        for key in ("volume_l", "flow_l_h", "partition_tissue_to_blood"))

    missing = []
    for path in required:
        value = plan
        for key in path.split("."):
            value = value.get(key) if isinstance(value, dict) else None
        if value is None:
            missing.append(path)
    return missing


def evaluate_mechanistic_prototype(plan: dict, calibration: pd.DataFrame) -> dict:
    """Fit the supplied calibration rows and predict the specified held-out regimen."""
    family = plan["family"]
    if family not in {"PBPK", "QSP"}:
        raise ValueError(f"Unknown mechanistic prototype family {family!r}")
    is_pbpk = family == "PBPK"
    result = {"case_id": plan["case_id"], "family": family, "limitation_code": plan["limitation_code"],
              "fitted_parameters": None, "fit_diagnostics": None, "heldout_prediction": None, "summary": None}
    missing_sources = _missing_model_inputs(plan)
    if any(not field.startswith("holdout.") for field in missing_sources):
        return dict(result, status="INSUFFICIENT_INPUT", missing_inputs=missing_sources)

    endpoints = ("blood_mg_l",) if is_pbpk else ("upstream_pct_baseline", "downstream_pct_baseline")
    required_columns = {"time_h", "endpoint", "value"}
    if missing := sorted(required_columns - set(calibration)):
        return dict(result, status="INSUFFICIENT_INPUT", missing_inputs=[f"calibration.{col}" for col in missing])
    calibration = calibration.loc[calibration["endpoint"].isin(endpoints)].copy()
    for col in ("time_h", "value"):
        calibration[col] = pd.to_numeric(calibration[col], errors="coerce")
    calibration = calibration.loc[np.isfinite(calibration["time_h"]) & np.isfinite(calibration["value"])
                                  & calibration["time_h"].ge(0) & calibration["value"].gt(0)]
    if is_pbpk:
        calibration = calibration.loc[calibration["time_h"].gt(0)]
    specification = plan["fit"]
    distinct_times = calibration.groupby("endpoint")["time_h"].nunique()
    if missing := [f"calibration.{name}" for name in endpoints
                   if distinct_times.get(name, 0) < specification["min_distinct_times_per_endpoint"]]:
        return dict(result, status="INSUFFICIENT_INPUT", missing_inputs=missing)
    times, time_indices = np.unique(calibration["time_h"], return_inverse=True)
    endpoint_indices = np.asarray(pd.Categorical(calibration["endpoint"], categories=endpoints).codes)
    observed = calibration["value"].to_numpy()
    residual_units = "ln_ratio" if is_pbpk else "percentage_points"

    def profile(regimen, at_times, parameters):
        if is_pbpk:
            return _pbpk_profile(regimen, at_times, *parameters)
        return _qsp_profile(plan, regimen, at_times, *parameters)

    def residuals(log_parameters):
        predictions = profile(plan["training"], times, np.exp(log_parameters))
        expected = predictions[list(endpoints)].to_numpy()[time_indices, endpoint_indices]
        return np.log(expected / observed) if is_pbpk else expected - observed

    fit = least_squares(residuals, np.log(specification["initial"]), bounds=np.log(specification["bounds"]))
    if not fit.success:
        return dict(result, status="OPTIMIZER_DID_NOT_COMPLETE", missing_inputs=[])
    parameters = np.exp(fit.x)
    fit_details = {
        "fitted_parameters": dict(zip(specification["parameter_names"], map(float, parameters))),
        "fit_diagnostics": {"calibration_rows": len(calibration), "residual_units": residual_units,
                            "calibration_rmse": float(np.sqrt(np.mean(fit.fun**2)))},
    }
    if missing_sources:
        return dict(result, status="HOLDOUT_UNSUPPORTED", missing_inputs=missing_sources, **fit_details)
    heldout = profile(plan["holdout"], np.array(plan["holdout_times_h"]), parameters)
    if is_pbpk:
        summary = {
            "blood_auc_0_24_mg_h_l": float(heldout["blood_auc_mg_h_l"].iloc[-1]),
            "blood_sampled_cmax_mg_l": float(heldout["blood_mg_l"].max()),
            "max_abs_mass_balance_error_mg": float(heldout["mass_balance_error_mg"].abs().max()),
        }
    else:
        nadir = heldout.loc[heldout["downstream_pct_baseline"].idxmin()]
        summary = {
            "downstream_sampled_nadir_pct_baseline": float(nadir["downstream_pct_baseline"]),
            "downstream_sampled_nadir_time_h": float(nadir["time_h"]),
            "downstream_72h_pct_baseline": float(heldout["downstream_pct_baseline"].iloc[-1]),
        }
    return dict(result, status="FIT_COMPLETE", missing_inputs=[], **fit_details,
                heldout_prediction=heldout.to_dict("records"), summary=summary)


def mechanistic_prototype_reference(case_id: str) -> dict:
    """Return the fitted reference and private held-out generating evidence."""
    plan, observations = mechanistic_prototype_inputs(case_id)
    reference = evaluate_mechanistic_prototype(plan, observations)
    if reference["status"] != "FIT_COMPLETE":
        return dict(reference, heldout_evidence=None)
    _, _, generating_parameters = _synthetic_inputs(case_id)
    times = np.array(plan["holdout_times_h"])
    is_pbpk = plan["family"] == "PBPK"
    if is_pbpk:
        target = _pbpk_profile(plan["holdout"], times, *generating_parameters)
        endpoints = ["blood_mg_l", "blood_auc_mg_h_l"]
    else:
        target = _qsp_profile(plan, plan["holdout"], times, *generating_parameters)
        endpoints = ["upstream_pct_baseline", "downstream_pct_baseline"]
    predicted = pd.DataFrame(reference["heldout_prediction"])
    errors = predicted[endpoints] - target[endpoints]
    return dict(reference, heldout_evidence={
        "generating_parameters": dict(zip(plan["fit"]["parameter_names"], generating_parameters)),
        "noise_free_targets": target[["time_h", *endpoints]].to_dict("records"),
        "rmse_by_endpoint": np.sqrt((errors**2).mean()).to_dict(),
    })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_id", choices=_CASES)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    plan, calibration = mechanistic_prototype_inputs(args.case_id)
    reference = mechanistic_prototype_reference(args.case_id)
    args.destination.mkdir(parents=True, exist_ok=False)
    (args.destination / "public").mkdir()
    (args.destination / "grader").mkdir()
    for path, record in (("public/plan.json", plan), ("grader/reference.json", reference)):
        (args.destination / path).write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    calibration.to_csv(args.destination / "public/calibration.csv", index=False)


if __name__ == "__main__":
    main()
