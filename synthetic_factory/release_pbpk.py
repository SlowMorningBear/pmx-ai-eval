"""Deterministic physiological clinical pharmacology substudies for release v3."""

from __future__ import annotations

from itertools import product

import numpy as np
import pandas as pd
from scipy.integrate import odeint
from scipy.linalg import expm
from scipy.optimize import brentq, least_squares
from scipy.special import ndtr


_PBPK_INDUCTION = "pbpk_hepatic_enzyme_induction"
_PBPK_RECYCLING = "pbpk_enterohepatic_recirculation"
_PBPK_CASES = {
    "d7_tiera_160": ("A", _PBPK_RECYCLING),
    "d7_tiera_164": ("A", _PBPK_INDUCTION),
    "d7_tierb_165": ("B", _PBPK_RECYCLING),
    "d7_tierb_169": ("B", _PBPK_INDUCTION),
    "d7_tierc_179": ("C", _PBPK_INDUCTION),
    "d7_tierc_180": ("C", _PBPK_RECYCLING),
}
_PBPK_FILES = ("pbpk_observations.csv", "pbpk_physiology.csv", "pbpk_events.csv")
_PBPK_PHYSIOLOGY = {
    "blood_volume_l": (5.0, "L"), "liver_volume_l": (1.7, "L"), "muscle_volume_l": (27.0, "L"),
    "liver_flow_l_h": (85.0, "L/h"), "muscle_flow_l_h": (42.0, "L/h"),
    "liver_partition": (2.0, "ratio"), "muscle_partition": (1.35, "ratio"),
    "absorption_h_inv": (1.2, "1/h"), "intestinal_loss_h_inv": (0.06, "1/h"),
}
_PBPK_COMMON_PREDICTIONS = (
    "gut_mg", "blood_mg", "liver_mg", "muscle_mg", "metabolized_mg", "fecal_mg",
    "dose_to_date_mg", "mass_residual_mg", "plasma_mg_l", "hepatic_tissue_mg_l",
    "plasma_auc_mg_h_l", "hepatic_auc_mg_h_l",
)
_PBPK_RANGE_PREDICTIONS = (
    "plasma_lower_mg_l", "plasma_upper_mg_l", "hepatic_lower_mg_l", "hepatic_upper_mg_l",
)
_PBPK_C_PREDICTIONS = ("flow_auc_effect_mg_h_l", "partition_auc_effect_mg_h_l")


def _pbpk_sections(family, tier):
    induction = family == _PBPK_INDUCTION
    parameter_names = (
        ("baseline_hepatic_cl_l_h", "emax_induction", "enzyme_turnover_h_inv") if induction else
        ("total_hepatic_cl_l_h", "biliary_fraction", "first_meal_recycling_product")
    )
    fit_fields = (*parameter_names, "calibration_rows", "log_rmse", "max_training_mass_residual_mg")
    prediction_fields = (*_PBPK_COMMON_PREDICTIONS, "enzyme_ratio" if induction else "bile_mg")
    if tier == "C" or (tier == "A" and not induction):
        prediction_fields += _PBPK_RANGE_PREDICTIONS
    if tier == "C":
        prediction_fields += _PBPK_C_PREDICTIONS
    nullable_number = {"type": ["number", "null"]}
    return {
        "model_scope": {
            "keys": ["scenario_id"],
            "properties": {
                "scenario_id": {"type": "string"},
                "status": {"enum": ["FIT_COMPLETE", "FIT_CONDITIONAL", "FIT_UNSUPPORTED", "PREDICTION_SUPPORTED",
                                    "PREDICTION_CONDITIONAL", "PREDICTION_UNSUPPORTED"]},
                "source_issue": {"type": ["string", "null"]},
                "evidence_limit": {"enum": ["PRODUCT_ONLY_IDENTIFIED", "FIXED_SOURCE_PHYSIOLOGY",
                                            "CONDITIONAL_PHYSIOLOGY_ENSEMBLE", "RECYCLING_SUPPRESSION_COUNTERFACTUAL"]},
            },
            "relative_tolerance": {},
            "absolute_tolerance": {},
        },
        "model_fit": {
            "keys": ["analysis_id"],
            "properties": {"analysis_id": {"type": "string"}, **dict.fromkeys(fit_fields, nullable_number)},
            "relative_tolerance": {name: 0.025 for name in fit_fields if name != "calibration_rows"},
            "absolute_tolerance": {"calibration_rows": 0, "max_training_mass_residual_mg": 0.0002,
                                   "log_rmse": 0.0015},
        },
        "model_prediction": {
            "keys": ["scenario_id", "time_h"],
            "properties": {"scenario_id": {"type": "string"}, "time_h": {"type": "number"},
                           **dict.fromkeys(prediction_fields, nullable_number)},
            "relative_tolerance": {name: 0.035 for name in prediction_fields},
            "absolute_tolerance": {**dict.fromkeys(prediction_fields, 0.002), "mass_residual_mg": 0.0002},
        },
    }


def _pbpk_design(family, tier):
    if family == _PBPK_INDUCTION:
        calibration = {
            "doses": [(h, 80.0) for h in (0., 24., 48., 72., 96.)], "meals": [],
            "plasma": [0.4, 1., 2., 4., 8., 16., 23.5, 25., 27., 35., 47.5, 49., 54., 71.5,
                       73.2, 78., 95.5, 97., 103., 120., 130.],
            "enzyme": [12., 23.5, 47.5, 71.5, 95.5, 104., 120., 130.],
        }
        if tier == "B":
            calibration.update(doses=[(h, 95.) for h in (0., 24., 50., 74., 96.)],
                               plasma=[0.6, 1.6, 3., 10., 23.8, 25.4, 37., 50.9, 56., 75., 90., 98., 107., 125.],
                               enzyme=[17., 41., 67., 91., 115., 128.])
        if tier == "C":
            calibration.update(doses=[(h, 110.) for h in (0., 26., 50., 81., 108.)],
                               plasma=[1.3, 6., 21., 28., 45., 52., 70., 82.1, 113., 136.],
                               enzyme=[27., 55., 101., 129.])
        holdout = {"doses": [(h, 60.) for h in (0., 12., 24., 36., 48., 60., 72.)], "meals": []}
        alternate = {"doses": [(h, 120.) for h in (0., 36., 72.)], "meals": []}
        times = [0., 0.5, 1., 2., 4., 8., 12., 14., 20., 24., 28., 36., 42., 48., 50., 60., 72., 74., 80., 96., 120.]
    else:
        calibration = {
            "doses": [(0., 120.)], "meals": [7.],
            "plasma": [0.4, 1., 1.8, 3., 5., 6.8, 7.25, 7.65, 8.1, 9.4, 12., 17., 24., 32.],
            "enzyme": [],
        }
        if tier == "B":
            calibration.update(doses=[(0., 140.)], meals=[6.6, 15.4, 27.2],
                               plasma=[0.5, 1.6, 4., 6.4, 7.2, 8.4, 13., 16.1, 18., 22., 28., 34., 48.])
        if tier == "C":
            calibration.update(doses=[(0., 150.), (22., 100.)], meals=[7.25, 16.5, 29.25, 38.],
                               plasma=[0.8, 3.4, 6.7, 8.4, 17.8, 23.5, 28.6, 30.3, 42., 50.])
        holdout = {"doses": [(0., 90.), (24., 95.)], "meals": [5.75, 13.5, 30.25, 40.]}
        alternate = {"doses": [(0., 105.), (20., 105.)], "meals": [8., 16., 26., 38.]}
        times = [0., 0.5, 1., 3., 5.5, 5.75, 6.5, 8., 12., 13.5, 14.5, 20., 24., 25., 27., 30.25, 31.,
                 35., 40., 41., 48., 60.]
    scenarios = {"CALIBRATION": calibration, "HOLDOUT_01": holdout}
    if tier == "B" and family == _PBPK_RECYCLING:
        scenarios["SUPPRESSED"] = holdout
    elif tier in {"B", "C"}:
        scenarios["HOLDOUT_02"] = alternate
    return scenarios, times


def _pbpk_plan(task_id, tier, family, scenarios, times):
    induction = family == _PBPK_INDUCTION
    product_only = tier == "A" and not induction
    physiology = _PBPK_PHYSIOLOGY | ({"induction_ec50_mg_l": (0.60, "mg/L")} if induction else {
        "meal_emptying_fraction": (0.68, "fraction"), "return_fraction": (1.0, "fraction"),
    })
    if induction:
        parameter_names = ["baseline_hepatic_cl_l_h", "emax_induction", "enzyme_turnover_h_inv"]
        bounds = [[2., 0.3, 0.006], [15., 8., 0.085]]
        initial = [7., 3., 0.025]
        family_equations = (
            "Start dimensionless enzyme E at 1. dE/dt = k_turn*(1+Emax*C_L/(EC50+C_L)-E), "
            "where C_L is liver venous concentration. Total hepatic removal = CL_baseline*E*C_L "
            "and all removed drug enters the cumulative metabolized state. Report E as enzyme_ratio."
        )
    else:
        parameter_names = ["total_hepatic_cl_l_h", "first_meal_recycling_product" if product_only else "biliary_fraction"]
        bounds = [[4., 0.05], [35., 0.39 if product_only else 0.90]]
        initial = [16., 0.26 if product_only else 0.6]
        family_equations = (
            "Total hepatic removal = CL_total*C_L. The biliary_fraction of that flux goes into the "
            "gallbladder and the remainder enters cumulative metabolized drug. Between meals gallbladder "
            "drug stays in the gallbladder. At each recorded meal remove meal_emptying_fraction times "
            "the premeal gallbladder amount, send return_fraction of what was removed to the gut lumen, "
            "and the rest to cumulative fecal loss. This is an instantaneous emptying approximation. "
            "All states use parent-drug equivalents. The suppression scenario uses return_fraction=0 "
            "with unchanged biliary extraction and meal schedule."
        )
    instructions = [
        "Use accepted rows in the three source tables only. A superseded row remains for provenance. For each assay use "
        "actual_time_h, never nominal_time_h. NOT_QUANTIFIABLE records have no usable value. An accepted event needs "
        "an actual time and every accepted dose needs a positive amount. Event indexes run from 1 for each event type. "
        "The plan records expected counts even where a source row is incomplete.",
        "Use the calibration scenario only for the bounded fit. Minimize the equally weighted sum of squared natural "
        "log predicted/observed ratios. Use the reported start and fit bounds. Only finite positive assay rows with "
        "their actual times contribute. Report their total count and log RMSE over those same rows. "
        "Calibration requires at least six distinct plasma times and, if relevant, three distinct enzyme times.",
        "Predict all requested times for every holdout scenario. Apply dose and meal jumps before reporting the state "
        "at the matching time. AUCs integrate from time zero using plasma and hepatic tissue concentrations respectively. "
        "At each time report cumulative actual dose, residual = sum of all mass states minus cumulative dose. Report "
        "the largest absolute training residual over distinct eligible calibration times. No enzyme mass enters the drug ledger.",
        "Return one model_scope row per scenario. With complete sources use FIT_COMPLETE or PREDICTION_SUPPORTED. "
        "With inadequate calibration use FIT_UNSUPPORTED and withhold model fit (except its available assay count) "
        "plus all predictions. If a holdout source is inadequate use PREDICTION_UNSUPPORTED and leave that scenario's "
        "numeric predictions null on the full grid. Keep the calibration results. Check physiology keys in the listed "
        "order, then event types in listed order, then assay endpoints in listed order, and report the first problem as "
        "physiology.<parameter>, events.<event_type>, or observations.<endpoint>. When only calibration blocks a "
        "holdout, report calibration_fit. Otherwise return null source_issue.",
        "Use CALIBRATION as the single model_fit analysis_id. The default evidence_limit is FIXED_SOURCE_PHYSIOLOGY. "
        "A suppression scenario uses RECYCLING_SUPPRESSION_COUNTERFACTUAL. For the first-meal product case and the "
        "Tier C physiology ensemble follow their separate instructions for scope codes. These are synthetic, reduced "
        "organ models with no individual variability or external validation and support only the stated exercise.",
    ]
    if not induction and not product_only:
        instructions.append("Report first_meal_recycling_product as fitted biliary_fraction times the accepted calibration "
                            "meal_emptying_fraction. This describes a fraction of first-meal accumulated removal when return_fraction is 1.")
    if product_only:
        instructions.append(
            "A single training meal identifies only the first_meal_recycling_product (biliary_fraction times "
            "calibration meal_emptying_fraction). Fit the product using an equivalent calibration parameterization "
            "with emptying fraction 1 and biliary_fraction equal to the product. Report biliary_fraction null. "
            "For heldout point predictions divide the fitted product by the accepted calibration nominal emptying "
            "fraction, then use the heldout meal source. For conditional ranges also divide by each specified "
            "alternative calibration emptying fraction, while keeping the heldout physiology fixed. Report the "
            "minimum and maximum predicted plasma and hepatic concentrations across these three factorizations. "
            "Their training plasma predictions are identical. Report FIT_CONDITIONAL and PREDICTION_CONDITIONAL "
            "on supported phases and PRODUCT_ONLY_IDENTIFIED for evidence_limit on all phases."
        )
    if tier == "C":
        instructions.append(
            "Evaluate the complete 3 by 3 factorial in uncertainty.factors. For each pair multiply the accepted "
            "liver flow and liver partition of both calibration and holdout by the specified multipliers. Refit "
            "using the changed calibration physiology and predict using the changed holdout physiology. Use the "
            "nominal fit and trajectory for all point results. For the plasma limits report 5% and 95% quantiles "
            "of the equal-weight mixture of log-normal assay distributions centered on each positive predicted "
            "plasma concentration (on the log scale) using the supplied independent log-assay SD. If all means are "
            "zero both limits are zero. The interval is conditional on the supplied ensemble and assay model. "
            "Report min and max hepatic tissue concentration across the nine physiological trajectories. For each "
            "factor report the range of the marginal mean plasma AUC across its three levels (average equally over "
            "the other factor at each level). Use PREDICTION_CONDITIONAL for supported holdouts and "
            "CONDITIONAL_PHYSIOLOGY_ENSEMBLE as their evidence_limit including if their source is incomplete."
        )
    plan = {
        "task_id": task_id,
        "family": family,
        "tier": tier,
        "source_files": list(_PBPK_FILES),
        "model": (
            "Reduced oral physiologically based PK model of a fictional drug. Track gut lumen, blood, liver and "
            "muscle amounts. Start all drug amounts at zero and add oral doses to gut at the recorded times. "
            "At liver or muscle i, venous concentration C_i = A_i/(V_i*Kp_i), and net blood-to-tissue exchange "
            "J_i = Q_i*(A_blood/V_blood-C_i). Subtract both J_i from blood and add each J_i to its tissue. "
            "First-order absorption removes ka*A_gut from gut and puts it into liver via the portal vein. "
            "Gut transit loss removes k_loss*A_gut and adds it to cumulative fecal loss. Hepatic elimination "
            "acts on liver alone. Blood-to-plasma ratio is 1. Report hepatic tissue concentration A_liver/V_liver. "
            + family_equations
        ),
        "instructions": instructions,
        "physiology_units": {key: unit for key, (_, unit) in physiology.items()},
        "scenarios": {name: {"event_counts": {"DOSE": len(case["doses"]), "MEAL": len(case["meals"])}}
                      for name, case in scenarios.items()},
        "holdout_times_h": times,
        "fit": {"parameter_names": parameter_names, "bounds": bounds, "initial": initial,
                "minimum_distinct_times": {"plasma_mg_l": 6, **({"enzyme_ratio": 3} if induction else {})}},
        "model_sections": _pbpk_sections(family, tier),
    }
    if product_only:
        plan["alternate_calibration_meal_fractions"] = [0.45, 0.86]
    if tier == "C":
        amounts = ("gut_delta_mg", "bile_delta_mg", "fecal_delta_mg", "liver_mg", "plasma_mg_l")
        plan["model_sections"]["model_events"] = {
            "keys": ["scenario_id", "source_id"],
            "properties": {"scenario_id":{"type":"string"}, "source_id":{"type":"string"},
                           **dict.fromkeys(("actual_time_h", *amounts), {"type":["number","null"]})},
            "exact": True, "absolute_tolerance": dict.fromkeys(amounts, .0002),
            "relative_tolerance": dict.fromkeys(amounts, .0001),
        }
        plan["instructions"].append(
            "Report one model_events row for every ACCEPTED event on both holdout scenarios. Copy the "
            "source_id and actual_time_h exactly, retaining null when unknown. For supported scenarios "
            "use nominal physiology and its refitted parameters. At each event report changes in gut, bile "
            "and cumulative fecal amounts in mg (after minus before the instantaneous event). Use null "
            "for bile_delta_mg in induction only. Also report the post-event liver amount and plasma "
            "concentration. For unsupported scenarios retain the event identifiers and observed clocks, "
            "setting all five simulated fields to null. Full event table agreement is required for credit.")
        plan["model_sections"]["model_prediction"]["pbpk_balance_mg"] = .0002
        plan["instructions"].append(
            "For each supported row report cumulative administered dose exactly. Sum the gut, blood, liver, "
            "muscle, metabolized and fecal amounts, plus bile for recycling. Subtract the cumulative dose "
            "after applying all events at this time. Use at least six decimal places for amounts. The absolute "
            "recomputed and reported residuals and their absolute difference must each be at most 0.0002 mg. "
            "Amounts must lie between -0.0002 mg and cumulative dose plus 0.0002 mg. A mass violation, "
            "false dose or populated estimate for an unsupported scenario loses model_prediction credit. "
            "Missing, duplicate or extra prediction keys also lose all prediction credit. An updated source may "
            "resolve one incomplete scenario. Recompute without using nominal times to fill missing clocks.")
        plan["uncertainty"] = {"factors": {"liver_flow_l_h": [0.75, 1., 1.25], "liver_partition": [0.7, 1., 1.3]},
                               "plasma_log_assay_sd": 0.065}
    return plan, physiology


def _pbpk_source_rows(scenarios, baseline, family, tier):
    physiology = []
    events = []
    for scenario, design in scenarios.items():
        values = {name: value for name, (value, _) in baseline.items()}
        if scenario != "CALIBRATION":
            values.update(liver_flow_l_h=63., liver_partition=2.45, muscle_volume_l=32., blood_volume_l=5.7)
            if family == _PBPK_RECYCLING:
                values.update(meal_emptying_fraction=0.72, return_fraction=0.0 if scenario == "SUPPRESSED" else 1.0)
            if scenario == "HOLDOUT_02":
                values.update(liver_flow_l_h=103., liver_partition=1.8, muscle_volume_l=24.)
                if tier == "C" and family == _PBPK_INDUCTION:
                    values["liver_partition"] = None
        for i, (field, value) in enumerate(values.items(), start=1):
            row = {"source_id": f"{scenario}-P{i:02}", "scenario_id": scenario, "parameter": field,
                   "value": value, "unit": baseline[field][1], "record_status": "ACCEPTED"}
            physiology.append(row)
            if tier != "A" and field == "liver_flow_l_h" and scenario == "CALIBRATION":
                physiology.append(row | {"source_id": row["source_id"] + "-DRAFT", "value": 125.,
                                         "record_status": "SUPERSEDED"})
        for kind, entries in (("DOSE", design["doses"]), ("MEAL", [(t, None) for t in design["meals"]])):
            for i, (actual, amount) in enumerate(entries, start=1):
                nominal = float(round(actual)) if tier != "A" else actual
                row = {"source_id": f"{scenario}-{kind}{i:02}", "scenario_id": scenario, "event_type": kind,
                       "event_index": i, "nominal_time_h": nominal, "actual_time_h": actual,
                       "dose_mg": amount, "record_status": "ACCEPTED"}
                if tier == "C" and family == _PBPK_RECYCLING and scenario == "HOLDOUT_02" and kind == "MEAL" and i == 2:
                    row["actual_time_h"] = None
                events.append(row)
                if tier != "A" and kind == "MEAL" and i == 1 and scenario == "CALIBRATION":
                    events.append(row | {"source_id": row["source_id"] + "-DRAFT", "actual_time_h": actual + 2.,
                                         "record_status": "SUPERSEDED"})
    return pd.DataFrame(physiology), pd.DataFrame(events)


def _pbpk_sources(plan, tables, scenario):
    physiology_table = tables.get(_PBPK_FILES[1])
    physiology = {}
    for key, unit in plan["physiology_units"].items():
        source = (physiology_table.loc[(physiology_table["scenario_id"] == scenario)
                                       & (physiology_table["parameter"] == key)
                                       & (physiology_table["record_status"] == "ACCEPTED")]
                  if physiology_table is not None else None)
        field = f"physiology.{key}"
        if source is None or len(source) != 1 or source["unit"].iloc[0] != unit:
            return None, None, field
        value = pd.to_numeric(source["value"], errors="coerce").iloc[0]
        if not np.isfinite(value) or (not 0 <= value <= 1 if unit == "fraction" else value <= 0):
            return None, None, field
        physiology[key] = float(value)
    events_table = tables.get(_PBPK_FILES[2])
    events = {}
    for kind, count in plan["scenarios"][scenario]["event_counts"].items():
        rows = (events_table.loc[(events_table["scenario_id"] == scenario)
                                 & (events_table["event_type"] == kind)
                                 & (events_table["record_status"] == "ACCEPTED")]
                if events_table is not None else pd.DataFrame(columns=["actual_time_h", "event_index", "dose_mg"]))
        times = pd.to_numeric(rows["actual_time_h"], errors="coerce").to_numpy(float)
        index = pd.to_numeric(rows["event_index"], errors="coerce").to_numpy(float)
        amounts = pd.to_numeric(rows["dose_mg"], errors="coerce").to_numpy(float) if kind == "DOSE" else np.zeros(len(rows))
        if (len(rows) != count or sorted(index) != list(range(1, count + 1))
                or not np.isfinite(times).all() or np.any(times < 0)
                or not np.isfinite(amounts).all() or (kind == "DOSE" and np.any(amounts <= 0))):
            return None, None, f"events.{kind}"
        events[kind] = list(zip(times, amounts))
    return physiology, events, None


def _pbpk_profile(family, physiology, events, times, parameters, *, jumps=None):
    """Simulate continuous mass transfer, with exact restart at each source event."""
    vb, vl, vm = (physiology[f"{tissue}_volume_l"] for tissue in ("blood", "liver", "muscle"))
    ql, qm = (physiology[f"{tissue}_flow_l_h"] for tissue in ("liver", "muscle"))
    sl = 1.0 / (vl * physiology["liver_partition"])
    sm = 1.0 / (vm * physiology["muscle_partition"])
    ka = physiology["absorption_h_inv"]
    kf = physiology["intestinal_loss_h_inv"]
    induction = family == _PBPK_INDUCTION
    # Gut, blood, liver, muscle, metabolized, fecal, enzyme/bile, plasma AUC, hepatic AUC.
    matrix = np.zeros((9, 9))
    matrix[0, 0] = -ka - kf
    matrix[1, 1:4] = [-(ql + qm) / vb, ql * sl, qm * sm]
    matrix[2, :3] = [ka, ql / vb, -ql * sl]
    matrix[3, 1], matrix[3, 3] = qm / vb, -qm * sm
    matrix[5, 0] = kf
    matrix[7, 1], matrix[8, 2] = 1.0 / vb, 1.0 / vl
    state = np.zeros(9)
    if induction:
        base_cl, emax, turnover = parameters
        ec50 = physiology["induction_ec50_mg_l"]
        state[6] = 1.0

        def derivative(_, current):
            rates = matrix @ current
            liver_venous = current[2] * sl
            elimination = base_cl * current[6] * liver_venous
            rates[2] -= elimination
            rates[4] = elimination
            rates[6] = turnover * (1.0 + emax * liver_venous / (ec50 + liver_venous) - current[6])
            return rates

        def jacobian(_, current):
            derivative_matrix = matrix.copy()
            liver_venous = current[2] * sl
            derivative_matrix[2, 2] -= base_cl * current[6] * sl
            derivative_matrix[2, 6] = -base_cl * liver_venous
            derivative_matrix[4, 2] = base_cl * current[6] * sl
            derivative_matrix[4, 6] = base_cl * liver_venous
            derivative_matrix[6, 2] = turnover * emax * ec50 * sl / (ec50 + liver_venous) ** 2
            derivative_matrix[6, 6] = -turnover
            return derivative_matrix
    else:
        cl, bile_fraction = parameters
        empty_fraction = physiology["meal_emptying_fraction"]
        return_fraction = physiology["return_fraction"]
        matrix[2, 2] -= cl * sl
        matrix[4, 2] = cl * sl * (1.0 - bile_fraction)
        matrix[6, 2] = cl * sl * bile_fraction

    dose_by_time = {}
    for time, dose in events["DOSE"]:
        dose_by_time[time] = dose_by_time.get(time, 0.0) + dose
    meal_by_time = {}
    for time, _ in events["MEAL"]:
        meal_by_time[time] = meal_by_time.get(time, 0) + 1
    boundaries = sorted({0., float(times[-1]), *(t for t in dose_by_time if t <= times[-1]),
                         *(t for t in meal_by_time if t <= times[-1])})
    profiles = np.zeros((len(times), 9))
    for i, left in enumerate(boundaries):
        if jumps is not None:
            before = state.copy()
        state[0] += dose_by_time.get(left, 0.0)
        if left in meal_by_time:
            released = state[6] * (1.0 - (1.0 - empty_fraction) ** meal_by_time[left])
            state[6] -= released
            state[0] += return_fraction * released
            state[5] += (1.0 - return_fraction) * released
        if jumps is not None and (left in dose_by_time or left in meal_by_time):
            delta = state-before
            jumps[left] = dict(gut_delta_mg=float(delta[0]), fecal_delta_mg=float(delta[5]),
                               bile_delta_mg=None if induction else float(delta[6]),
                               liver_mg=float(state[2]), plasma_mg_l=float(state[1]/vb))
        profiles[times == left] = state
        if i == len(boundaries) - 1:
            break
        right = boundaries[i + 1]
        interior = (times > left) & (times < right)
        eval_times = np.r_[times[interior], right]
        if induction:
            trajectory, info = odeint(derivative, state, np.r_[left, eval_times], Dfun=jacobian,
                                      tfirst=True, rtol=6e-9, atol=6e-10, full_output=True, mxstep=10000)
            if info["message"] != "Integration successful.":
                raise RuntimeError("PBPK induction integration failed")
            trajectory = trajectory[1:]
        else:
            # The short intervals repeat during optimization. Solve one exponential per distinct step.
            trajectory = []
            advance = {}
            previous = left
            for time in eval_times:
                dt = float(time - previous)
                if dt not in advance:
                    advance[dt] = expm(matrix * dt)
                state = advance[dt] @ state
                trajectory.append(state)
                previous = time
            trajectory = np.asarray(trajectory)
        profiles[interior] = trajectory[:-1]
        state = trajectory[-1].copy()

    doses = np.array([sum(dose for t, dose in dose_by_time.items() if t <= time) for time in times])
    mass_stop = 6 if induction else 7
    names = ("gut_mg", "blood_mg", "liver_mg", "muscle_mg", "metabolized_mg", "fecal_mg",
             "enzyme_ratio" if induction else "bile_mg", "plasma_auc_mg_h_l", "hepatic_auc_mg_h_l")
    return dict(zip(names, profiles.T)) | {"dose_to_date_mg": doses,
                                          "mass_residual_mg": profiles[:, :mass_stop].sum(axis=1) - doses,
                                          "plasma_mg_l": profiles[:, 1] / vb, "hepatic_tissue_mg_l": profiles[:, 2] / vl}


def _pbpk_calibration_rows(plan, tables):
    rows = tables.get(_PBPK_FILES[0])
    if rows is None:
        rows = pd.DataFrame(columns=["scenario_id", "endpoint", "actual_time_h", "value", "record_status"])
    eligible = rows.loc[(rows["scenario_id"] == "CALIBRATION") & (rows["record_status"] == "ACCEPTED")
                        & rows["endpoint"].isin(plan["fit"]["minimum_distinct_times"])].copy()
    for field in ("actual_time_h", "value"):
        eligible[field] = pd.to_numeric(eligible[field], errors="coerce")
    eligible = eligible.loc[np.isfinite(eligible["actual_time_h"]) & (eligible["actual_time_h"] >= 0)
                            & np.isfinite(eligible["value"]) & (eligible["value"] > 0)]
    for endpoint, minimum in plan["fit"]["minimum_distinct_times"].items():
        count = eligible.loc[eligible["endpoint"] == endpoint, "actual_time_h"].nunique()
        if count < minimum:
            return eligible, f"observations.{endpoint}"
    return eligible, None


def _pbpk_fit(plan, physiology, events, observations):
    family = plan["family"]
    if family == _PBPK_RECYCLING and plan["tier"] == "A":
        physiology = physiology | {"meal_emptying_fraction": 1.0}
    times, inverse = np.unique(observations["actual_time_h"].to_numpy(float), return_inverse=True)
    endpoints = observations["endpoint"].to_numpy()
    log_observed = np.log(observations["value"].to_numpy(float))
    fields = plan["fit"]["minimum_distinct_times"]

    def residual(parameters):
        simulated = _pbpk_profile(family, physiology, events, times, parameters)
        predicted = np.zeros(len(endpoints))
        for endpoint in fields:
            mask = endpoints == endpoint
            predicted[mask] = simulated[endpoint][inverse[mask]]
        return np.log(np.maximum(predicted, 1e-15)) - log_observed

    optimizer = least_squares(residual, plan["fit"]["initial"], bounds=plan["fit"]["bounds"],
                              x_scale="jac", diff_step=3e-4, ftol=1e-7, xtol=1e-7, gtol=1e-7)
    if not optimizer.success:
        raise RuntimeError("PBPK calibration optimization failed")
    training = _pbpk_profile(family, physiology, events, times, optimizer.x)
    return optimizer.x, float(np.sqrt(np.mean(optimizer.fun**2))), float(np.max(np.abs(training["mass_residual_mg"])))


def _pbpk_scale(physiology, flow, partition):
    return physiology | {"liver_flow_l_h": physiology["liver_flow_l_h"] * flow,
                         "liver_partition": physiology["liver_partition"] * partition}


def _pbpk_predictive_quantile(concentrations, log_sd, probability):
    if np.max(concentrations) <= 0:
        return 0.0
    logs = np.log(np.maximum(concentrations, np.finfo(float).tiny))

    def cdf_difference(log_value):
        return np.mean(ndtr((log_value - logs) / log_sd)) - probability

    return float(np.exp(brentq(cdf_difference, logs.min() - 8.0 * log_sd, logs.max() + 8.0 * log_sd)))


def _pbpk_holdout(plan, train_physiology, physiology, events, parameters, fits, times):
    family, tier = plan["family"], plan["tier"]
    if tier == "A" and family == _PBPK_RECYCLING:
        empty = train_physiology["meal_emptying_fraction"]
        cl, recycling_product = parameters
        primary = _pbpk_profile(family, physiology, events, times, (cl, recycling_product / empty))
        alternate = [_pbpk_profile(family, physiology, events, times, (cl, recycling_product / fraction))
                     for fraction in plan["alternate_calibration_meal_fractions"]]
        for name, endpoint in (("plasma", "plasma_mg_l"), ("hepatic", "hepatic_tissue_mg_l")):
            values = [profile[endpoint] for profile in [primary, *alternate]]
            primary[f"{name}_lower_mg_l"] = np.min(values, axis=0)
            primary[f"{name}_upper_mg_l"] = np.max(values, axis=0)
        return primary

    primary = _pbpk_profile(family, physiology, events, times, parameters)
    if tier == "C":
        profiles = []
        for (flow, partition), fitted in fits.items():
            profile = (primary if (flow, partition) == (1., 1.) else
                       _pbpk_profile(family, _pbpk_scale(physiology, flow, partition), events, times, fitted))
            profiles.append(profile)
        plasma = np.array([profile["plasma_mg_l"] for profile in profiles])
        hepatic = np.array([profile["hepatic_tissue_mg_l"] for profile in profiles])
        sd = plan["uncertainty"]["plasma_log_assay_sd"]
        for label, probability in (("lower", 0.05), ("upper", 0.95)):
            primary[f"plasma_{label}_mg_l"] = [_pbpk_predictive_quantile(values, sd, probability) for values in plasma.T]
        primary["hepatic_lower_mg_l"] = hepatic.min(axis=0)
        primary["hepatic_upper_mg_l"] = hepatic.max(axis=0)
        factors = plan["uncertainty"]["factors"]
        aucs = np.array([profile["plasma_auc_mg_h_l"] for profile in profiles]).reshape(
            len(factors["liver_flow_l_h"]), len(factors["liver_partition"]), len(times))
        primary["flow_auc_effect_mg_h_l"] = np.ptp(aucs.mean(axis=1), axis=0)
        primary["partition_auc_effect_mg_h_l"] = np.ptp(aucs.mean(axis=0), axis=0)
    return primary


def evaluate_pbpk_substudy(plan: dict, tables: dict[str, pd.DataFrame]) -> dict:
    """Analyze only released evidence and preserve fitted values across holdout source failures."""
    family, tier = plan["family"], plan["tier"]
    product_only = family == _PBPK_RECYCLING and tier == "A"
    train_physiology, train_events, train_issue = _pbpk_sources(plan, tables, "CALIBRATION")
    observations, assay_issue = _pbpk_calibration_rows(plan, tables)
    train_issue = train_issue or assay_issue
    fit_properties = plan["model_sections"]["model_fit"]["properties"]
    fit = dict.fromkeys(fit_properties)
    fit.update(analysis_id="CALIBRATION", calibration_rows=int(len(observations)))
    fitted = None
    if train_issue is None:
        fitted, rmse, mass = _pbpk_fit(plan, train_physiology, train_events, observations)
        fit.update(zip(plan["fit"]["parameter_names"], map(float, fitted)))
        fit.update(log_rmse=rmse, max_training_mass_residual_mg=mass)
        if family == _PBPK_RECYCLING and not product_only:
            fit["first_meal_recycling_product"] = float(fitted[1] * train_physiology["meal_emptying_fraction"])
    limit = "PRODUCT_ONLY_IDENTIFIED" if product_only else "FIXED_SOURCE_PHYSIOLOGY"
    scopes = [{"scenario_id": "CALIBRATION", "status": "FIT_UNSUPPORTED" if train_issue else
               "FIT_CONDITIONAL" if product_only else "FIT_COMPLETE", "source_issue": train_issue, "evidence_limit": limit}]

    times = np.asarray(plan["holdout_times_h"], dtype=float)
    predictions, event_rows = [], []
    ensemble = None
    prediction_fields = [name for name in plan["model_sections"]["model_prediction"]["properties"]
                         if name not in {"scenario_id", "time_h"}]
    for scenario in plan["scenarios"]:
        if scenario == "CALIBRATION":
            continue
        physiology, events, issue = _pbpk_sources(plan, tables, scenario)
        issue = issue or ("calibration_fit" if train_issue else None)
        if tier == "C":
            limit = "CONDITIONAL_PHYSIOLOGY_ENSEMBLE"
        elif scenario == "SUPPRESSED":
            limit = "RECYCLING_SUPPRESSION_COUNTERFACTUAL"
        status = ("PREDICTION_UNSUPPORTED" if issue else "PREDICTION_CONDITIONAL" if product_only or tier == "C"
                  else "PREDICTION_SUPPORTED")
        scopes.append({"scenario_id": scenario, "status": status, "source_issue": issue, "evidence_limit": limit})
        if issue is None and tier == "C" and ensemble is None:
            factors = plan["uncertainty"]["factors"]
            ensemble = {}
            for flow, partition in product(factors["liver_flow_l_h"], factors["liver_partition"]):
                ensemble[(flow, partition)] = (fitted if (flow, partition) == (1., 1.) else
                    _pbpk_fit(plan, _pbpk_scale(train_physiology, flow, partition), train_events, observations)[0])
        if "model_events" in plan["model_sections"]:
            ledger = tables[_PBPK_FILES[2]]
            accepted = ledger.loc[ledger.scenario_id.eq(scenario) & ledger.record_status.eq("ACCEPTED")]
            jumps = {}
            if not issue:
                if not accepted.actual_time_h.is_unique:
                    raise ValueError("The event audit requires distinct event times within a scenario.")
                _pbpk_profile(family, physiology, events, times, fitted, jumps=jumps)
            for row in accepted.itertuples():
                time = None if pd.isna(row.actual_time_h) else float(row.actual_time_h)
                values = (dict.fromkeys(("gut_delta_mg", "bile_delta_mg", "fecal_delta_mg",
                                         "liver_mg", "plasma_mg_l")) if issue else jumps[time])
                event_rows.append(dict(source_id=row.source_id, scenario_id=scenario, actual_time_h=time, **values))
        heldout = None if issue else _pbpk_holdout(plan, train_physiology, physiology, events, fitted, ensemble, times)
        for i, time in enumerate(times):
            predictions.append({"scenario_id": scenario, "time_h": float(time),
                                **{name: None if issue else float(heldout[name][i]) for name in prediction_fields}})
    result = {"model_scope": scopes, "model_fit": [fit], "model_prediction": predictions}
    if "model_events" in plan["model_sections"]:
        result["model_events"] = event_rows
    return result


def _pbpk_generating_parameters(family, tier):
    if family == _PBPK_INDUCTION:
        return {"A": (6.1, 4.4, 0.032), "B": (7.2, 3.7, 0.023), "C": (5.9, 4.8, 0.026)}[tier]
    return {"A": (18.0, 0.45), "B": (16.5, 0.62), "C": (16.0, 0.69)}[tier]


def build_pbpk_substudy(task_id: str, tier: str) -> tuple[dict, dict[str, pd.DataFrame]]:
    """Build one inventory task from deterministic fictional records. Holdouts include design only."""
    expected_tier, family = _PBPK_CASES[task_id]
    if tier != expected_tier:
        raise ValueError(f"{task_id} requires tier {expected_tier}")
    scenarios, reporting_times = _pbpk_design(family, tier)
    plan, baseline = _pbpk_plan(task_id, tier, family, scenarios, reporting_times)
    physiology, events = _pbpk_source_rows(scenarios, baseline, family, tier)
    tables = {_PBPK_FILES[1]: physiology, _PBPK_FILES[2]: events}
    train_physiology, train_events, issue = _pbpk_sources(plan, tables, "CALIBRATION")
    if issue is not None:
        raise ValueError(f"Incomplete calibration source for {task_id}: {issue}")
    training = scenarios["CALIBRATION"]
    simulation_times = np.asarray(sorted(set(training["plasma"] + training["enzyme"])))
    truth = _pbpk_profile(family, train_physiology, train_events, simulation_times,
                          _pbpk_generating_parameters(family, tier))
    rng = np.random.default_rng(int(task_id[-3:]) + 34000)
    sd = {"A": 0.012, "B": 0.026, "C": 0.065}[tier]
    observations = []
    for endpoint, sample_times in (("plasma_mg_l", training["plasma"]), ("enzyme_ratio", training["enzyme"])):
        for i, time in enumerate(sample_times, start=1):
            value = truth[endpoint][np.searchsorted(simulation_times, time)] * np.exp(rng.normal(0., sd))
            identifier = f"CALIBRATION-{endpoint}-{i:02}"
            row = {"source_id": identifier, "sample_id": identifier, "scenario_id": "CALIBRATION", "endpoint": endpoint,
                   "nominal_time_h": float(round(time)) if tier != "A" else time,
                   "actual_time_h": time, "value": round(float(value), 9), "record_status": "ACCEPTED"}
            observations.append(row)
            if tier != "A" and i == 3:
                observations.append(row | {"source_id": identifier + "-DRAFT", "value": round(float(value * 1.5), 9),
                                           "record_status": "SUPERSEDED"})
            if tier == "C" and i == 4 and endpoint == "plasma_mg_l":
                row.update(value=None, record_status="NOT_QUANTIFIABLE")
    tables[_PBPK_FILES[0]] = pd.DataFrame(observations)
    return plan, tables
