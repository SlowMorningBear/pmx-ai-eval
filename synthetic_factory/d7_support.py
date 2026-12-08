"""Fixed-Km sensitivity of the D7 single-dose saturation challenge."""

import numpy as np
import pandas as pd

from synthetic_factory.diagnostic_challenge import _d7_fit, _d7_log_residuals


_D7_KM_GRID = {"HALF_NOMINAL_KM": .5, "NOMINAL_KM": 1., "DOUBLE_NOMINAL_KM": 2.}
_D7_KM_NEAR_BEST = .001
_D7_KM_AUDIT = "SINGLE_DOSE_FIXED_KM"
_D7_KM_FIT_FIELDS = (
    "clearance_l_h", "central_volume_l", "ka_h_inv", "vmax_mg_h",
    "training_soft_l1_loss", "training_loss_delta_from_best",
    "holdout_log_rmse", "holdout_quantified_log_rmse",
)


def d7_support_contract(plan):
    """Specify the fixed grid, conditional fits and descriptive comparison."""
    if plan.get("task_id") != "d7_tierc_178":
        return {}
    nominal_km = plan["diagnostic"]["candidate"]["km_mg_l"]
    scenarios = ", ".join(f"{name} at {nominal_km * multiplier:g} mg/L"
                          for name, multiplier in _D7_KM_GRID.items())
    number = {"type": ["number", "null"], "minimum": 0}
    return {
        "km_support": {
            "dimension": "diagnostics",
            "keys": ["scenario"],
            "properties": {
                "scenario": {"enum": list(_D7_KM_GRID)},
                "km_mg_l": {"type": "number", "exclusiveMinimum": 0},
                "fit_status": {"enum": ["AGGREGATE_FIT_COMPLETE", "INSUFFICIENT_DATA",
                                        "OPTIMIZER_DID_NOT_COMPLETE"]},
                **dict.fromkeys(_D7_KM_FIT_FIELDS, number),
            },
            "relative_tolerance": dict.fromkeys(_D7_KM_FIT_FIELDS, .001),
            "absolute_tolerance": {"km_mg_l": 1e-9, "training_loss_delta_from_best": .00001,
                                   "holdout_log_rmse": .0001, "holdout_quantified_log_rmse": .0001},
            "instructions": (
                f"Report one row per fixed Km scenario, using {scenarios}. For each scenario independently "
                "refit the oral one-compartment Michaelis–Menten candidate to the same training bins using "
                "the published starts, log-parameter bounds, and soft-L1 loss. Keep Km fixed and select the "
                "converged fit with the smallest training objective. Elimination is CL0 × Km × C / (Km + C), "
                "with C in mg/L and CL0 the fitted low-concentration clearance. Report that clearance, "
                "central volume, ka, Vmax = CL0 × Km, and the selected training objective. Compute each "
                "training objective minus the smallest objective across the fixed grid if all fits are "
                "complete. Predict the original holdout bins using each training fit and report log RMSE "
                "across all bins and across quantified bins, using the diagnostic censoring and prediction "
                "floor. Use null for the quantified-only RMSE when there are no quantified holdout bins. "
                "Apply the diagnostic subject and bin minimums independently of the linear baseline's fit "
                "status. Use null for all fit fields in an incomplete scenario, including the loss delta."
            ),
        },
        "km_support_summary": {
            "dimension": "diagnostics",
            "keys": ["audit"],
            "properties": {
                "audit": {"const": _D7_KM_AUDIT},
                "near_best_count": {"type": ["integer", "null"], "minimum": 1, "maximum": len(_D7_KM_GRID)},
                "near_best_vmax_fold_range": {"type": ["number", "null"], "minimum": 1},
            },
            "relative_tolerance": {"near_best_vmax_fold_range": .001},
            "instructions": (
                f"Report one row with audit {_D7_KM_AUDIT}. Count fixed Km scenarios with a training loss "
                f"at most {_D7_KM_NEAR_BEST:g} above the best grid training loss. Divide the largest "
                "conditional Vmax among those scenarios by the smallest. "
                "Report null for both audit measures when any scenario fit is incomplete. "
                "Explain the conditional fit sensitivity and compare holdout errors across the grid. "
                "Treat the threshold as a descriptive comparison for the single-dose aggregate. "
                "Each scenario fixes Km, and the fitted Vmax depends on that assumption."
            ),
        },
    }


def _d7_km_trajectory(bin_rows):
    return pd.DataFrame(
        [(row["recorded_time_h"], row["quantified_median_ng_ml"], float(row["censored"])) for row in bin_rows],
        columns=["time", "concentration", "blq_fraction"],
        dtype=float,
    )


def d7_support_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Refit the candidate on the public fixed grid and score without holdout tuning."""
    if plan.get("task_id") != "d7_tierc_178":
        return {}

    specification = plan["diagnostic"]
    bins = diagnostics["diagnostic"]["_pk_evidence"]
    training = _d7_km_trajectory(bins["training_bins"])
    holdout = _d7_km_trajectory(bins["holdout_bins"])
    can_fit = (len(bins["population"]) >= specification["minimum_subjects"]
               and training["blq_fraction"].lt(.5).sum() >= 3 and not holdout.empty)
    quantified = holdout["blq_fraction"].lt(.5).to_numpy()
    dose, lloq = specification["dose_mg"], specification["lloq_ng_ml"]
    candidate = specification["candidate"]
    rows = []
    for scenario, multiplier in _D7_KM_GRID.items():
        km = candidate["km_mg_l"] * multiplier
        row = {"scenario": scenario, "km_mg_l": km, "fit_status": "INSUFFICIENT_DATA",
               **dict.fromkeys(_D7_KM_FIT_FIELDS)}
        rows.append(row)
        if not can_fit:
            continue
        fit = _d7_fit({**candidate, "km_mg_l": km}, training, dose, lloq, plan["mechanism"])
        if fit is None:
            row["fit_status"] = "OPTIMIZER_DID_NOT_COMPLETE"
            continue
        clearance, volume, ka = np.exp(fit.x).tolist()
        errors = _d7_log_residuals(fit.x, holdout, dose, lloq, plan["mechanism"], km_mg_l=km)
        row.update(
            fit_status="AGGREGATE_FIT_COMPLETE",
            clearance_l_h=clearance, central_volume_l=volume, ka_h_inv=ka, vmax_mg_h=clearance * km,
            training_soft_l1_loss=float(fit.cost),
            holdout_log_rmse=float(np.sqrt(np.mean(errors**2))),
            holdout_quantified_log_rmse=float(np.sqrt(np.mean(errors[quantified]**2))) if quantified.any() else None,
        )

    summary = {"audit": _D7_KM_AUDIT, "near_best_count": None, "near_best_vmax_fold_range": None}
    if all(row["fit_status"] == "AGGREGATE_FIT_COMPLETE" for row in rows):
        best_loss = min(row["training_soft_l1_loss"] for row in rows)
        for row in rows:
            row["training_loss_delta_from_best"] = row["training_soft_l1_loss"] - best_loss
        vmax = [row["vmax_mg_h"] for row in rows if row["training_loss_delta_from_best"] <= _D7_KM_NEAR_BEST]
        summary.update(near_best_count=len(vmax), near_best_vmax_fold_range=max(vmax) / min(vmax))
    return {"km_support": rows, "km_support_summary": [summary]}
