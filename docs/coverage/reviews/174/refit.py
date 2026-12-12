"""Recalculate aggregate trial 174 by matrix exponential and bounded minimization."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

from support import support, compare


def residual(parameters, bins, dose, limit):
    clearance, volume, ka = parameters
    generator = np.array([[-ka, 0.], [ka, -clearance/volume]])
    residuals = []
    for row in bins:
        transfer = expm(generator*row["recorded_time_h"])[1, 0]
        prediction = max(dose*1000*transfer/volume, .01*limit)
        if row["censored"]:
            residuals.append(max(0., np.log(prediction/limit)))
        else:
            residuals.append(np.log(prediction/row["quantified_median_ng_ml"]))
    return np.array(residuals)


def refit(task):
    obs = support(task)
    plan = json.loads((task/"docs/analysis_plan.json").read_text())["diagnostic"]
    dose, limit = plan["dose_mg"], plan["lloq_ng_ml"]
    train, holdout = obs["TRAIN"]["bins"], obs["HOLDOUT"]["bins"]

    def loss(theta):
        r = residual(np.exp(theta), train, dose, limit)
        return float((.04*(np.sqrt(1+(r/.2)**2)-1)).sum())

    def rmse(r):
        return float(np.sqrt(np.mean(r*r)))

    estimates = {}
    starter = [plan["starter"][k] for k in plan["candidate"]["parameter_order"]]
    estimates["heldout_starter_log_rmse"] = rmse(residual(starter, holdout, dose, limit))
    fits = {}
    for name in ("candidate", "refitted_baseline"):
        spec = plan[name]
        runs = [minimize(loss, np.log(initial), method="L-BFGS-B", bounds=np.log(spec["bounds"]).T,
                         options={"ftol": 1e-14, "gtol": 1e-9, "maxiter": 500})
                for initial in spec["initial_parameters"]]
        best = min((r for r in runs if r.success), key=lambda r: r.fun)
        fit = np.exp(best.x)
        errors = residual(fit, holdout, dose, limit)
        fits[name] = dict(parameters=fit.tolist(), loss=best.fun, converged=sum(int(r.success) for r in runs))
        estimates["heldout_"+name+"_log_rmse"] = rmse(errors)
        if name == "candidate":
            estimates["holdout_candidate_quantified_log_rmse"] = rmse(
                errors[[not row["censored"] for row in holdout]])
            estimates["training_candidate_soft_l1_loss"] = best.fun
    cl, v, ka = fits["candidate"]["parameters"]
    mirror = [cl, cl/ka, cl/v]
    grid = [dict(recorded_time_h=float(h), censored=False, quantified_median_ng_ml=1.)
            for h in np.linspace(.1, 48., 480)]
    gap = float(np.max(np.abs(residual([cl, v, ka], grid, dose, 1e-10) -
                              residual(mirror, grid, dose, 1e-10))))
    assert gap < 1e-10
    fits["equivalent_curve"] = dict(parameters=mirror, maximum_absolute_log_difference=gap)
    compare(task, obs)
    published = json.loads((task/"grader/gold_solution/solution.json").read_text())["metrics"]
    errors = {key: abs(published[key]-value) for key, value in estimates.items()}
    assert max(errors.values()) < 1e-5, errors
    return dict(estimates=estimates, fits=fits, absolute_differences=errors)


if __name__ == "__main__":
    print(json.dumps(refit(Path("tasks/d7_tierc_174")), indent=2, allow_nan=False))
