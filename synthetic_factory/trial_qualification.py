"""Qualification from submitted trial inputs. No access to generator parameters."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, roots_hermitenorm


def trial_joint(x):
    u, weights = roots_hermitenorm(80)
    weights /= weights.sum()
    p = expit(-.15 + 1.45*x + .55*u)
    q = expit(-2.30 + .85*x + .65*u)
    return np.array([(1-p)*(1-q), (1-p)*q, p*(1-q), p*q]) @ weights


def check_outcome(data, task, target):
    case = task[-3:]
    if (len(data) != 60000 or data.isna().any().any() or not data.subject.is_unique
            or not data.subject.str.fullmatch(f"V{case}-[0-9]{{5}}").all()
            or not data.panel.eq(f"OUT-{case}").all() or not data.task.eq(task).all()
            or not data[["response", "toxicity"]].isin([0, 1]).all().all()
            or not (data.auc_h_ng_ml > 0).all()):
        return {"passed": False}
    levels = np.log(data.auc_h_ng_ml.to_numpy()/target)
    rows = []
    for x in range(-2, 3):
        block = data.loc[np.isclose(levels, x, atol=1e-9, rtol=0)]
        if len(block) != 12000:
            return {"passed": False}
        codes = 2*block.response.to_numpy(dtype=int) + block.toxicity.to_numpy(dtype=int)
        cells = np.bincount(codes, minlength=4)/len(block)
        joint = trial_joint(x)
        score = (np.array([0, 0, 1, 1]) - joint[2:].sum()) * (
            np.array([0, 1, 0, 1]) - joint[[1, 3]].sum())
        expectation = float(joint @ score)
        rows.append(dict(level=x, max_cell_error=float(abs(cells-joint).max()),
                         dependence=float(cells @ score), expectation=expectation,
                         variance=float(joint @ (score-expectation)**2)))
    mean = lambda field: float(np.mean([row[field] for row in rows]))
    observed, expected = mean("dependence"), mean("expectation")
    se = (mean("variance") / len(data))**.5
    ok = max(r["max_cell_error"] for r in rows) <= .025 and abs(observed-expected) <= 4*se
    return dict(passed=ok, dependence=observed, expected=expected, se=se, levels=rows)


def check_bridge(data, metadata, donors):
    required = dict(task="d8_tierc_200", analyte="same_synthetic_parent", formulation="same_oral",
                    assay="plasma_ng_ml", lloq_ng_ml=.5, auc_unit="h*ng/mL",
                    window_h=[0, 24], integration="actual_linear_up_log_down",
                    complete_windows=True, full_washout=True, adjudication="same_as_primary")
    if (not isinstance(metadata, dict) or any(metadata.get(k) != v for k, v in required.items())
            or metadata["complete_windows"] is not True or metadata["full_washout"] is not True
            or len(data) != 400 or data.isna().any().any() or not data.subject.is_unique
            or not data.subject.str.fullmatch("B200-[0-9]{3}").all() or not data.ref_mg.eq(100).all()
            or not data.ref_auc_h_ng_ml.gt(0).all() or not data.test_auc_h_ng_ml.gt(0).all()):
        return {"passed": False}
    for dose, n in [(75, 120), (125, 120), (150, 160)]:
        arm = data[data.test_mg == dose]
        if (len(arm) != n or not arm.split.eq("validation" if dose == 150 else "calibration").all()
                or arm.sequence.value_counts().to_dict() != {"RT": n//2, "TR": n//2}):
            return {"passed": False}
    cal = data.split.eq("calibration")
    x = np.log(data.test_mg/100)
    y = np.log(data.test_auc_h_ng_ml/data.ref_auc_h_ng_ml)
    if not np.isfinite(y).all():
        return {"passed": False}
    ss = float(x[cal] @ x[cal])
    slope = float(x[cal] @ y[cal])/ss
    residual = y - slope*x
    sd = float(np.sqrt((residual[cal]**2).sum()/(cal.sum()-1)))
    if slope <= 0 or sd <= 1e-12:
        return {"passed": False}
    bias = float(residual[~cal].mean())
    rmse = float(np.sqrt((residual[~cal]**2).mean()))
    coverage = float((abs(residual[~cal]) <= 1.6448536269514722*sd).mean())
    low, high = data.ref_auc_h_ng_ml[cal].agg(["min", "max"])
    kept = sorted(k for k, auc in donors.items() if low <= auc <= high)
    fraction = len(kept)/len(donors) if donors else 0.
    passed = (abs(bias) <= .05 and rmse <= .22 and .80 <= coverage <= .98
              and fraction >= .90 and len(kept) >= 100)
    return dict(passed=passed, slope=slope, residual_sd=sd, slope_se=sd/ss**.5,
                bias=bias, rmse=rmse, coverage=coverage, lower=float(low), upper=float(high),
                kept=kept, excluded=sorted(set(donors)-set(kept)), fraction=fraction)


def qualify_trial(workspace, task, donors):
    """Donors maps prescribed mg to eligible, keyed first-window AUC values."""
    folder = Path(workspace) / "data/trial"
    oral = task == "d8_tierc_200"
    if not oral and task != "d8_tierc_199":
        raise ValueError(task)
    result = {"reasons": []}
    reasons = result["reasons"]
    if any(len(donors.get(d, {})) < 100 for d in ([100] if oral else [160, 240, 360])):
        reasons.append("INSUFFICIENT_ARM_SUPPORT")
    if oral:
        try:
            table = pd.read_csv(folder / "crossover.csv")
            source = json.loads((folder / "crossover_source.json").read_text())
            result["bridge"] = check_bridge(table, source, donors.get(100, {}))
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            result["bridge"] = {"passed": False}
        if not result["bridge"]["passed"]:
            reasons.append("BRIDGE_UNSUPPORTED")
    try:
        panel = pd.read_csv(folder / "outcomes.csv.gz")
        result["outcome"] = check_outcome(panel, task, 12000 if oral else 8400000)
    except (OSError, EOFError, ValueError, KeyError, TypeError, AttributeError):
        result["outcome"] = {"passed": False}
    if not result["outcome"]["passed"]:
        reasons.append("OUTCOME_LINK_UNSUPPORTED")
    return result
