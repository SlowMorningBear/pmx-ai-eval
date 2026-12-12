"""Derive the seven prospective tables alongside the original D8 analysis."""

from synthetic_factory.domain_evidence import _assigned_population
from synthetic_factory.trial_qualification import qualify_trial
from synthetic_factory.trial_simulation import simulate_trials, rejection_table
from synthetic_factory.trial_exposure import trial_exposure
from scipy.stats import binom
import numpy as np


def trial_donors(joined, primary, assignment):
    fields = ["ASSIGNED_DOSE_LEVEL", "PRESCRIBED_DOSE_MG", "ADMINISTERED_DOSE_MG"]
    population = _assigned_population(joined, assignment, fields)
    first = primary.loc[primary.PERIOD.eq(1), ["USUBJID", "AUC_FIXED"]]
    levels = population.merge(first, on="USUBJID", validate="one_to_one")
    matched = levels[(levels.AUC_FIXED > 0)
                     & ((levels.PRESCRIBED_DOSE_MG-levels.ASSIGNED_DOSE_LEVEL).abs() <= .0100000001)
                     & ((levels.PRESCRIBED_DOSE_MG-levels.ADMINISTERED_DOSE_MG).abs() <= .0100000001)]
    return {int(dose): rows.set_index("USUBJID").AUC_FIXED.to_dict()
            for dose, rows in matched.groupby("ASSIGNED_DOSE_LEVEL")}


def trial_null(oral):
    n, arms = (150, 2) if oral else (120, 3)
    prob = binom.pmf(np.arange(n+1), n, .5)
    conditional = rejection_table(n, arms) @ prob
    return float(prob @ (1-(1-conditional)**(arms-1)))


def trial_tables(task, donors, support, result):
    oral = task == "d8_tierc_200"
    doses = [100, 150] if oral else [160, 240, 360]
    bridge, outcome = support.get("bridge", {}), support["outcome"]
    keep = set(bridge.get("kept", [])) if bridge.get("passed") else set()
    membership = [dict(subject=subject, mg=dose, in_pool=subject in keep if oral else len(pool) >= 100)
                  for dose, pool in sorted(donors.items()) for subject in sorted(pool)]
    reasons = support["reasons"]
    status = dict(task=task, arm_support="INSUFFICIENT_ARM_SUPPORT" not in reasons,
                  bridge_support=bridge.get("passed"), outcome_support=outcome["passed"],
                  selection_supported=not reasons, reasons="|".join(sorted(reasons)))
    stats = {key: outcome.get(key) for key in ("dependence", "expected", "se")}
    stats["max_cell_error"] = max((x["max_cell_error"] for x in outcome.get("levels", [])), default=None)
    if oral:
        stats.update({k: bridge.get(k) for k in ("slope", "slope_se", "residual_sd", "bias",
                                                 "rmse", "coverage", "lower", "upper", "fraction")})
    selection, rates = [], []
    for mode in (["fixed", "uncertain", "stress"] if oral else ["fixed", "uncertain"]):
        run = (result["scenarios"] or {}).get(mode, {})
        for endpoint in (["PRIMARY", "LATENT"] if oral else ["PRIMARY"]):
            kind = "select" if endpoint == "PRIMARY" else "latent"
            for dose in [*doses, "NONE"]:
                p, se = run.get(f"{kind}_{dose}", (None, None))
                selection.append(dict(scenario=mode.upper(), endpoint=endpoint, choice=str(dose),
                                      count=round(p*20000) if p is not None else None, mcse=se))
        for mg in doses:
            quantities = ["response", "toxicity"] + (["missed", "loss8", "loss16"] if oral else [])
            for quantity in quantities:
                value, se = run.get(f"{quantity}_{mg}", (None, None))
                rates.append(dict(scenario=mode.upper(), mg=mg, quantity=quantity, value=value, mcse=se))
    sensitivity = [dict(quantity="null_family", value=trial_null(oral), mcse=None)]
    if oral:
        for key in ("loss16_100", "loss16_150", "select_NONE"):
            value, se = result.get("paired_changes", {}).get(key, (None, None))
            sensitivity.append(dict(quantity=key, value=value, mcse=se))
    return dict(trial_donors=membership, trial_support=[status],
                trial_validation=[dict(quantity=k, value=v) for k, v in stats.items()],
                trial_exposure=trial_exposure(donors, support), trial_selection=selection,
                trial_rates=rates, trial_sensitivity=sensitivity)


def prospective_evidence(workspace, joined, primary, assignment, plan):
    task = plan["task_id"]
    pools = trial_donors(joined, primary, assignment)
    checks = qualify_trial(workspace, task, pools)
    return trial_tables(task, pools, checks, simulate_trials(task, pools, checks, 0))
