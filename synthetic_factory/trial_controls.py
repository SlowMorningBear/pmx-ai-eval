"""Evaluator-only falsifying changes and pre-release equivalence checks."""

import math
from pathlib import Path

import pandas as pd


def revise_trial(folder, change):
    """Modify only a staged copy of the public panel, keeping the historical task fixed."""
    folder = Path(folder)
    if change == "break_dependence":
        path = folder / "outcomes.csv.gz"
        panel = pd.read_csv(path, dtype={"auc_h_ng_ml": str})
        for _, group in panel.groupby("auc_h_ng_ml"):
            ordered = group.sort_values("subject")
            total = int(ordered.toxicity.sum())
            both = round(total * int(ordered.response.sum()) / len(ordered))
            rows = list(ordered[ordered.response == 1].index[:both])
            rows += list(ordered[ordered.response == 0].index[:total-both])
            panel.loc[group.index, "toxicity"] = 0
            panel.loc[rows, "toxicity"] = 1
        panel.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})
    elif change == "inflate_validation":
        path = folder / "crossover.csv"
        rows = pd.read_csv(path, dtype=str)
        valid = rows.split == "validation"
        rows.loc[valid, "test_auc_h_ng_ml"] = rows.loc[valid, "test_auc_h_ng_ml"].map(
            lambda s: format(float(s)*1.5, ".9f"))
        rows.to_csv(path, index=False)
    else:
        raise ValueError(change)


def trial_exposure(donors, support):
    """Mean exposure conditional on dosing, with a separate oral support fallback."""
    def observed(dose, values):
        n = len(values)
        return dict(mg=dose, count=n, provenance="EMPIRICAL" if n else "UNSUPPORTED",
                    mean_auc=math.fsum(values)/n if n else None)

    if "bridge" not in support:
        return [observed(mg, list(donors.get(mg, {}).values())) for mg in (160, 240, 360)]
    bridge = support["bridge"]
    if not bridge["passed"]:
        return [observed(100, list(donors.get(100, {}).values())), observed(150, [])]
    ref = observed(100, [donors[100][subject] for subject in bridge["kept"]])
    ratio = math.exp(bridge["slope"]*math.log(1.5) + .5*bridge["residual_sd"]**2)
    return [ref, dict(mg=150, count=ref["count"], provenance="HYPOTHETICAL",
                      mean_auc=ratio*ref["mean_auc"])]


def selection_matches(count, se, reference_count):
    if (type(count) is not int or not 0 <= count <= 20000
            or type(se) not in (int, float) or not math.isfinite(se) or se < 0):
        return False
    p = count / 20000
    if abs(se - math.sqrt(p*(1-p)/20000)) > .000001:
        return False

    def angle(value):
        return math.asin(math.sqrt((value+.375)/20000.75))

    return abs(angle(count) - angle(reference_count)) <= 4.5 / math.sqrt(40000)


def rate_matches(value, se, target, target_se, paired=False):
    return (all(type(x) in (int, float) and math.isfinite(x) for x in (value, se))
            and (-1 if paired else 0) <= value <= 1 and se >= 0
            and abs(value-target) <= 4.5*math.sqrt(2)*target_se + .0001
            and abs(se-target_se) <= .15*target_se + .00001)


def compare_trial_runs(reference, submitted, paired):
    """Test the simulation part of the contract on complete, already normalized receipts."""
    issues = []
    if submitted is None or set(submitted) != set(reference):
        return ["missing or unexpected scenarios"]
    for mode, expected in reference.items():
        if mode == "null":
            continue  # candidate analytic null checked separately
        actual = submitted[mode]
        if actual.keys() != expected.keys():
            issues.append(mode + "/keys")
            continue
        totals = {}
        for key, (target, target_se) in expected.items():
            p, se = actual[key]
            kind = key.split("_")[0]
            if kind in ("select", "latent"):
                count = round(p*20000)
                totals[kind] = totals.get(kind, 0) + count
                passed = abs(count-20000*p) < 1e-8 and selection_matches(count, se, round(target*20000))
            else:
                passed = rate_matches(p, se, target, target_se)
            if not passed:
                issues.append(mode+"/"+key)
            if key.startswith("loss16_") and p < actual[key.replace("loss16_", "loss8_")][0]:
                issues.append(mode+"/loss_order")
        if any(n != 20000 for n in totals.values()):
            issues.append(mode+"/total")
    if "stress" in reference and not issues:
        base, stress = submitted["uncertain"], submitted["stress"]
        for key, (p, _) in stress.items():
            delta = p - base[key][0]
            if ((key.startswith(("latent_", "missed_")) and delta != 0)
                    or (key.startswith(("loss", "toxicity_")) and delta < 0)
                    or (key.startswith("response_") and delta > 0)):
                issues.append("stress/"+key+"/invariant")
        for key, (value, se, expected, expected_se) in paired.items():
            if (abs(stress[key][0]-base[key][0]-value) > 1e-6
                    or not rate_matches(value, se, expected, expected_se, paired=True)):
                issues.append("stress/"+key+"/paired")
        if set(paired) != {"loss16_100", "loss16_150", "select_NONE"}:
            issues.append("stress/paired_keys")
    return issues
