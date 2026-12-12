"""Conditional mean exposure calculations for prospective trials."""

import math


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
