"""Stochastic comparisons for prospective trial evidence only."""

import math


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


def check_stochastic_table(group, evidence):
    """Check coherent counts and paired statements independently of replay equality."""
    name = group["evidence"]
    keys = group["keys"]
    rows = group["rows"]

    def index(table):
        return {tuple(r[k] for k in keys): r for r in table}

    actual = index(evidence[name])
    if len(actual) != len(evidence[name]) or actual.keys() != index(rows).keys():
        return False
    totals = {}
    for expected in rows:
        key = tuple(expected[k] for k in keys)
        r = actual[key]
        field = "count" if name == "trial_selection" else "value"
        val, se = r[field], r["mcse"]
        if expected[field] is None:
            if val is not None or se is not None:
                return False
            continue
        if name == "trial_selection":
            mode, endpoint, choice = key
            if not selection_matches(val, se, expected["count"]):
                return False
            if mode == "STRESS" and endpoint == "LATENT" and val != actual["UNCERTAIN", endpoint, choice]["count"]:
                return False
            totals[mode, endpoint] = totals.get((mode, endpoint), 0) + val
        elif name == "trial_rates":
            mode, mg, metric = key
            if not rate_matches(val, se, expected["value"], expected["mcse"]):
                return False
            if metric == "loss16" and val < actual[mode, mg, "loss8"]["value"]:
                return False
            if mode == "STRESS":
                delta = val-actual["UNCERTAIN", mg, metric]["value"]
                if ((metric == "missed" and delta != 0) or (metric == "response" and delta > 0)
                        or (metric in ("loss8", "loss16", "toxicity") and delta < 0)):
                    return False
        elif key == ("null_family",):
            if (type(val) not in (int, float) or se is not None or not math.isclose(
                    val, expected["value"], abs_tol=1e-6*(1+abs(expected["value"])), rel_tol=0)):
                return False
        else:
            if not rate_matches(val, se, expected["value"], expected["mcse"], paired=True):
                return False
            if key[0] == "select_NONE":
                raw = {a["scenario"]: a["count"]/20000 for a in evidence["trial_selection"]
                       if a["endpoint"] == "PRIMARY" and a["choice"] == "NONE"}
            else:
                raw = {a["scenario"]: a["value"] for a in evidence["trial_rates"]
                       if a["quantity"] == "loss16" and a["mg"] == int(key[0].split("_")[1])}
            if abs(val - (raw["STRESS"] - raw["UNCERTAIN"])) > 1e-6:
                return False
    return all(count == 20000 for count in totals.values())
