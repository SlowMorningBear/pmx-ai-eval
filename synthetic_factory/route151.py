"""Observed route-specific exposure and partial identification of ADA risk."""
import csv
from collections import defaultdict
from math import exp, isfinite, log, sqrt
from statistics import mean, median, variance

from scipy.integrate import quad
from scipy.stats import t as route_t


def _route_bridge(qualification, pairs):
    out = dict(analyte="ANTIBODY", status="MISSING", pairs=0, passing=0,
               low_pass=0, mid_pass=0, high_pass=0, factor=None, max_pct=None)
    if not qualification or not pairs:
        return out
    out["status"] = "FAILED"
    if len(qualification) != 1 or qualification[0]["status"] != "RELEASED":
        return out
    release = qualification[0]
    if not release["panel"].strip() or not any(row["panel"] == release["panel"] for row in pairs):
        return out
    out["pairs"] = len(pairs)
    levels = {"LOW": [], "MID": [], "HIGH": []}
    seen = set()
    try:
        factor = float(release["factor"])
        if not isfinite(factor) or factor <= 0:
            return out
        out["factor"] = factor
        for row in pairs:
            iv, raw = float(row["iv"]), float(row["sc"])
            sc = factor*raw
            if (not row["pair"].strip() or row["pair"] in seen or row["panel"] != release["panel"]
                    or not all(isfinite(x) and x > 0 for x in (iv, raw, sc))):
                return out
            seen.add(row["pair"])
            levels[row["level"]].append(200*abs(sc-iv)/(sc+iv))
    except (KeyError, TypeError, ValueError):
        return out
    if len(pairs) < 30 or any(len(values) < 10 for values in levels.values()):
        return out
    passed = True
    for level, values in levels.items():
        n = sum(x <= 20+1e-12 for x in values)
        out[level.lower()+"_pass"] = n
        out["passing"] += n
        passed &= n >= .70*len(values)
    out.update(factor=factor, max_pct=max(max(values) for values in levels.values() if values))
    if passed and out["passing"] >= .8*len(pairs):
        out["status"] = "QUALIFIED"
    return out


def _route_exposure(points):
    positive = [h for h, values in points.items() if h > 0 and any(y is not None and y > 0 for y in values)]
    first = min(positive, default=float("inf"))
    curve = []
    for h, values in sorted(points.items()):
        used = [v if v is not None else 0. for v in values if v is not None or h < first]
        if used:
            curve.append((h, mean(used)))
    peak = [(h, x) for h, x in curve if 0 < h <= 336 and x > 0]
    tmax, cmax = max(peak, key=lambda r: r[1], default=(None, None))
    if not curve or curve[0][0] != 0 or max(positive, default=0) < 336:
        return None, cmax, tmax
    auc = 0.
    for (t0, a), (t1, b) in zip(curve, curve[1:]):
        if t0 >= 336:
            break

        def value(t):
            u = (t-t0)/(t1-t0)
            return a*exp(u*log(b/a)) if 0 < b < a else a+u*(b-a)
        auc += quad(value, t0, min(t1, 336))[0]
    return auc, cmax, tmax


def _route_compare(rows, bridge, endpoint):
    flag = "auc_eligible" if endpoint == "auc" else "peak_eligible"
    iv, sc = [[log(row[endpoint]) for row in rows if row[flag] and row["route"] == arm]
              for arm in ("IV", "SC")]
    out = dict(endpoint=endpoint, n_iv=len(iv), n_sc=len(sc), status="NO_BRIDGE",
               ratio=None, lower=None, upper=None, df=None, absolute_f="NOT_IDENTIFIED")
    if bridge["status"] != "QUALIFIED":
        return out
    out["status"] = "INSUFFICIENT"
    if min(len(iv), len(sc)) < 2:
        return out
    a, b = variance(iv)/len(iv), variance(sc)/len(sc)
    if a+b <= 0:
        return out
    df = (a+b)**2/(a*a/(len(iv)-1)+b*b/(len(sc)-1))
    diff = mean(sc)-mean(iv)+log(bridge["factor"])
    span = float(route_t.ppf(.95, df))*sqrt(a+b)
    out.update(status="ESTIMATED", ratio=exp(diff), lower=exp(diff-span), upper=exp(diff+span), df=df)
    return out


def route151_evidence(workspace):
    def read(name):
        path = workspace/"data/route151"/(name+".csv")
        if not path.exists() and name in ("bridge", "qualification"):
            return []
        with path.open(newline="") as f:
            return list(csv.DictReader(f))

    def keyed(rows, *fields):
        table = {tuple(r[k] for k in fields): r for r in rows}
        if len(table) != len(rows):
            raise ValueError("Duplicate route study key")
        return table

    people = keyed(read("participants"), "subject")
    doses = keyed(read("administrations"), "subject", "cycle")
    specimens = keyed(read("pk"), "record")
    assays = keyed(read("ada"), "subject", "visit")
    revisions = {}
    for edit in sorted(read("corrections"), key=lambda r: r["date"]):
        if edit["authorized"] == "Y":
            row = specimens[edit["record"],]
            if row["subject"] != edit["subject"] or edit["field"] not in ("clock_h", "disposition"):
                raise ValueError("Invalid PK correction")
            row[edit["field"]] = edit["value"]
            revisions[edit["record"]] = edit["date"]

    pk = defaultdict(list)
    for row in specimens.values():
        pk[row["subject"]].append(row)
    samples, profiles, summaries, markers, risks = [], [], [], [], []
    groups = defaultdict(list)
    status = {}
    windows = {"W3": (504, 48), "W6": (1008, 72), "W12": (2016, 96)}
    for (sid,), person in sorted(people.items()):
        cohort, route = person["cohort"], person["route"]
        one, two = doses[sid, "1"], doses[sid, "2"]
        start, next_start = float(one["start_h"]), float(two["start_h"])
        first_mg = float(one["amount_mg"])
        match = (one["route"] == two["route"] == route and
                 all(s["pipeline"] == route for s in pk[sid]))
        full = match and first_mg == float(person["planned_mg"])
        points, predose = defaultdict(list), []
        for s in sorted(pk[sid], key=lambda r: r["record"]):
            clock = float(s["clock_h"])
            key = s["record"]
            scale = {"ng/mL": .001, "ug/mL": 1.}[s["unit"]]
            y = None if s["blq"] == "1" else float(s["concentration"])*scale
            action = "BLQ" if y is None else "QUANTIFIED"
            if s["disposition"] == "REJECT":
                action = "REJECT"
            elif s["cycle"] == "2":
                if float(two["amount_mg"]) <= 0:
                    action = "NO_DOSE"
                elif not -12 <= clock-next_start <= 0:
                    action = "OUTSIDE"
                else:
                    predose.append((clock, key, y))
            elif start <= clock < next_start:
                points[clock-start].append(y)
            else:
                action = "OUTSIDE"
            samples.append(dict(record=key, subject=sid, clock_h=clock, native=y,
                                action=action, revision=revisions.get(key)))
        auc, peak, tmax = _route_exposure(points if match else {})
        primary = cohort == "RANDOMIZED" and full
        profiles.append(dict(subject=sid, cohort=cohort, route=route, full=full, auc=auc, cmax=peak,
                             tmax=tmax, predose2=max(predose)[2] if match and predose else None,
                             auc_eligible=primary and auc is not None, peak_eligible=primary and peak is not None))
        groups[cohort, route].append(profiles[-1])
        for visit in ["BASE", *windows]:
            assay = assays[sid, visit]
            decision = assay["result"]
            if decision != "MISSING":
                h = float(assay["clock_h"])-start
                inside = (-48 <= h < 0 if visit == "BASE" else
                          abs(h-windows[visit][0]) <= windows[visit][1])
                if not inside:
                    decision = "OUTSIDE"
                elif assay["drug_interference"] == "1":
                    decision = "INTERFERENCE"
            markers.append(dict(subject=sid, record=assay["record"], visit=visit, status=decision))
            status[sid, visit] = decision
        follow = [status[sid, v] for v in windows]
        status[sid, "ANY"] = ("POS" if "POS" in follow else "NEG" if set(follow) == {"NEG"} else "UNKNOWN")

    for (cohort, route), group in sorted(groups.items()):
        times = [r["tmax"] for r in group if r["tmax"] is not None]
        summary = dict(cohort=cohort, route=route, assigned=len(group), fully_dosed=sum(r["full"] for r in group),
                       median_tmax=median(times) if times else None, late=sum(t > 168 for t in times))
        for field in ("auc", "cmax", "predose2"):
            values = [log(r[field]) for r in group if r[field] is not None]
            summary["n_"+field] = len(values)
            summary["gm_"+field] = exp(mean(values)) if values else None
        summaries.append(summary)
        ids = [r["subject"] for r in group]
        base = [status[s, "BASE"] for s in ids]
        eligible = [s for s in ids if status[s, "BASE"] == "NEG" and float(doses[s, "1"]["amount_mg"]) > 0]
        n = len(eligible)
        for visit in [*windows, "ANY"]:
            values = [status[s, visit] for s in eligible]
            positive = values.count("POS")
            valid = positive+values.count("NEG")
            risks.append(dict(cohort=cohort, route=route, visit=visit, baseline_pos=base.count("POS"),
                              baseline_unknown=sum(v not in ("POS", "NEG") for v in base), eligible=n,
                              valid=valid, positives=positive, unknown=n-valid,
                              observed=positive/valid if valid else None, lower=positive/n if n else None,
                              upper=(positive+n-valid)/n if n else None))
    bridge = _route_bridge(read("qualification"), read("bridge"))
    return dict(route_samples=samples, route_profiles=profiles, route_summary=summaries,
                route_bridge=[bridge], route_compare=[_route_compare(profiles, bridge, k) for k in ("auc", "cmax")],
                route_ada=markers, route_risk=risks)
