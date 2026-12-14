"""Observed, sequence-adjusted meal comparison for the independent 113 study."""
import csv
from datetime import datetime
from math import exp, log, sqrt
from statistics import mean, median, stdev

from scipy.stats import t as meal_student


def _meal_seconds(a, b):
    def read(text):
        return datetime.fromisoformat(text.replace("Z", "+00:00"))
    return int((read(a)-read(b)).total_seconds())


def _meal_screen(a, d, m, first):
    clock = d["dose_utc"]
    fed = m["observed"] == "FED"
    lead = duration = None
    checks = [
        ("ASSIGNMENT", m["observed"] == a["assigned"] ==
         {"F":"FED", "C":"FASTED"}[a["sequence"][int(a["period"])-1]]),
        ("DOSE", float(d["mg"]) == 100 and d["formulation"] == "IR-A" and d["route"] == "ORAL"),
        ("WASHOUT", a["period"] == "1" or _meal_seconds(clock, first) >= 120*3600),
        ("WATER", float(m["dose_water_ml"]) == 240 and m["restricted_water_ok"] == "1"),
        ("NEXT_FOOD", _meal_seconds(m["next_food_utc"], clock) >= 4*3600),
    ]
    if fed:
        if m["start_utc"] and m["end_utc"]:
            lead = _meal_seconds(clock, m["start_utc"])
            duration = _meal_seconds(m["end_utc"], m["start_utc"])
        checks.extend([
            ("MEAL", m["meal_type"] == "HF950" and m["fraction"] != "" and float(m["fraction"]) == 1),
            ("FED_LEAD", lead is not None and 1500 <= lead <= 2100),
            ("COMPLETION", duration is not None and 0 < duration <= min(1800, lead)),
        ])
    else:
        checks.append(("MEAL", m["meal_type"] == "NONE" and not any(m[k] for k in
                                                                     ("start_utc", "end_utc", "fraction"))))
    start = m["start_utc"] if fed else clock
    checks.append(("FAST", bool(start) and _meal_seconds(start, m["fast_start_utc"]) >= 36000))
    reason = next((k for k, ok in checks if not ok), "ELIGIBLE")
    return dict(lead_s=lead, duration_s=duration, reason=reason, eligible=reason=="ELIGIBLE")


def _meal_pk(rows, dose):
    y = {float(r["time_h"]):float(r["ng_ml"]) for r in rows if r["status"] in ("QUANTIFIED","PREDOSE_ZERO")}
    times = sorted(h for h in y if h > 0)
    peak = max(times, key=y.get) if times else None
    area = None
    if 0 in y and len(times) >= 2:
        area = 0.
        for a, b in zip([0]+times, times):
            x, z = y[a], y[b]
            area += (b-a)*((x-z)/log(x/z) if x > z > 0 else (x+z)/2)
    result = dict(AUClast=area, Cmax=y.get(peak), Tmax=peak, common_window=area is not None and 48 in times,
                  rate=None, adj_r2=None, fraction=None, half_life=None, AUCinf=None, CL_F=None, Vz_F=None,
                  tail="MISSING_TAIL")
    tail = [24, 32, 40, 48]
    if area is None or peak >= 24 or not all(t in times for t in tail):
        return result
    logs = [log(y[t]) for t in tail]
    center = mean(logs)
    ss = sum((v-center)**2 for v in logs)
    slope = sum((t-36)*(v-center) for t,v in zip(tail,logs))/320
    adj = 1-1.5*(1-slope*slope*320/ss) if ss else None
    result.update(adj_r2=adj, tail="POOR_FIT")
    if slope >= 0 or adj is None or adj < .90:
        return result
    rate = -slope
    auc = area+y[48]/rate
    fraction = (auc-area)/auc
    result.update(rate=rate, half_life=log(2)/rate, fraction=fraction, tail="EXTRAPOLATION")
    if fraction <= .20:
        cl = 1000*dose/auc
        result.update(AUCinf=auc, CL_F=cl, Vz_F=cl/rate, tail="SUPPORTED")
    return result


def _meal_effect(rows, endpoint):
    groups = [[r["log_ratio"] for r in rows if r["sequence"]==seq and r["included"]]
              for seq in ("FC","CF")]
    a, b = map(len, groups)
    out = dict(endpoint=endpoint, n=a+b, FC=a, CF=b, df=None, estimate=None, se=None, ratio=None,
               lower=None, upper=None, contained=None)
    if min(a,b) >= 2:
        df = a+b-2
        estimate = mean(mean(g) for g in groups)
        pooled = sum(sum((v-mean(g))**2 for v in g) for g in groups)/df
        se = sqrt(pooled*(1/a+1/b))/2
        margin = float(meal_student.ppf(.95, df))*se
        lo, hi = exp(estimate-margin), exp(estimate+margin)
        out.update(df=df, estimate=estimate, se=se, ratio=exp(estimate), lower=lo, upper=hi,
                   contained=.8 <= lo and hi <= 1.25)
    return out


def _meal_decision(inf, peak):
    if inf is None or peak is None:
        return "INSUFFICIENT"
    return "CRITERION_MET" if inf and peak else "CRITERION_NOT_MET"


def meal_evidence(workspace):
    def read(name):
        with (workspace/"data/meal"/(name+".csv")).open() as stream:
            return list(csv.DictReader(stream))
    if read("adjudication"):
        raise ValueError("Unexpected adjudication outside the frozen meal study")
    doses = {r["dose_id"]:r for r in read("dose")}
    meals = {r["dose_id"]:r for r in read("meal")}
    first = {r["subject"]: r["dose_utc"] for r in doses.values() if r["period"]=="1"}
    samples = {}
    for row in read("samples"):
        samples.setdefault(row["dose_id"], []).append(row)
    periods, observed, participants = [], [], {}
    for a in sorted(read("assignment"), key=lambda r:r["dose_id"]):
        key, sub = a["dose_id"], a["subject"]
        d, m = doses[key], meals[key]
        screen = _meal_screen(a, d, m, first[sub])
        pk = _meal_pk(samples[key], float(d["mg"]))
        periods.append(dict(subject=sub, period=int(a["period"]), dose_id=key, sequence=a["sequence"],
                            condition=m["observed"], assignment_id=a["assignment_id"], meal_id=m["meal_id"],
                            **screen))
        observed.append(dict(dose_id=key, **pk))
        participants.setdefault(sub, []).append({**periods[-1], **pk})

    pairs, effects, summaries = [], [], []
    for e in ("AUClast", "AUCinf", "Cmax"):
        rows = []
        for sub, both in participants.items():
            eligible = all(p["eligible"] for p in both)
            common = all(p["common_window"] for p in both)
            reason = ("PERIOD" if not eligible else "WINDOW" if not common else
                      "TAIL" if any(p[e] is None for p in both) else "INCLUDED")
            ratio = None
            if reason == "INCLUDED":
                values = {p["condition"]:p[e] for p in both}
                ratio = log(values["FED"]/values["FASTED"])
            rows.append(dict(subject=sub, endpoint=e, sequence=both[0]["sequence"], included=ratio is not None,
                             reason=reason, log_ratio=ratio))
        pairs.extend(rows)
        effects.append(_meal_effect(rows,e))
    for cond in ("FED","FASTED"):
        for e in ("AUClast","AUCinf","Cmax","Tmax","half_life","CL_F","Vz_F"):
            values = [r[e] for both in participants.values() for r in both
                      if r["condition"]==cond and r["eligible"] and r[e] is not None]
            summary = dict(condition=cond, endpoint=e, n=len(values), min=min(values, default=None),
                           max=max(values, default=None), mean=None, median=None, sd=None, cv_pct=None)
            if values and e=="Tmax":
                summary.update(median=median(values))
            elif values:
                summary.update(mean=mean(values))
                if len(values)>1:
                    sd = stdev(values)
                    summary.update(sd=sd, cv_pct=100*sd/mean(values) if mean(values) else None)
            summaries.append(summary)
    status = {r["endpoint"]:r["contained"] for r in effects}
    verdict = dict(direction="FED/FASTED", joint=_meal_decision(status["AUCinf"],status["Cmax"]),
                   clinical="CLINICAL_RELEVANCE_UNRESOLVED")
    return dict(meal_periods=periods, meal_pk=observed, meal_pairs=pairs, meal_summary=summaries,
                meal_effects=effects, meal_decision=[verdict])
