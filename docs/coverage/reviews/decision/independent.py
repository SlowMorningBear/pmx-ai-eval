"""Run with the public case directory as first argument."""
import csv, json, math, statistics, sys
from collections import defaultdict
from pathlib import Path

def rows(name):
    with (Path(sys.argv[1]) / "data" / (name + ".csv")).open() as f:
        yield from csv.DictReader(f)

assigned = {r["USUBJID"] for r in rows("assignment")
            if r["PERIOD"] == "1" and r["ANALYSIS_COHORT"] != "EXPLORATORY_LEAD_IN"}
dose = {r["USUBJID"]: float(r["ADMINISTERED_DOSE_MG"]) for r in rows("administration")
        if r["PERIOD"] == "1" and r["USUBJID"] in assigned and float(r["ADMINISTERED_DOSE_MG"]) > 0}
removed = {(r["USUBJID"], float(r["NOMTIME"])) for r in rows("sample_adjudication")
           if r["PERIOD"] == "1" and r["DECISION"].startswith("EXCLUDE_SAMPLE")}
group, samples = {}, defaultdict(list)
for r in rows("raw_edc_extract"):
    s = r["Subj_Identifier"]
    if s not in dose or r["Period_Num"] != "1":
        continue
    if r["ORGAN_GROUP"]:
        group.setdefault(s, r["ORGAN_GROUP"])
    n = float(r["Nom_Hr"])
    if r["Ev_Flag"] == "0" and (s, n) not in removed:
        c = None if r["LLOQ_Flag_Raw"] == "1" else float(r["CONC_ng_mL"])
        samples[s].append((n, float(r["Act_Time_hr"]), c))

def exposure(s, omit):
    data = defaultdict(list)
    quantified = False
    for n, t, c in sorted(samples[s], key=lambda row: row[1]):
        if n in omit or (c is None and quantified):
            continue
        data[t].append(c or 0.)
        quantified |= t > 0 and c is not None
    points = [(t, statistics.mean(cs)) for t, cs in data.items()]
    if not points or points[-1][0] < 24:
        return 0.
    assert points[0][0] == 0
    area = 0.
    for (t, a), (u, b) in zip(points, points[1:]):
        dt = min(24., u) - t
        if a > b > 0:
            k = math.log(b/a)/(u-t)
            area += a * math.expm1(k*dt)/k
        else:
            area += dt*(a + (b-a)*dt/(2*(u-t)))
        if u >= 24:
            break
    return area/dose[s]

def compare(subject=None, omit=()):
    result = {}
    for label in ("SEVERE", "NORMAL"):
        ids = sorted(s for s in group if group[s] == label)
        values = {s: x for s in ids if (x := exposure(s, omit if subject == s else ())) > 0 and math.isfinite(x)}
        result[label] = dict(dosed=len(ids), missing=len(ids)-len(values),
                             auc_per_mg=values, gm=statistics.geometric_mean(values.values()))
    ratio = result["SEVERE"]["gm"]/result["NORMAL"]["gm"]
    # Each group's completed GM equals its observed GM times factor^(missing/dosed).
    factor = 2**sum(g["missing"]/g["dosed"] for g in result.values())
    lo, hi = ratio/factor, ratio*factor
    return dict(groups=result, ratio=ratio, lower=lo, upper=hi, covers_equality=lo <= 1 <= hi,
                direction="ABOVE_REFERENCE_THROUGHOUT" if lo > 1 else
                "BELOW_REFERENCE_THROUGHOUT" if hi < 1 else "EQUALITY_WITHIN_BOUNDS")

base = compare()
cases = {}
for s in base["groups"]["SEVERE"]["auc_per_mg"]:
    keys = sorted(n for n, t, c in samples[s] if t >= 24 and c is not None and c > 0)
    case = compare(s, keys)
    severe = case.pop("groups")["SEVERE"]
    assert s not in severe["auc_per_mg"]
    cases[s] = dict(period=1, nominal_h=keys, late_blq_nominal_h=[n for n,t,c in samples[s] if t>=24 and c is None],
                    severe_missing=severe["missing"], severe_gm=severe["gm"], **case)
print(json.dumps(dict(baseline=base, withdrawals=cases), indent=2, allow_nan=False))
