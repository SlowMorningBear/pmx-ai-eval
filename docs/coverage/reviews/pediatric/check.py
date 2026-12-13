"""Separate standard-library cross-check of denominators and AUC for these two files."""
import csv
from collections import defaultdict
import json
import math
from pathlib import Path
from statistics import geometric_mean


def read(data, name):
    with (data/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


def auc(rows, drop_leading=False):
    pts = sorted((float(r["Act_Time_hr"]), float(r["CONC_ng_mL"]))
                 for r in rows if r["LLOQ_Flag_Raw"] == "0")
    first = min(t for t,c in pts if t>0 and c>0)
    pts.extend((float(r["Act_Time_hr"]), 0.) for r in rows
               if not drop_leading and r["LLOQ_Flag_Raw"] == "1" and float(r["Act_Time_hr"]) < first)
    pts.sort()
    assert len({a for a,b in pts}) == len(pts)
    if pts[-1][0] < 24:
        return None
    if pts[0][0] > 0:
        assert any(r["LLOQ_Flag_Raw"] == "1" and float(r["Act_Time_hr"]) == 0 for r in rows)
        pts.insert(0, (0., 0.))
    integral = 0.
    for (a, x), (b, y) in zip(pts, pts[1:]):
        width = min(b, 24.)-a
        if 0 < y < x:
            z = x*(y/x)**(width/(b-a))
            integral += width*(x-z)/math.log(x/z)
        else:
            z = x+(y-x)*width/(b-a)
            integral += width*(x+z)/2
        if b >= 24:
            return integral


def check(folder, ref):
    data = folder/"data"
    exclusions = {(r["USUBJID"],float(r["NOMTIME"])) for r in read(data, "sample_adjudication")
                  if r["DECISION"] == "EXCLUDE_SAMPLE"}
    groups = defaultdict(list)
    for r in read(data, "raw_edc_extract"):
        if r["Ev_Flag"] == "0" and (r["Subj_Identifier"], float(r["Nom_Hr"])) not in exclusions:
            groups[r["Subj_Identifier"]].append(r)
    doses = {r["USUBJID"]:r for r in read(data, "administration")}
    values, counts, normalized = defaultdict(list), defaultdict(int), defaultdict(list)
    biases = []
    for row in read(data, "assignment"):
        sid = row["USUBJID"]
        g = groups[sid]
        spec = doses[sid]
        dose = float(spec["ADMINISTERED_DOSE_MG"])
        prescribed = float(spec["PRESCRIBED_DOSE_MG"])
        label = g[0]["PED_COHORT"]
        age = float(g[0]["Age_Yrs"])
        assert label == ("ADULT_REF" if age >= 18 else "ADOLESCENT" if age >= 12 else
                         "CHILD" if age >= 2 else "INFANT")
        assert abs(prescribed-min(100, float(g[0]["BodyWt_kg"])*10/7)) < .000501
        area = auc(g)
        if area is not None:
            normalized[age >= 18].append(area/dose)
            biases.append(100*(auc(g, drop_leading=True)/area-1))
        if label == "ADULT_REF" and prescribed != 100:
            label = "ADULT_OTHER"
        counts[label] += 1
        times = [float(r["Act_Time_hr"]) for r in g if r["LLOQ_Flag_Raw"] == "0" and float(r["CONC_ng_mL"])>0]
        a,b = ref["early"]
        if area and prescribed == dose and any(a<=x<=b for x in times) and any(8<=x<=24 for x in times):
            values[label].append(area)
    print(folder.name, "drop-leading BLQ control", sum(abs(x)>1e-8 for x in biases),
          "changed of", len(biases), "max absolute percent error", round(max(map(abs,biases)), 4))
    assert set(counts) == set(ref["strata"])
    for name, r in ref["strata"].items():
        assert (counts[name],len(values[name])) == (r["assigned"],r["usable"])
        if values[name]:
            assert math.isclose(geometric_mean(values[name]), r["gm_auc"], rel_tol=1e-10)
    assert math.isclose(geometric_mean(normalized[False])/geometric_mean(normalized[True]),
                        ref["primary_ratio_per_mg"], rel_tol=1e-10)


if __name__ == "__main__":
    for name, entry in json.loads(Path(__file__).with_name("preflight.json").read_text()).items():
        check(Path("tasks")/name, entry)
        print(name, "eligible denominators, means and historical ratio matched")
