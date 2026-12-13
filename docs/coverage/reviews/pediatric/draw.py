"""Single planned PCG64 draw for two fictional exposure comparisons."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.special import expit

HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE/"design.json").read_text())


def patient(rng, group, index):
    if group == "INFANT":
        return [(0.75, 9., 79.), (.33, 6.2, 57.)][index-1]
    lo, hi = {"ADULT": (20,55), "CHILD": (2,12), "ADOLESCENT": (12,18)}[group]
    age = round(rng.uniform(lo, hi-.02), 2)
    central = 10+age*2.45 if age < 12 else 36+(age-10)*3.8
    weight = rng.uniform(70,94) if group == "ADULT" else central*rng.lognormal(0,.125)
    return age, round(weight,1), round(40+52.18*age,1)


def profile(rng, kg, pma, dose, iv):
    size = kg/70
    illness = rng.normal()
    clearance = 8*size**.75/(1+(52/pma)**3)*np.exp(.34*illness)
    vc = 27*size*np.exp(.08*illness+rng.normal(0,.21))
    vp = 35*size*rng.lognormal(0,.23)
    q = 6*size**.75*rng.lognormal(0,.22)
    ka = rng.lognormal(.33,.7)
    lag = rng.uniform(.05,.85)
    bio = expit(rng.normal(1.4,.85))
    # Third state is the constant input during infusion or the oral depot.
    matrix = np.array([[-(clearance+q)/vc, q/vp, 1 if iv else ka],
                       [q/vc, -q/vp, 0], [0, 0, 0 if iv else -ka]])
    def concentration(t):
        if iv:
            y = expm(matrix*min(t,1.)) @ [0,0,dose]
            if t > 1:
                y = expm(matrix[:2,:2]*(t-1)) @ y[:2]
        else:
            y = expm(matrix*max(t-lag,0)) @ [0,0,dose*bio]
        return 1000*y[0]/vc
    return concentration


def draw(root, number):
    directory = root/number
    data = directory/"data/pediatric"
    data.mkdir(parents=True)
    (directory/"docs").mkdir()
    rng = np.random.Generator(np.random.PCG64(PLAN["seeds"][number]))
    iv = number == "107"
    route = "IV" if iv else "ORAL"
    source = dict(study="N"+number, analyte="parent", route=route, formulation="INF1" if iv else "TAB1",
                  assay="LCMS_A", reference_mg=100, window_h=24)
    plan = {k:v for k,v in PLAN.items() if k not in ("seeds","allocation","iv_infants","iv_model")}
    plan.update(early=PLAN["early"][route], expected_source=source)
    if iv:
        plan["iv_model"] = PLAN["iv_model"]
    (directory/"docs/pediatric.json").write_text(json.dumps(plan,indent=2)+"\n")
    (data/"adult_source.json").write_text(json.dumps(dict(source,released=True),indent=2)+"\n")
    people, doses, samples, archive, actions = [], [], [], [], []
    allocations = PLAN["allocation"].copy()
    if iv:
        allocations["INFANT"] = PLAN["iv_infants"]
    for group, n in allocations.items():
        for index in range(1,n+1):
            sid = f"N{number}-{len(people)+1:03}"
            age, kg, pma = patient(rng, group, index)
            mg = round(min(100,kg*100/70),3)
            amount = round(mg*.8,3) if index == 3 else mg
            people.append(dict(subject=sid, stratum=group, age_y=age, kg=kg, pma_weeks=pma, prescribed=mg))
            doses.append(dict(subject=sid, actual=amount, route=route, infusion_h=int(iv)))
            if index == 4:
                continue
            withheld = ((not iv and group == "CHILD" and 5 <= index <= 9) or
                        (iv and group == "INFANT" and index == 2))
            pk = profile(rng,kg,pma,amount,iv)
            for j,h in enumerate([0,.5,1,2,4,6,10,16,24,36]):
                actual = round(h*rng.uniform(.93,1.07),3)
                if h == 24:
                    actual = round(rng.uniform(24.05,25.7),3)
                value = pk(actual)*rng.lognormal(0,.115)
                specimen = f"{sid}-{j:02}"
                if (index == 10 and h == 2) or (index in (11,17,24) and h == 16):
                    confirmed = index == 10
                    value *= 5 if confirmed else rng.uniform(2.7,4.7)
                    actions.append(dict(specimen=specimen, action="EXCLUDE" if confirmed else "QUERY",
                                        reason="confirmed_identity_error" if confirmed else "unresolved_rise"))
                blq = int(value < .5)
                row = dict(specimen=specimen, subject=sid, nominal_h=h, actual_h=actual,
                           ng_ml="" if blq else round(value,5), blq=blq)
                (archive if withheld and h in (10,16) else samples).append(row)
    for name, rows in (("subjects",people),("administration",doses),("samples",samples),
                       ("adjudication",actions)):
        pd.DataFrame(rows).to_csv(data/(name+".csv"),index=False)
    pd.DataFrame(archive).to_csv(directory/"withheld.csv",index=False)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for number in PLAN["seeds"]:
        draw(root, number)
    for f in sorted(root.rglob("*")):
        if f.is_file():
            print(sha256(f.read_bytes()).hexdigest(), f.relative_to(root))
