"""Crosscheck independent subject integrals and eight single-subject sensitivity calculations."""
from pathlib import Path
from math import isclose
import json
from docs.coverage.reviews.memos.audit import profiles, renal

task = Path('tasks/d4_tierc_110')
expected = json.loads(Path(__file__).with_name('independent.json').read_text())
frame, obs = profiles(task)
assert (frame.ADMINISTERED_DOSE_MG > 0).all()

def check(a,b):
    assert isclose(a,b,abs_tol=1e-9,rel_tol=0), (a,b)

def compare(d, trial, base=False):
    result = renal(trial)
    r = result["SEVERE"]
    check(r["ratio"],d["ratio"])
    check(r["low"],d["lower"])
    check(r["high"],d["upper"])
    assert (r["low"] <= 1 <= r["high"]) == d["covers_equality"]
    if not base:
        check(r["gm"],d["severe_gm"])
        assert r["assigned"] - r["n"] == d["severe_missing"]
        return
    for name,group in d["groups"].items():
        x = trial[trial.renal==name]
        estimates = (x.auc / x.ADMINISTERED_DOSE_MG).dropna().to_dict()
        assert estimates.keys()==group["auc_per_mg"].keys()
        assert group['dosed']==len(x) and group['missing']==len(x)-len(estimates)
        for sid, value in estimates.items():
            check(value,group["auc_per_mg"][sid])
        check(result[name]["gm"], group["gm"])

compare(expected['baseline'],frame,True)
scenarios = expected['withdrawals']
assert len(scenarios)==8 and scenarios.keys()==expected['baseline']['groups']['SEVERE']['auc_per_mg'].keys()
for sid,d in scenarios.items():
    data = obs[(obs.USUBJID==sid) & (obs.Act_Time_hr>=24)]
    assert sorted(data.loc[data.LLOQ_Flag_Raw==0,'NOMTIME'])==d['nominal_h']
    assert sorted(data.loc[data.LLOQ_Flag_Raw==1,'NOMTIME'])==d['late_blq_nominal_h']
    trial = frame.copy()
    trial.loc[sid,'auc']=float('nan')
    compare(d,trial)
assert [k for k,v in scenarios.items() if v["covers_equality"]]==['PMX-D4-TIERC-110-0004']
print("Independent comparison passed for 17 exposures and all 8 severe withdrawals")
