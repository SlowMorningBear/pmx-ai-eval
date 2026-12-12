"""Stage two only. Run OPENBLAS_NUM_THREADS=1 python -B validate.py after sealing."""
import csv, json, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.special import log_ndtr, logsumexp
from check import data, people, logcurve, samples

for line in Path("SHA256SUMS").read_text().splitlines():
    digest,name=line.split()
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest
sealed=json.loads(Path("sealed.json").read_text())
models={r["model"]:r for r in sealed["rp_fit"]}
labels=["constant","clearance","input"]
best=min(models[m]["aic"] for m in labels)
chosen=next(m for m in labels if models[m]["aic"]<=best+(2 if m=="constant" else 1e-6))
models["omit"]=models[chosen]
forecasts={(r["model"],r["record"]):r for r in sealed["rp_forecast"]}
groups={p["subject"]:p["schedule"] for p in people if p["partition"]=="validation"}
with open("assays.csv") as f:
    raw=list(csv.DictReader(f))
assays={(r["subject"],r["record"]):r for r in raw}
assert len(assays)==len(raw)
assert set(assays)=={(s["subject"],s["record"]) for s in samples if s["subject"] in groups}

def score(ds,f,step):
    ids,rows,sub=ds[:3]
    z=step*np.arange(-round(10/step),1+round(10/step))
    mu=logcurve(ds,f["model"],f["c"]*np.exp(z*f["omega"]),f["b"])
    joint=np.zeros((len(ids),len(z)))
    for i,row,loc in zip(sub,rows,mu):
        a=assays[row["subject"],row["record"]]
        if a["blq"]=="1":
            assert a["ng_ml"]==""
            joint[i]+=log_ndtr((np.log(float(row["lloq"]))-loc)/f["sigma"])
        else:
            assert a["blq"]=="0" and float(a["ng_ml"])>=float(row["lloq"])
            u=(np.log(float(a["ng_ml"]))-loc)/f["sigma"]
            joint[i]-=.5*u*u+np.log(f["sigma"]*np.sqrt(2*np.pi))
    return logsumexp(joint-.5*z*z,axis=1)+np.log(step/np.sqrt(2*np.pi))

def summary(label,rows,group):
    by_id=defaultdict(list)
    count=blq=0
    expected=0.
    for row in rows:
        s,r=row["subject"],row["record"]
        if row["day"]!="14" or groups[s]!=group:
            continue
        f=forecasts[label,r]
        a=assays[s,r]
        count+=1
        expected+=f["p_blq"]
        if a["blq"]=="1":
            blq+=1
            low=0
            high=int(f["lower"]<float(row["lloq"]) and f["upper"]>0)
        else:
            low=high=int(f["lower"]<=float(a["ng_ml"])<=f["upper"])
        by_id[s].append([f["upper"]-f["lower"],low,high])
    width,lo,hi=np.mean([np.mean(v,axis=0) for v in by_id.values()],axis=0)
    return dict(schedule=group,model=label,n=len(by_id),samples=count,blq=blq,
                expected_blq=expected,width=width,coverage_lo=lo,coverage_hi=hi)

subjects,schedules,nll=[],[],{}
for label,f in models.items():
    ds=data("validation",label=="omit")
    ll=score(ds,f,.0125)
    difference=np.max(abs(ll-score(ds,f,.025)))
    assert difference<1e-8
    nll[label]=-ll.mean()
    print(label,nll[label],"max grid difference",difference)
    subjects.extend(dict(subject=s,model=label,loglik=v) for s,v in zip(ds[0],ll))
    for group in sorted(set(groups.values())):
        record=summary(label,ds[1],group)
        schedules.append(record)
        if label==chosen: print(json.dumps(record))

ok=all(models[m]["status"]=="OK" for m in labels) and nll[chosen]<=nll["constant"]+.1
ok=ok and all(r["n"]>=12 and r["coverage_lo"]>=.70 for r in schedules if r["model"]==chosen)
output=dict(subjects=subjects,schedules=schedules,decision="PASS" if ok else "WITHHOLD")
print(chosen,output["decision"],"omission NLL shift",nll["omit"]-nll[chosen])
Path("private.json").write_text(json.dumps(output,separators=(",",":"),allow_nan=False)+"\n")
