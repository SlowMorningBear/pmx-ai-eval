"""Independent stage-one calculation from the public repeated-oral data.
Run with OPENBLAS_NUM_THREADS=1 python check.py in the public folder.
"""
import csv, json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import log_ndtr, logsumexp, ndtr

def load(name):
    with (Path("data/repeat_pk")/(name+".csv")).open() as f:
        return list(csv.DictReader(f))

people = sorted(load("participants"), key=lambda p:p["subject"])
doses, samples = load("administrations"), load("samples")
index = {(row["subject"],row["record"]):row for row in doses+samples}
assert len(index) == len(doses)+len(samples) and len(people)==144
for edit in sorted(load("corrections"),key=lambda row:row["date"]):
    if edit["authorized"]=="Y":
        row = index[edit["subject"],edit["record"]]
        assert edit["field"] in row
        row[edit["field"]]=edit["value"]

def data(partition,omit=False):
    ids=[p["subject"] for p in people if p["partition"]==partition]
    rank={s:i for i,s in enumerate(ids)}
    ww,rr=np.array([(float(p["weight_kg"])/70,float(p["crcl_ml_min"])/90)
                    for p in people if p["subject"] in rank]).T
    vol=75*ww[:,None]
    base=ww[:,None]**.75*rr[:,None]**.25/vol
    rows=sorted((s for s in samples if s["subject"] in rank and s["disposition"]=="RETAIN"),
                key=lambda s:(s["subject"],float(s["clock_h"])))
    sub=np.array([rank[s["subject"]] for s in rows])
    times=np.array([float(s["clock_h"]) for s in rows])
    days=[]
    g=np.zeros_like(vol)
    decay=np.exp(-.25)
    for day in range(1,15):
        start=24*(day-1)
        d=[index[s,f"{s}-D{day:02d}"] for s in ids]
        h=np.array([float(x["clock_h"])-start for x in d])[:,None]
        amt=np.array([float(x["amount_mg"]) for x in d])[:,None]
        assert all((x["status"]=="HOLD")== (a==0) for x,a in zip(d,amt.ravel()))
        if omit: amt[[x["status"]=="REPORTED" for x in d]]=0
        pos=np.flatnonzero([int(x["day"])==day for x in rows])
        t=times[pos,None]-start
        assert np.all((h>=0)&(h<=.5)) and np.all((t>h[sub[pos]])&(t<24))
        days.append((g,h,amt,pos,sub[pos],t))
        g=decay*g+(1-decay)*amt/100
    return ids,rows,sub,vol,base,days

def logcurve(dataset,model,cl,b):
    # Superpose gut remaining at midnight and a later oral bolus.
    ids,rows,sub,vol,base,days=dataset
    k0=base*cl
    gut=central=0*vol
    out=np.empty((len(rows),len(cl)))
    ka=1.2
    def transfer(k,t):
        e=np.exp(-k*t)
        den=ka-k
        near=np.abs(den)<1e-7
        f=(e-np.exp(-ka*t))/np.where(near,1.,den)
        if near.any():
            f[near]=(e*t*(1-.5*den*t))[near]
        return ka*f
    for j,(g,h,amt,pos,i,t) in enumerate(days):
        k=k0*np.exp(b*g) if model=="clearance" else k0
        dose=amt*np.exp(-b*g) if model=="input" else amt
        if len(pos):
            out[pos]=(central[i]*np.exp(-k[i]*t)+gut[i]*transfer(k[i],t)
                      +dose[i]*transfer(k[i],t-h[i]))*1000/vol[i]
        if j!=13:
            central=central*np.exp(-k*24)+gut*transfer(k,24)+dose*transfer(k,24-h)
            gut=gut*np.exp(-ka*24)+dose*np.exp(-ka*(24-h))
    return np.log(out)

def likelihood(dataset,model,step):
    ids,rows,sub,*_=dataset
    cens=np.array([s["blq"]=="1" for s in rows])
    y=np.log([float(s["lloq"] if lim else s["ng_ml"]) for s,lim in zip(rows,cens)])[:,None]
    # Integrate over log(c) + eta, keeping the abscissas independent of c and omega.
    x=np.log(8)+np.arange(-round(3.6/step),round(3.6/step)+1)*step
    starts=np.flatnonzero(np.r_[True,sub[1:]!=sub[:-1]])
    last=None
    resid=None
    def eval_ll(z,details=False):
        nonlocal last,resid
        b=0. if model=="constant" else z[3]
        if last!=b:
            resid=y-logcurve(dataset,model,np.exp(x),b)
            last=b
        u=resid/np.exp(z[2])
        ll=-.5*u*u-z[2]-.5*np.log(2*np.pi)
        ll[cens]=log_ndtr(u[cens])
        eta=x-z[0]
        p=np.add.reduceat(ll,starts,axis=0)-.5*(eta/np.exp(z[1]))**2-z[1]+np.log(step/np.sqrt(2*np.pi))
        marginal=logsumexp(p,axis=1)
        if details: return marginal,np.exp(p-marginal[:,None])@eta
        return -marginal.sum()
    return eval_ll

def grad(fn,z,h=4e-6):
    return np.array([(fn(z+d)-fn(z-d))/(2*h) for d in np.eye(len(z))*h])

def fit(model,cal):
    n=3 if model=="constant" else 4
    bounds=[np.log((2,25)),np.log((.05,1)),np.log((.05,1)),(-.8,1.2)][:n]
    fn=likelihood(cal,model,.015)
    precise=likelihood(cal,model,.0075)
    fits=[]
    def opt(fun,z):
        result=minimize(fun,z,method="L-BFGS-B",jac=lambda x:grad(fun,x),bounds=bounds,
                        options=dict(ftol=1e-14,gtol=1e-6,maxls=40))
        print(model,result.success,result.fun,result.x,result.nit,result.jac,flush=True)
        assert result.success and all(l<v<u for v,(l,u) in zip(result.x,bounds))
        return result
    for start in [(6,.25,.2,.15),(12,.45,.35,.6)]:
        fits.append(opt(fn,np.r_[np.log(start[:3]),start[3]][:n]))
    assert abs(fits[0].fun-fits[1].fun)<.001
    z=min(fits,key=lambda r:r.fun).x
    print("halved grid NLL difference",precise(z)-fn(z),flush=True)
    z=opt(precise,z).x
    h=.0001
    info=np.array([(grad(precise,z+d,h)-grad(precise,z-d,h))/(2*h) for d in np.eye(n)*h])
    print("information eigenvalues",np.linalg.eigvalsh(info),flush=True)
    assert np.linalg.eigvalsh(info).min()>0 and np.linalg.cond(info)<1e8
    se=np.sqrt(np.diag(np.linalg.inv(info)))
    marg,means=precise(z,True)
    c,omega,sigma=np.exp(z[:3])
    fitrow=dict(model=model,status="OK",converged=len(fits),c=c,omega=omega,sigma=sigma,
                b=z[3] if n==4 else None,loglik=marg.sum(),aic=2*(n-marg.sum()),
                se_log_c=se[0],se_log_omega=se[1],se_log_sigma=se[2],se_b=se[3] if n==4 else None,
                shrinkage=1-means.std(ddof=1)/omega)
    print(fitrow,flush=True)
    subjects=[dict(model=model,subject=s,loglik=ll,post_eta=e) for s,ll,e in zip(cal[0],marg,means)]
    return fitrow,subjects

def forecast(params,omit=False,step=.0075):
    val=data("validation",omit)
    x=np.arange(-round(10/step),round(10/step)+1)*step
    w=np.exp(-.5*x**2)
    w/=w.sum()
    m=params["model"]
    mu=logcurve(val,m,params["c"]*np.exp(params["omega"]*x),params["b"])
    for s,loc in zip(val[1],mu):
        def cdf(y):
            return ndtr((y-loc)/params["sigma"])@w
        lo,mid,hi=[np.exp(brentq(lambda y:cdf(y)-p,loc.min()-3,loc.max()+3)) for p in (.05,.5,.95)]
        yield dict(record=s["record"],model="omit" if omit else m,lower=lo,median=mid,upper=hi,p_blq=cdf(np.log(float(s["lloq"]))))

def main():
    cal=data("calibration")
    models,subjects,pred=[],[],[]
    for model in ["constant","clearance","input"]:
        row,ind=fit(model,cal)
        models.append(row)
        subjects.extend(ind)
    best=min(x["aic"] for x in models)
    chosen=next(x for x in models if x["aic"]<=best+(2 if x["model"]=="constant" else 1e-6))
    print("Chosen",chosen["model"],flush=True)
    for row in models:
        pred.extend(forecast(row))
    pred.extend(forecast(chosen,omit=True))
    print("Rows",len(models),len(subjects),len(pred),flush=True)
    obj=dict(rp_fit=models,rp_subject=subjects,rp_forecast=pred)
    Path("sealed.json").write_text(json.dumps(obj,allow_nan=False,separators=(",",":"))+"\n")

if __name__=="__main__":
    main()
