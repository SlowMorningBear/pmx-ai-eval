"""Independent dense covariance analysis of diagnostic_174_v1. Run from project root."""
import json
import numpy as np
import pandas as pd
from scipy.special import log_ndtr
from scipy.optimize import minimize

log2pi = np.log(2*np.pi)
data = pd.read_csv('data/diagnostic/samples.csv').sort_values(
    ['subject','nominal_h','replicate'])
t = data.actual_h
data['offset'] = np.log(data.actual_mg * 1.2/1.08 * (np.exp(-.12*t)-np.exp(-1.2*t)))
data['late'] = data.nominal_h >= 12
out = {'diag_'+k:[] for k in ['support','fit','choice','residual','vpc']}

class Joint:
    def __init__(self, d):
        m = d.subject.nunique()
        def grid(s):
            return s.to_numpy().reshape(m,-1)
        self.late = grid(d.late)[0]
        assert np.all(grid(d.late) == self.late)
        assert not grid(d.blq)[:,:-1].any()
        self.c = grid(d.blq)[:,-1].astype(bool)
        self.y = grid(np.log(d.concentration.fillna(d.lloq))-d.offset)
        self.m = m

    def evaluate(self, x, means=False):
        # Covariance components and their log-SD derivatives
        w = np.exp(2*x[1])
        n = len(self.late)
        masks = [~self.late,self.late] if len(x)==4 else [np.ones(n)]
        components = [np.full((n,n),w)] + [np.diag(mask*np.exp(2*v))
                                             for v,mask in zip(x[2:],masks)]
        V = sum(components)
        r = self.y-x[0]
        obs = r[~self.c]
        A = np.linalg.inv(V)
        loss = .5*(len(obs)*(n*log2pi+np.linalg.slogdet(V)[1]) + ((obs@A)*obs).sum())
        extra = 0.
        if self.c.any():
            # Final assay conditional on all preceding draws
            Q = V[:-1,:-1]
            B = np.linalg.inv(Q)
            u = r[self.c,:-1]
            mu = u@B@V[:-1,-1]
            sd = np.sqrt(V[-1,-1]-V[-1,:-1]@B@V[:-1,-1])
            z = (r[self.c,-1]-mu)/sd
            loss += .5*(len(u)*((n-1)*log2pi+np.linalg.slogdet(Q)[1]) + ((u@B)*u).sum()) - log_ndtr(z).sum()
            # Conditional moments of missing final residual after truncation
            mills = np.exp(-.5*(z*z+log2pi)-log_ndtr(z))
            r[self.c,-1] = mu - sd*mills
            extra = sd**2 * np.sum(1-mills*(mills+z))
        if means:
            return w*(r@A).sum(axis=1)
        # Expected full-data score given observed data
        S = r.T@r
        S[-1,-1] += extra
        G = self.m*A - A@S@A
        return loss, np.array([-(r@A).sum()] + [(G*M).sum() for M in components])

def fit(joint, split):
    bounds = [(0,5)]+[tuple(np.log([.02,2]))]*(2+split)
    fits = []
    for theta,w,s in [(2,.2,.2),(3,.55,.35)]:
        start = np.r_[theta,np.log([w,s]+[s]*split)]
        result = minimize(joint.evaluate,start,method='L-BFGS-B',jac=True,
                          bounds=bounds,options={'ftol':1e-15,'gtol':1e-7,'maxls':60})
        assert result.success and all(a<v<b for (a,b),v in zip(bounds,result.x))
        fits.append(result)
    assert abs(fits[0].fun-fits[1].fun)<.0001
    best = min(fits,key=lambda f: np.linalg.norm(f.jac))
    x = best.x
    def curvature(h):
        def diff(v):
            return (joint.evaluate(x+v)[1]-joint.evaluate(x-v)[1])/2
        H = np.array([(8*diff(v)-diff(2*v))/(6*h) for v in h*np.eye(len(x))])
        return (H+H.T)/2
    H = curvature(.0005)
    np.testing.assert_allclose(H,curvature(.001),atol=1e-7)
    assert np.linalg.eigvalsh(H).min()>0 and np.linalg.cond(H)<1e8
    return x,best.fun,H

def vpc(d,key,w):
    d = d[d.replicate==1]
    hours = sorted(d.nominal_h.unique())
    n,b = d.subject.nunique(),len(hours)
    def matrix(s):
        return s.to_numpy().reshape(n,b)
    assert np.all(matrix(d.nominal_h)==hours)
    rng = np.random.Generator(np.random.PCG64(17403))
    effects = w*rng.standard_normal((400,n))
    err = rng.standard_normal((400,n,b))*matrix(d.sd)
    pred = matrix(d.pred)
    sim = pred*np.exp(effects[:,:,None]+err)
    cens = sim < matrix(d.lloq)
    sim[cens] = np.nan
    target = np.median(pred,axis=0)
    sim *= target/pred
    observed = matrix(d.concentration)*target/pred
    for i,h in enumerate(hours):
        counts = cens[:,:,i].sum(axis=1)
        good = n-counts>=20
        row = dict(key,nominal_h=h,target=target[i],n=n,
                   blq=np.isnan(observed[:,i]).sum())
        row['blq_lo'],row['blq_hi'] = np.percentile(counts,[5,95])
        row['supported'] = good.sum()
        for q in [10,50,90]:
            name = 'q'+str(q)
            row[name] = np.nanpercentile(observed[:,i],q) if n-row['blq']>=20 else None
            interval = [None,None]
            if good.sum()>=380:
                interval = np.percentile(np.nanpercentile(sim[good,:,i],q,axis=1),[5,95])
            row[name+'_lo'],row[name+'_hi'] = interval
        out['diag_vpc'].append(row)

for panel,all_rows in data.groupby('panel'):
    for partition,d in all_rows.groupby('partition'):
        out['diag_support'].append(dict(panel=panel,partition=partition,
            subjects=d.subject.nunique(),samples=len(d),blq=d.blq.sum(),late=d.late.sum(),
            reduced=d[d.actual_mg<d.assigned_mg].subject.nunique()))
    train = all_rows[all_rows.partition=='calibration'].copy()
    cal = Joint(train)
    val = Joint(all_rows[all_rows.partition=='validation'])
    fits = {}
    for model in ['common','split']:
        key = dict(panel=panel,model=model)
        split = model=='split'
        if split and not cal.late.any():
            missing = dict.fromkeys('theta omega sigma_early sigma_late v_f cl_f loglik aic condition se_theta shrinkage validation_nll'.split())
            out['diag_fit'].append(dict(key,status='NO_LATE_SUPPORT',converged=0,**missing))
            continue
        x,nll,H = fit(cal,split)
        theta,w,se,sl = x[0],*np.exp(x[[1,2,-1]])
        volume = 1000*np.exp(-theta)
        row = dict(key,status='OK',converged=2,theta=theta,omega=w,sigma_early=se,
            sigma_late=sl,v_f=volume,cl_f=.12*volume,loglik=-nll,aic=2*(len(x)+nll),
            condition=np.linalg.cond(H),se_theta=np.sqrt(np.linalg.inv(H)[0,0]),
            shrinkage=1-cal.evaluate(x,means=True).std(ddof=1)/w,
            validation_nll=val.evaluate(x)[0]/val.m)
        fits[model] = row
        out['diag_fit'].append(row)
        train['pred'] = np.exp(train.offset+theta)
        train['sd'] = np.where(train.late,sl,se)
        for r in train.itertuples():
            z = None if r.blq else np.log(r.concentration/r.pred)/np.hypot(w,r.sd)
            out['diag_residual'].append(dict(key,sample_id=r.sample_id,actual_h=r.actual_h,
                                              pred=r.pred,residual=z))
        vpc(train,key,w)
    def gain(field):
        if len(fits)==2:
            return fits['common'][field]-fits['split'][field]
    delta = gain('aic')
    out['diag_choice'].append(dict(panel=panel,selected='split' if delta and delta>6 else 'common',
                                   delta_aic=delta,validation_gain=gain('validation_nll')))
with open('blind.json','w') as f:
    json.dump(out,f,default=lambda v:v.item(),allow_nan=False,indent=2)
