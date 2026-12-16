import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json, numpy as np, pandas as pd
from scipy.special import logsumexp,log_ndtr,ndtr,roots_legendre
from scipy.optimize import minimize
from scipy.integrate import quad_vec
from functools import lru_cache
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
read=lambda f:pd.read_csv('data/'+f+'.csv')
plan=json.load(open('docs/model_plan.json'))['analysis']
scope,fit,pred=[],[],[]
ev=dict(model_scope=scope,model_fit=fit,model_prediction=pred)
@lru_cache(None)
def nodes(n):return roots_legendre(n)
lognorm=np.log(2*np.pi)/2
def likelihood(df):
    ix=pd.factorize(df.subject_id)[0]
    n=max(ix)+1
    t,d,l,y,q=[df[k].to_numpy()[:,None] for k in ['t','d','l','y','q']]
    obs=np.log(np.where(q,y,l))
    def mu(x,e):
        cl,ka,w,s,v,Q,lag=np.exp(x)
        k10=cl*np.exp(e)/v
        k21=Q/29
        r=k10+Q/v+k21
        a=(r+np.sqrt(r*r-4*k10*k21))/2
        b=k10*k21/a
        frac=((a-k21)/(a-b))[ix]
        tau=np.maximum(0,t-lag)
        base=np.exp(-ka*tau)
        def B(k):
            z=ka-k[ix]
            return ka*(np.exp(-k[ix]*tau)-base)/np.where(abs(z)<1e-10,1,z)+np.where(abs(z)<1e-10,ka*tau*base,0)
        return np.log(d/v*(frac*B(a)+(1-frac)*B(b))+1e-8)
    def joint(x,e):
        w,s=np.exp(x[2:4])
        z=(obs-mu(x,e))/s
        lp=np.where(q,-.5*z*z-x[3]-lognorm,log_ndtr(z))
        return np.add.reduceat(lp,np.r_[0,np.flatnonzero(np.diff(ix))+1],axis=0)-.5*(e/w)**2-x[2]-lognorm
    def integral(x,N=56):
        grid=np.linspace(-2.4,2.4,41)
        ll=joint(x,np.broadcast_to(grid,(n,41)))
        k=np.argmax(ll,axis=1).clip(1,39)
        left,mid,right=ll[np.arange(n)[:,None],k[:,None]+np.arange(-1,2)].T
        curvature=np.maximum(0.1,2*mid-left-right)
        mode=(grid[k]+.06*(right-left)/curvature)[:,None]
        scale=.36/np.sqrt(curvature[:,None])
        lo,hi=[np.arcsinh((bound-mode)/scale) for bound in (-2.4,2.4)]
        u,wt=nodes(N)
        z=(lo+hi)/2+(hi-lo)/2*u
        eta=mode+scale*np.sinh(z)
        return logsumexp(joint(x,eta)+np.log(wt*scale*np.cosh(z)*(hi-lo)/2),axis=1)
    return mu,joint,integral

def model(sc):
    def flag(item,code,count=None):scope.append(dict(scenario=sc,item=item,code=code,count=count))
    a=read('model/poppk_samples').merge(read('model/poppk_subjects')).merge(read('model/poppk_adjudication'),how='left')
    for col,key in zip('tdylwr',['elapsed','dose','concentration','lloq','weight','renal']):
        a[col]=a[key+'_value']*a[('concentration' if key=='lloq' else key)+'_unit'].map(plan['units']['concentration' if key=='lloq' else key])
    for i,r in a.iterrows():
        if r.action=='EXCLUDE':flag('sample:'+r.sample_id,'EXCLUDED_'+r.reason)
        elif r.assay_status=='MISSING':flag('sample:'+r.sample_id,'MISSING_ASSAY_RESULT')
        if r.action=='CLOCK':
            flag('clock:'+r.sample_id,'APPLIED_'+sc.upper()+'_CLOCK' if r.assay_status!='MISSING' else 'CLOCK_WITHOUT_ELIGIBLE_ASSAY_RESULT')
            a.loc[i,'t']=r[sc+'_elapsed_h']
    a['q']=a.assay_status=='Q'
    b=a[(a.action!='EXCLUDE')&(a.assay_status!='MISSING')]
    for sid,g in a.groupby('subject_id'):
        h=b[b.subject_id==sid]
        if not len(h) or (g.partition.iloc[0]=='train' and (len(h)<3 or h.q.sum()<2)):
            flag('subject:'+sid,'EXCLUDED_INSUFFICIENT_ELIGIBLE_SAMPLES')
            b=b[b.subject_id!=sid]
    train=b[b.partition=='train'].sort_values('subject_id')
    test=b[b.partition=='holdout'].sort_values('subject_id')
    for name,g in [('training_subjects',train),('early_quantifiable_subjects',train[train.q&(train.t<=1)]),('late_quantifiable_subjects',train[train.q&(train.t>=9)]),('early_censored_subjects',train[~train.q&(train.t<=1)])]:
        n=g.subject_id.nunique()
        assert n>=(12 if name=='training_subjects' else 6)
        flag('support:'+name,'SUPPORTED',n)
    flag('training_samples','TRAINING_SAMPLES',len(train))
    flag('training_blq_samples','TRAINING_BLQ_SAMPLES',int((~train.q).sum()))
    flag('bioavailability','APPARENT_ORAL_PARAMETERS_ONLY')
    flag('random_effects','CLEARANCE_RANDOM_EFFECT_ONLY')
    pars=plan['parameters']
    bounds=np.log([p['bounds'] for p in pars.values()])
    mu,joint,integral=likelihood(train)
    est,se={},{}
    best=np.inf
    for j,start in enumerate(np.log([p['starts'] for p in pars.values()]).T):
        for N in (36,56):
            res=minimize(lambda x:-sum(integral(x,N)),start,bounds=bounds,method='L-BFGS-B',options=dict(ftol=1e-13,maxls=60))
            start=res.x
        print(sc,j,res.fun,np.exp(start),res.message,flush=True)
        est[f'start_{j+1}_negative_log_likelihood']=res.fun
        if res.fun<best:best,x=res.fun,start
    est['train_negative_log_likelihood']=best
    ll=integral(x)
    w,s=np.exp(x[2:4])
    integrand=lambda z:np.exp(joint(x,np.full((len(ll),1),z*w)).ravel()-ll)*w
    err=np.max(abs(np.log(quad_vec(integrand,-12,12,epsrel=1e-10)[0])))
    print('error',err,flush=True)
    est['integration_max_abs_subject_loglik_error']=err
    assert err<.002
    flag('fit_status','MODEL_FITTED')
    f=lambda z:-sum(integral(z))
    h=.0001
    H=np.array([[(f(x+i+j)-f(x+i-j)-f(x-i+j)+f(x-i-j))/(4*h*h) for i in np.eye(7)*h] for j in np.eye(7)*h])
    assert np.linalg.eigvalsh(H).min()>0 and np.all((x>bounds[:,0])&(x<bounds[:,1]))
    flag('observed_information','INTERIOR_POSITIVE_INFORMATION')
    V=np.linalg.inv(H)
    est.update(dict(zip(pars,np.exp(x))),**plan['fixed_parameters'])
    se.update(zip(pars,np.exp(x)*np.sqrt(V.diagonal())))
    est['information_condition_number']=np.linalg.cond(H)
    est['lag_q_correlation']=V[6,5]/np.sqrt(V[6,6]*V[5,5])
    for key in plan['reported_parameters']:
        flag('parameter:'+key,'ESTIMATED' if key in pars else 'FIXED_BY_DESIGN' if key in est else 'OUTSIDE_DECLARED_MODEL')
    for key in plan['reporting']['model_fit']['terms']:
        fit.append(dict(scenario=sc,term=key,estimate=est.get(key),standard_error=se.get(key)))
    def metric(st,key,val):pred.append(dict(scenario=sc,stratum=st,metric=key,value=val))
    z,wt=nodes(144)
    z=z*12
    wt=wt*12*np.exp(-z*z/2-lognorm)
    m=likelihood(test)[0](x,np.tile(w*z,(test.subject_id.nunique(),1)))
    test['mean_y']=np.exp(m+s*s/2)@wt
    test['p']=ndtr((np.log(test.l.values[:,None])-m)/s)@wt
    for r in test.itertuples():
        metric('sample:'+r.sample_id,'population_mean_mg_l',r.mean_y)
        metric('sample:'+r.sample_id,'probability_blq',r.p)
    for st,g in [('all',test),('early',test[test.t<=1]),('middle',test[(test.t>1)&(test.t<=5)]),('late',test[test.t>5])]:
        flag('prediction:'+st+':subjects','HOLDOUT_SUBJECTS',g.subject_id.nunique())
        flag('prediction:'+st+':samples','HOLDOUT_SAMPLES',len(g))
        metric(st,'mean_subject_negative_log_likelihood',-likelihood(g)[2](x,144).mean())
        metric(st,'mean_subject_log_rmse',np.sqrt((np.log(g.y/g.mean_y)**2).groupby(g.subject_id).mean()).mean())
        metric(st,'mean_predicted_blq_fraction',g.p.mean())
        metric(st,'observed_blq_fraction',1-g.q.mean())
for scenario in plan['scenarios']:model(scenario)

def area(points,stop=np.inf):
    # Average coincident times before applying the partial interval rule.
    grouped={}
    for t,c in points: grouped.setdefault(t,[]).append(c)
    points=sorted((t,np.mean(cs)) for t,cs in grouped.items())
    total=0
    for (t,a),(u,b) in zip(points,points[1:]):
        if t>=stop: break
        length=min(u,stop)-t
        if a>b>0:
            k=np.log(b/a)/(u-t)
            total+=a*np.expm1(k*length)/k
        else:
            total+=length*(a+.5*(b-a)*length/(u-t))
    return total

ledger=read('assignment').merge(read('administration'),validate='one_to_one')
ex=read('sample_adjudication')
raw=read('raw_edc_extract').rename(columns=dict(Subj_Identifier='USUBJID',Period_Num='PERIOD',Nom_Hr='NOMTIME'))
keys=['USUBJID','PERIOD']
obs=raw[raw.Ev_Flag==0].merge(ledger[keys+['ASSIGNED_TREATMENT']],on=keys).merge(ex,on=keys+['NOMTIME'],how='left')
log=[dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,action_taken=r.DECISION,defect_type='SPECIMEN_IDENTITY_DISCREPANCY',rationale=r.SOURCE+' '+r.REASON) for r in obs[obs.DECISION.notna()].itertuples()]
obs['c']=pd.to_numeric(obs.CONC_ng_mL,errors='coerce')
profiles={}
signals=[]
tails=[]
for (sid,per),g in obs[obs.DECISION.isna()].groupby(keys):
    pos=sorted((r.Act_Time_hr,r.NOMTIME,r.c) for r in g.itertuples() if r.c>0 and r.NOMTIME>0 and r.Act_Time_hr>0 and r.LLOQ_Flag_Raw==0)
    if not pos: continue
    peak=max(c for t,n,c in pos)
    tp=min(t for t,n,c in pos if c==peak)
    def signal(kind,p,r):
        signals.append(dict(usubjid=sid,period=int(per),earlier_nominal_h=p[1],later_nominal_h=r[1],signal=kind,action='RETAIN_AND_REVIEW',rationale=f'Recorded times {p[0]} to {r[0]} h with concentrations {p[2]} to {r[2]} ng/mL. No confirmed source correction.'))
    order=sorted(pos,key=lambda row:(row[1],row[0]))
    for p,r in zip(order,order[1:]):
        if r[1]>p[1] and r[0]<p[0]:signal('SAMPLE_ORDER_INVERSION',p,r)
    capped=pos.copy()
    for i,(p,r) in enumerate(zip(pos,pos[1:]),1):
        if r[0]>p[0]>tp and r[2]>=1.5*p[2] and r[2]-p[2]>=max(.5,.02*peak):
            signal('POST_PEAK_RISE',p,r)
            capped[i]=(r[0],r[1],p[2])
    if capped!=pos:
        tails.append([area([(t,c) for t,n,c in records if t>=tp]) for records in (pos,capped)])
    if per==1:
        points=[(t,c) for t,n,c in pos]
        points.extend((r.Act_Time_hr,0.) for r in g.itertuples() if r.LLOQ_Flag_Raw and r.Act_Time_hr<pos[0][0])
        anchor=g[g.NOMTIME==0].c
        assert len(anchor)==1
        points.append((0.,anchor.iloc[0]))
        profiles[sid]=(peak,area(points,24) if pos[-1][0]>=24 else 0,g.BodyWt_kg.iloc[0],g.CrCL_mL_min.iloc[0])
window=[]
rows=[]
for r in ledger[ledger.PERIOD==1].itertuples():
    peak,auc,wt,renal=profiles.get(r.USUBJID,(0,0,None,None))
    eligible=r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN' and r.ADMINISTERED_DOSE_MG>0
    window.append(dict(usubjid=r.USUBJID,assigned_cohort=r.ANALYSIS_COHORT,eligible_cmax=bool(eligible and peak>0),eligible_window_auc=bool(eligible and auc>0)))
    if eligible and auc>0:
        rows.append(dict(trt=r.ASSIGNED_TREATMENT,matched=r.ADMINISTERED_DOSE_MG==r.PRESCRIBED_DOSE_MG,y=np.log(auc/r.ADMINISTERED_DOSE_MG),wt=wt,renal=renal))
ev['window_analysis_set']=window
data=pd.DataFrame(rows)
sens=[]
for trt,g in data.groupby('trt'):
    gm=np.exp(g.y.mean())
    matched=g[g.matched]
    mgm=np.exp(matched.y.mean()) if len(matched) else None
    sens.append(dict(assigned_treatment=trt,n_observed=len(g),n_dose_matched=len(matched),observed_gmean_auc_per_mg=gm,dose_matched_gmean_auc_per_mg=mgm,dose_match_ratio=mgm/gm if mgm else None))
ev['dose_match_sensitivity']=sens
g=data[(data.wt>0)&(data.renal>0)]
X=np.column_stack([np.ones(len(g)),np.log(g.wt/70),np.log(g.renal/90)])
coef,_,rank,_=np.linalg.lstsq(X,g.y,rcond=None)
assert len(g)>=10 and rank==3
ev['covariate_screen_fit']=[dict(model='LOG_AUC_PER_MG',subjects=len(g),design_rank=int(rank),log_weight_crcl_correlation=np.corrcoef(X[:,1:].T)[0,1],weight_coefficient=coef[1],crcl_coefficient=coef[2],residual_log_rmse=np.sqrt(np.mean((g.y-X@coef)**2)))]
ops=dict(n_assigned_subjects=ledger.USUBJID.nunique(),n_randomized_subjects=ledger[ledger.ANALYSIS_COHORT=='RANDOMIZED'].USUBJID.nunique(),n_exploratory_subjects=ledger[ledger.ANALYSIS_COHORT=='EXPLORATORY_LEAD_IN'].USUBJID.nunique(),n_documented_dose_modifications=int((ledger.ADMINISTERED_DOSE_MG!=ledger.PRESCRIBED_DOSE_MG).sum()),n_confirmed_samples_excluded=len(log),n_assigned_treatment_discrepancies=int((obs.Trt_Arm_Raw!=obs.ASSIGNED_TREATMENT).sum()),n_primary_evaluable_first_period_auc_window=len(rows),n_primary_evaluable_first_period_cmax=sum(r['eligible_cmax'] for r in window))
gm1,gm2=np.exp(np.log(tails).mean(axis=0)) if tails else (None,None)
tail=dict(findings=signals,sensitivity=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=gm1,capped_tail_auc_gmean_h_ng_ml=gm2))
metrics=dict(n_evaluable_window_auc=len(data),gmean_auc_window_per_mg=np.exp(data.y.mean()),log_crcl_exposure_association_adjusted_for_log_wt=coef[2],model_scope='DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN')
print(metrics,ops,tail['sensitivity'],len(signals))
solution=dict(task_id='d2_tierc_052',metrics=metrics,benchmark_evidence=ev,operations_review=ops,pk_tail_review=tail,data_exclusion_log=log,
execution_metadata=dict(script_path='run_analysis.py',seed=203485,software_stack='Python 3, NumPy, SciPy, pandas'),
assumptions_and_deviations=[
'Assignment and administration ledgers define treatment, population and dose. Subjects without delivered samples remain in accounting with neither endpoint evaluable.',
'Use recorded elapsed hours with measured predose and leading BLQ set to zero. Omit later BLQ and require quantified coverage through 24 h. Retain unresolved time inversions and rises. Capping is confined to paired tail sensitivity.',
'The separate model uses training subjects for fitting and marginal population predictions for holdout subjects under each documented clock. Adaptive transformed Gauss-Legendre quadrature was checked against adaptive integration on standardized eta.',
'Only apparent oral parameters and clearance variability are supported. Vp/F is fixed. Absolute bioavailability, other random effects, their correlations and covariate effects cannot be inferred from this model.'],
regulatory_conclusion='The synthetic first-period regression describes a weight-adjusted association of the renal proxy with exposure. It cannot establish causality or justify a renal dose adjustment.')
for name,obj in [('solution',solution),('script_metrics',metrics)]:
    Path(name+'.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
