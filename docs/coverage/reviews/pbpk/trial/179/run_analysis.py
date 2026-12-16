import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json,hashlib,itertools
import numpy as np,pandas as pd
from scipy.optimize import least_squares,brentq
from scipy.special import ndtr
from scipy.integrate import odeint
from math import log,exp
import jsonschema
def read(name):return json.load(open(name+'.json'))
plan=read('docs/analysis_plan')
diag=plan['diagnostic']
model=read('docs/model_plan')
e={k:[] for k in read('docs/evaluation_contract')['sections']}
schema=read('solution_schema')
def row(section,*values):
    keys=schema['properties']['benchmark_evidence']['properties'][section]['items']['properties']
    d=dict(zip(keys,values,strict=True))
    e[section].append(d)
    return d
def csv(name):return pd.read_csv('data/'+name+'.csv')
key=['USUBJID','PERIOD']
ledger=csv('assignment').merge(csv('administration'),on=key,validate='1:1')
cols='Subj_Identifier Period_Num Trt_Arm_Raw Nom_Hr Act_Time_hr Ev_Flag CONC_ng_mL LLOQ_Flag_Raw BodyWt_kg'.split()
obs=pd.read_csv(plan['primary_data'],usecols=cols).rename(columns=dict(zip(cols,key+'raw NOMTIME t event y blq wt'.split())))
obs=obs[obs.event==0].merge(ledger,on=key,validate='m:1').merge(csv('sample_adjudication'),on=key+['NOMTIME'],how='left',validate='m:1')
removed=obs[obs.DECISION=='EXCLUDE_SAMPLE']
actions=[dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,defect_type='SPECIMEN_IDENTITY',action_taken=r.DECISION,rationale=r.REASON) for r in removed.itertuples()]
post=obs[(obs.DECISION.isna())&(obs.t>0)&(obs.NOMTIME>0)].copy()
post.y=pd.to_numeric(post.y,errors='coerce').mask(post.blq==1,0)
assert post.y.notna().all()
def gm(x):return np.exp(np.mean(np.log(x))) if len(x) else None
def auc(points,end=np.inf):
    unique={}
    for t,y in points: unique.setdefault(t,[]).append(y)
    a=0
    for i,(t,v) in enumerate(sorted(unique.items())):
        y=sum(v)/len(v)
        if i:
            h=min(t,end)-s
            if x>y>0:
                k=log(y/x)/(t-s)
                a+=x*np.expm1(k*h)/k
            else:a+=h*(x+.5*(y-x)*h/(t-s))
        if t>=end:break
        s,x=t,y
    return a
profiles={}
for u,p,t,n,y in post[['USUBJID','PERIOD','t','NOMTIME','y']].itertuples(index=False,name=None):
    profiles.setdefault((u,p),[]).append((t,n,y))
findings=[]
tails=[]
windows={}
for (u,p),samples in profiles.items():
    q=sorted(r for r in samples if r[2]>0)
    if not q:continue
    if p==1:
        windows[u]=auc([(0,0)]+[(t,y) for t,n,y in samples if y>0 or t<q[0][0]],24) if q[-1][0]>=24 else None
    peak,_,mx=max(q,key=lambda r:r[2])
    def flag(sig,a,b):
        findings.append(dict(usubjid=u,period=p,earlier_nominal_h=a[1],later_nominal_h=b[1],signal=sig,action='RETAIN_AND_REVIEW',rationale=f'Recorded {a[0]} to {b[0]} h with {a[2]} to {b[2]} ng/mL. Cause unconfirmed, verify source.'))
    nom=sorted(q,key=lambda r:(r[1],r[0]))
    for a,b in zip(nom,nom[1:]):
        if b[1]>a[1] and b[0]<a[0]:flag('SAMPLE_ORDER_INVERSION',a,b)
    caps={}
    for i,(a,b) in enumerate(zip(q,q[1:])):
        if b[0]>a[0]>peak and b[2]>=1.5*a[2] and b[2]-a[2]>=max(25,.02*mx):
            flag('POST_PEAK_RISE',a,b)
            caps[i+1]=a[2]
    if caps:
        tails.append([auc([(t,c.get(i,y)) for i,(t,n,y) in enumerate(q) if t>=peak]) for c in ({},caps)])
review=dict(findings=findings,sensitivity=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=gm([x for x,y in tails]),capped_tail_auc_gmean_h_ng_ml=gm([y for x,y in tails])))
groups={}
for r in ledger[ledger.PERIOD==1].itertuples():
    u=r.USUBJID
    ok=r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN' and r.ADMINISTERED_DOSE_MG>0
    valid=ok and windows.get(u)!=None
    row('window_analysis_set',u,r.ANALYSIS_COHORT,ok and u in windows,valid)
    if valid:
        x=windows[u]/r.ADMINISTERED_DOSE_MG
        allx,matched=groups.setdefault(r.ASSIGNED_TREATMENT,([],[]))
        allx.append(x)
        if r.ADMINISTERED_DOSE_MG==r.PRESCRIBED_DOSE_MG:matched.append(x)
for tr,(x,y) in groups.items():row('dose_match_sensitivity',tr,len(x),len(y),gm(x),gm(y),gm(y)/gm(x) if y else None)
def count(c):return ledger[ledger.ANALYSIS_COHORT==c].USUBJID.nunique()
ops=dict(n_assigned_subjects=ledger.USUBJID.nunique(),n_randomized_subjects=count('RANDOMIZED'),n_exploratory_subjects=count('EXPLORATORY_LEAD_IN'),n_documented_dose_modifications=(ledger.ADMINISTERED_DOSE_MG!=ledger.PRESCRIBED_DOSE_MG).sum(),n_confirmed_samples_excluded=len(actions),n_assigned_treatment_discrepancies=(obs.raw!=obs.ASSIGNED_TREATMENT).sum(),n_primary_evaluable_first_period_auc_window=sum(d['eligible_window_auc'] for d in e['window_analysis_set']),n_primary_evaluable_first_period_cmax=sum(d['eligible_cmax'] for d in e['window_analysis_set']))
first=post[post.PERIOD==diag['period']]
cohort=first[first.wt.between(*diag['fit_weight_range_kg'])&(first.ADMINISTERED_DOSE_MG==diag['dose_mg'])]
ids=sorted(cohort.USUBJID.unique(),key=lambda x:(hashlib.sha256(x.encode()).digest(),x))
h=len(ids)//4
for i,u in enumerate(ids):row('population',u,'HOLDOUT' if i<h else 'TRAIN')
L=diag['lloq_ng_ml']
def bins(name,subjects):
    data=[]
    for n,g in cohort[cohort.USUBJID.isin(subjects)].groupby('NOMTIME'):
        c=bool(g.blq.mean()>=.5)
        med=None if c else g.y.median()
        row(name,n,g.t.median(),len(g),c,med,*([None]*3 if name=='holdout_bins' else []))
        data.append([g.t.median(),med or L,c])
    return np.array(data).reshape(-1,3).T
train=bins('training_bins',ids[h:])
hold=bins('holdout_bins',ids[:h])
def residual(theta,data):
    cl,v,ka=np.exp(theta)
    t,y,c=data
    k=cl/v
    diff=abs(k-ka)
    pred=1000*diag['dose_mg']*ka/v*np.exp(-min(k,ka)*t)*(-np.expm1(-diff*t)/diff if diff else t)
    z=np.log(np.maximum(.01*L,pred)/y)
    return np.where(c,np.maximum(z,0),z)
def fit(name):
    spec=diag[name]
    fits=[least_squares(residual,np.log(x),args=(train,),bounds=np.log(spec['bounds']),loss='soft_l1',f_scale=.2,max_nfev=3000) for x in spec['initial_parameters']]
    return min((f for f in fits if f.success),key=lambda f:f.cost,default=None)
def rms(z):return np.sqrt(np.mean(np.square(z))) if len(z) else None
m=dict.fromkeys(schema['properties']['metrics']['properties'])
m.update(period1_postdose_blq_pct=100*first.blq.mean(),training_subject_count=len(ids)-h,holdout_subject_count=h,training_censored_bin_count=int(train[2].sum()),holdout_censored_bin_count=int(hold[2].sum()),fit_status='INSUFFICIENT_DATA')
z=np.array([])
if len(ids)>=16 and (train[2]==0).sum()>=3 and h:
    cand,base=map(fit,['candidate','refitted_baseline'])
    m['fit_status']='OPTIMIZER_DID_NOT_COMPLETE'
    if cand and base:
        for name,x in [('starter',np.log(list(diag['starter'].values()))),('refitted_baseline',base.x),('candidate',cand.x)]:
            err=residual(x,hold)
            m['heldout_'+name+'_log_rmse']=rms(err)
            for d,v in zip(e['holdout_bins'],err):d[name+'_log_residual']=v
        z=err[hold[2]==0]
        m.update(holdout_candidate_quantified_log_rmse=rms(z),training_candidate_soft_l1_loss=cand.cost,fit_status='AGGREGATE_FIT_COMPLETE',identifiability_limit='ONE_OCCASION_CANNOT_IDENTIFY_INDUCTION')
        print('candidate and baseline',np.exp(cand.x),np.exp(base.x))
neg,pos=(z< -1e-8).sum(),(z>1e-8).sum()
row('residual_direction','QUANTIFIED_HOLDOUT_BINS',len(z),neg,pos,'NOT_EVALUABLE' if not len(z) else 'ALL_UNDERPREDICTED' if neg==len(z) else 'ALL_OVERPREDICTED' if pos==len(z) else 'OTHER')
print(m,ops,review['sensitivity'],e['dose_match_sensitivity'],flush=True)
# Independent repeated-dose substudy
def accepted(name):
    x=csv('model/pbpk_'+name)
    return x[x.record_status=='ACCEPTED']
phys,events,assays=map(accepted,['physiology','events','observations'])
cal='CALIBRATION'
assays=assays[(assays.scenario_id==cal)&np.isfinite(assays.actual_time_h)&np.isfinite(assays.value)&(assays.value>0)]
obsrows=list(assays.itertuples())
spec=model['fit']
P={}
D={}
issues={}
for s,sc in model['scenarios'].items():
    p=P[s]=dict(zip(phys[phys.scenario_id==s].parameter,phys[phys.scenario_id==s].value))
    doses=D[s]=list(events[events.scenario_id==s].sort_values('actual_time_h').itertuples())
    for k in model['physiology_units']:
        if not np.isfinite(p.get(k,np.nan)) or p[k]<=0:issues.setdefault(s,'physiology.'+k)
    for typ,num in sc['event_counts'].items():
        sub=[r for r in doses if r.event_type==typ]
        if sorted(r.event_index for r in sub)!=list(range(1,num+1)) or any(not np.isfinite(r.actual_time_h) or not (r.dose_mg>0 and np.isfinite(r.dose_mg)) for r in sub):
            issues.setdefault(s,'events.'+typ)
    if s==cal:
        for endpoint,n in spec['minimum_distinct_times'].items():
            if assays[assays.endpoint==endpoint].actual_time_h.nunique()<n:issues.setdefault(s,'observations.'+endpoint)
        row('model_scope',s,'FIT_UNSUPPORTED' if s in issues else 'FIT_COMPLETE',issues.get(s),'FIXED_SOURCE_PHYSIOLOGY')
    else:
        if cal in issues:issues.setdefault(s,'calibration_fit')
        row('model_scope',s,'PREDICTION_UNSUPPORTED' if s in issues else 'PREDICTION_CONDITIONAL',issues.get(s),'CONDITIONAL_PHYSIOLOGY_ENSEMBLE')
def simulate(s,factors,params,times):
    vb,vl,vm,ql,qm,kl,km,ka,loss,ec=[P[s][k] for k in model['physiology_units']]
    ql*=factors[0]
    kl*=factors[1]
    cl,emax,turn=params
    def rhs(t,y):
        g,b,l,m,met,f,E,pa,ha=y
        cb=b/vb
        cv=l/(vl*kl)
        jl=ql*(cb-cv)
        jm=qm*(cb-m/(vm*km))
        elim=cl*E*cv
        return [-(ka+loss)*g,-jl-jm,jl+ka*g-elim,jm,elim,loss*g,turn*(1+emax*cv/(ec+cv)-E),cb,l/vl]
    y=np.zeros(9)
    y[6]=1
    now=total=0
    out={}
    def record(t,v):
        residual=sum(v[:6])-total
        assert abs(residual)<.0002 and min(v[:6])>=-.0002
        out[t]=[*v[:6],total,residual,v[1]/vb,v[2]/vl,v[7],v[8],v[6]]
    for r in D[s]+[None]:
        end=r.actual_time_h if r else max(times)
        if end>now:
            grid=sorted({t for t in times if now<t<end}|{end})
            result=odeint(rhs,y,[now]+grid,tfirst=True,rtol=1e-9,atol=1e-11,mxstep=10000)
            for t,y in zip(grid,result[1:]):record(t,y)
            y=y.copy()
            now=end
        if r:
            total+=r.dose_mg
            y[0]+=r.dose_mg
        record(now,y)
    return out
unc=model['uncertainty']
grid=model['holdout_times_h']
nom=(1.,1.)
params={}
if cal in issues:
    row('model_fit',cal,None,None,None,len(assays),None,None)
else:
    times=set(assays.actual_time_h)
    for f in itertools.product(*unc['factors'].values()):
        def errors(x):
            vals=simulate(cal,f,x,times)
            return [log(vals[r.actual_time_h][8 if r.endpoint=='plasma_mg_l' else 12]/r.value) for r in obsrows]
        opt=least_squares(errors,spec['initial'],bounds=spec['bounds'],diff_step=1e-4,ftol=1e-9,xtol=1e-8)
        assert opt.success
        params[f]=opt.x
        if f==nom:
            vals=simulate(cal,f,opt.x,times)
            row('model_fit',cal,*opt.x,len(assays),rms(opt.fun),max(abs(vals[t][7]) for t in times))
def mixture(x,q):
    if max(x)==0:return 0.
    logs=np.log(x[x>0])
    sd=unc['plasma_log_assay_sd']
    return exp(brentq(lambda z:ndtr((z-logs)/sd).mean()-q,min(logs)-10*sd,max(logs)+10*sd))
for s in D:
    if s==cal:continue
    if s not in issues:
        trajectories={f:simulate(s,f,x,grid) for f,x in params.items()}
        point=trajectories[nom]
    for r in D[s]:
        t=r.actual_time_h
        vals=[None]*5 if s in issues else [r.dose_mg,None,0.,point[t][2],point[t][8]]
        row('model_events',s,r.source_id,None if pd.isna(t) else t,*vals)
    for t in grid:
        if s in issues:
            row('model_prediction',s,t,*([None]*19))
            continue
        a=np.array([d[t] for d in trajectories.values()])
        area=a[:,10].reshape(3,3)
        d=row('model_prediction',s,t,*point[t],mixture(a[:,8],.05),mixture(a[:,8],.95),min(a[:,9]),max(a[:,9]),np.ptp(area.mean(axis=1)),np.ptp(area.mean(axis=0)))
        dose=sum(r.dose_mg for r in D[s] if r.actual_time_h<=t)
        balance=sum(d[k+'_mg'] for k in ['gut','blood','liver','muscle','metabolized','fecal'])-dose
        assert dose==d['dose_to_date_mg'] and abs(balance)<.0002 and abs(balance-d['mass_residual_mg'])<.0002
notes=[
'Isolated doses use zero at time zero with no carryover. Recorded elapsed times and unresolved concentrations stand. Only the confirmed samples were removed. Tail caps apply solely to the paired sensitivity.',
'Period 1 fixed-dose medians provide no between-occasion contrast to estimate induction. Oral apparent rates can also exchange labels. The candidate and baseline both use first-order one-compartment kinetics with distinct bounds. The starter fixes typical values and omits individual random effects for median scoring.',
'The independent organ model estimates clearance, maximal induction and turnover from calibration assays conditional on supplied physiology. Neither individual variability nor liver flow and partition distributions are estimated. Plasma intervals combine the nine refits and assay noise. Hepatic ranges reflect physiology scenarios alone.'
]+[f'{s} lacks support due to {issue}. No substitute value was imputed.' for s,issue in issues.items()]
sol=dict(task_id=plan['task_id'],metrics=m,data_exclusion_log=actions,assumptions_and_deviations=notes,regulatory_conclusion='The aggregate refits improve on the fixed starter with nearly identical held-out errors. These synthetic diagnostics cannot establish an induction mechanism or support clinical dose decisions.',execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python, NumPy, pandas, SciPy, jsonschema'),pk_tail_review=review,operations_review=ops,benchmark_evidence=e)
sol=json.loads(json.dumps(sol,default=lambda x:x.item(),allow_nan=False))
jsonschema.validate(sol,schema)
for path,obj in [('solution',sol),('script_metrics',sol['metrics'])]:
    with open(path+'.json','w') as stream:json.dump(obj,stream,indent=2)
print(e['model_scope'],e['model_fit'],{k:len(v) for k,v in e.items()})
