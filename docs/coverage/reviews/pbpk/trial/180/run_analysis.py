import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json, hashlib, itertools, jsonschema
import pandas as pd
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, brentq
from scipy.special import ndtr
schema=json.load(open('solution_schema.json'))
plan=json.load(open('docs/analysis_plan.json'))
D=plan['diagnostic']
M=json.load(open('docs/model_plan.json'))
E={k:[] for k in schema['properties']['benchmark_evidence']['properties']}
def read(name):return pd.read_csv('data/'+name+'.csv',float_precision='round_trip')
keys=['USUBJID','PERIOD']
led=read('assignment').merge(read('administration'),on=keys,validate='1:1')
obs=read('raw_edc_extract').query('Ev_Flag==0').rename(columns=dict(Subj_Identifier='USUBJID',Period_Num='PERIOD',Nom_Hr='NOMTIME',Act_Time_hr='t',LLOQ_Flag_Raw='blq'))
obs=obs.merge(led[keys+['ADMINISTERED_DOSE_MG','ASSIGNED_TREATMENT']],on=keys,validate='m:1').merge(read('sample_adjudication'),on=keys+['NOMTIME'],how='left',validate='m:1')
excluded=obs[obs.DECISION=='EXCLUDE_SAMPLE']
log=[dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,action_taken=r.DECISION,defect_type='SPECIMEN_IDENTITY',rationale=r.REASON) for r in excluded.itertuples()]
data=obs.drop(excluded.index).copy()
data['c']=pd.to_numeric(data.CONC_ng_mL.where(data.blq==0))
post=data.query('t>0 and NOMTIME>0')
quant=post.query('c>0')
def gm(a):return np.exp(np.log(a).mean()) if len(a) else None
def auc(t,c,end=np.inf):
    total=0.
    for x,y,a,b in zip(t,t[1:],c,c[1:]):
        if x>=end:break
        if y<=x:continue
        h=min(y,end)-x
        if a>b>0:
            k=np.log(b/a)/(y-x)
            total+=a*np.expm1(k*h)/k
        else:total+=h*(a+.5*(b-a)*h/(y-x))
    return total
findings=[]
tails=[]
for (u,p),g in quant.groupby(keys):
    def flag(a,b,signal):
        findings.append(dict(usubjid=u,period=p,earlier_nominal_h=a.NOMTIME,later_nominal_h=b.NOMTIME,signal=signal,action='RETAIN_AND_REVIEW',rationale=f'Recorded times {a.t} to {b.t} h and concentrations {a.c} to {b.c} ng/mL meet {signal} criteria. Cause unresolved.'))
    rows=list(g.sort_values(['NOMTIME','t']).itertuples())
    for a,b in zip(rows,rows[1:]):
        if b.NOMTIME>a.NOMTIME and b.t<a.t: flag(a,b,'SAMPLE_ORDER_INVERSION')
    rows.sort(key=lambda r:r.t)
    peak=max(rows,key=lambda r:r.c)
    caps={}
    for a,b in zip(rows,rows[1:]):
        if b.t>a.t>peak.t and b.c>=1.5*a.c and b.c-a.c>=max(25,.02*peak.c):
            flag(a,b,'POST_PEAK_RISE')
            caps[b.Index]=a.c
    if caps:
        tail=[r for r in rows if r.t>=peak.t]
        t=[r.t for r in tail]
        tails.append((auc(t,[r.c for r in tail]),auc(t,[caps.get(r.Index,r.c) for r in tail])))
sens=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=gm([x for x,y in tails]),capped_tail_auc_gmean_h_ng_ml=gm([y for x,y in tails]))
groups=dict(tuple(data.query('PERIOD==1').groupby('USUBJID')))
dose_sets={}
W=E['window_analysis_set']
for r in led.query('PERIOD==1').itertuples():
    u=r.USUBJID
    dose=r.ADMINISTERED_DOSE_MG
    good=False
    area=None
    if u in groups and dose>0 and r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN':
        g=groups[u].copy()
        times=g.query('t>0 and NOMTIME>0 and c>0').t
        good=len(times)>0
        if good and times.max()>=24:
            g.loc[(g.blq==1)&(g.t<times.min()),'c']=0
            s=g.groupby('t').c.mean().dropna()
            if 0 not in s:s.loc[0]=0
            s=s.sort_index()
            area=auc(s.index.to_numpy(),s.to_numpy(),24)
    W.append(dict(usubjid=u,assigned_cohort=r.ANALYSIS_COHORT,eligible_cmax=good,eligible_window_auc=area is not None))
    if area and area>0:
        all_d,matched=dose_sets.setdefault(r.ASSIGNED_TREATMENT,([],[]))
        all_d.append(area/dose)
        if dose==r.PRESCRIBED_DOSE_MG:matched.append(area/dose)
for tr,(a,b) in dose_sets.items():
    E['dose_match_sensitivity'].append(dict(assigned_treatment=tr,n_observed=len(a),n_dose_matched=len(b),observed_gmean_auc_per_mg=gm(a),dose_matched_gmean_auc_per_mg=gm(b),dose_match_ratio=gm(b)/gm(a) if b else None))
ops=dict(zip(schema['properties']['operations_review']['required'],[
led.USUBJID.nunique(),*[led[led.ANALYSIS_COHORT==k].USUBJID.nunique() for k in ('RANDOMIZED','EXPLORATORY_LEAD_IN')],
(led.ADMINISTERED_DOSE_MG!=led.PRESCRIBED_DOSE_MG).sum(),len(log),(obs.Trt_Arm_Raw!=obs.ASSIGNED_TREATMENT).sum(),sum(r['eligible_window_auc'] for r in W),sum(r['eligible_cmax'] for r in W)]))
first=post.query('PERIOD==1')
eligible=first[(first.ADMINISTERED_DOSE_MG==D['dose_mg'])&first.BodyWt_kg.between(*D['fit_weight_range_kg'])]
ids=sorted(eligible.USUBJID.unique(),key=lambda u:(hashlib.sha256(u.encode()).digest(),u))
n=len(ids)//4
E['population']=[dict(usubjid=u,split='HOLDOUT' if i<n else 'TRAIN') for i,u in enumerate(ids)]
def bins(subjects):
    out=[]
    for t,g in eligible[eligible.USUBJID.isin(subjects)].groupby('NOMTIME'):
        cens=bool(g.blq.mean()>=.5)
        out.append(dict(nominal_time_h=t,recorded_time_h=g.t.median(),n_observations=len(g),censored=cens,quantified_median_ng_ml=None if cens else g.c.fillna(0).median()))
    return out
T=E['training_bins']=bins(ids[n:])
H=E['holdout_bins']=bins(ids[:n])
def residual(x,model,rows):
    cl,v,ka=np.exp(x)
    candidate=model=='candidate'
    q=.6*cl if candidate else 0.
    A=np.array([[-ka,0,0],[ka,-(cl+q)/v,q/(1.2*v)],[0,q/v,-q/(1.2*v)]])
    def cp(t):return expm(A*t)[1,0]*100000/v
    res=[]
    for r in rows:
        t=r['recorded_time_h']
        pred=cp(t)+(.38*cp(t-5) if candidate and t>5 else 0)
        e=np.log(max(.25,pred)/(r['quantified_median_ng_ml'] or 25))
        res.append(max(0,e) if r['censored'] else e)
    return np.array(res)
def count(rows):return sum(r['censored'] for r in rows)
metrics=dict.fromkeys(schema['properties']['metrics']['required'])
metrics.update(period1_postdose_blq_pct=100*first.blq.mean(),training_subject_count=len(ids)-n,holdout_subject_count=n,training_censored_bin_count=count(T),holdout_censored_bin_count=count(H),fit_status='INSUFFICIENT_DATA')
pars={'starter':np.log(list(D['starter'].values()))}
if len(ids)>=16 and len(T)-count(T)>=3 and H:
    for name in ('candidate','refitted_baseline'):
        spec=D[name]
        fits=[least_squares(residual,np.log(x),bounds=np.log(spec['bounds']),args=(name,T),loss='soft_l1',f_scale=.2,ftol=1e-12) for x in spec['initial_parameters']]
        best=min((f for f in fits if f.success),key=lambda f:f.cost,default=None)
        if best is None:
            metrics.update(fit_status='OPTIMIZER_DID_NOT_COMPLETE')
            break
        pars[name]=best.x
        print(name,np.exp(best.x),best.cost)
        if name=='candidate':cost=best.cost
    else:metrics.update(fit_status='AGGREGATE_FIT_COMPLETE',training_candidate_soft_l1_loss=cost,identifiability_limit='ADDITIVE_PULSE_DOES_NOT_IDENTIFY_BILIARY_RECYCLING')
def rms(x):return np.sqrt(np.mean(np.square(x))) if len(x) else None
scored=[]
for name in ('starter','candidate','refitted_baseline'):
    err=[None]*len(H)
    if len(pars)==3:
        err=residual(pars[name],name,H)
        metrics['heldout_'+name+'_log_rmse']=rms(err)
        if name=='candidate':
            scored=[e for r,e in zip(H,err) if not r['censored']]
            metrics['holdout_candidate_quantified_log_rmse']=rms(scored)
    for r,e in zip(H,err):r[name+'_log_residual']=e
neg=sum(e< -1e-8 for e in scored)
pos=sum(e>1e-8 for e in scored)
E['residual_direction']=[dict(diagnostic='QUANTIFIED_HOLDOUT_BINS',n_quantified_scored=len(scored),n_negative=neg,n_positive=pos,direction='NOT_EVALUABLE' if not scored else 'ALL_UNDERPREDICTED' if neg==len(scored) else 'ALL_OVERPREDICTED' if pos==len(scored) else 'OTHER')]

def accepted(name):
    return read('model/pbpk_'+name).query("record_status=='ACCEPTED'")
phys=accepted('physiology')
events=accepted('events')
cal='CALIBRATION'
obs2=accepted('observations').query("scenario_id=='CALIBRATION' and endpoint=='plasma_mg_l' and value>0").dropna(subset=['actual_time_h','value'])
times=obs2.actual_time_h.to_numpy()
grid=M['holdout_times_h']
factors=list(itertools.product(*M['uncertainty']['factors'].values()))
P={}
B={}
def issue(s):
    for k in M['physiology_units']:
        if not np.isfinite(P[s].get(k,np.nan)):return 'physiology.'+k
    for typ,num in M['scenarios'][s]['event_counts'].items():
        rows=[r for r in B[s] if r.event_type==typ]
        if sorted(r.event_index for r in rows)!=list(range(1,num+1)) or any(not np.isfinite(r.actual_time_h) or (typ=='DOSE' and not r.dose_mg>0) for r in rows):return 'events.'+typ
    if s==cal and len(set(times))<6:return 'observations.plasma_mg_l'
def row(section,*values):
    names=M['model_sections'][section]['properties']
    out=dict.fromkeys(names)
    out.update(zip(names,values))
    E[section].append(out)
    return out
def simulate(s,x,pair,clock):
    vb,vl,vm,ql,qm,kl,km,ka,loss,empty,ret=[P[s][k] for k in M['physiology_units']]
    ql*=pair[0]
    kl*=pair[1]
    cl,f=x
    # gut, blood, liver, muscle, metabolized, fecal, bile, plasma AUC, hepatic AUC
    A=np.zeros((9,9))
    def transfer(i,j,k):
        A[i,i]-=k
        A[j,i]+=k
    transfer(0,2,ka)
    transfer(0,5,loss)
    for i,q,v,k in [(2,ql,vl,kl),(3,qm,vm,km)]:
        transfer(1,i,q/vb)
        transfer(i,1,q/(v*k))
    transfer(2,4,cl*(1-f)/(vl*kl))
    transfer(2,6,cl*f/(vl*kl))
    A[7,1]=1/vb
    A[8,2]=1/vl
    y=np.zeros(9)
    last=dose=0
    trajectory={}
    jumps={}
    for t in sorted(set(clock)|{r.actual_time_h for r in B[s]}):
        y=expm(A*(t-last))@y
        last=t
        for r in B[s]:
            if r.actual_time_h!=t:continue
            before=y.copy()
            if r.event_type=='DOSE':
                dose+=r.dose_mg
                y[0]+=r.dose_mg
            else:
                amount=empty*y[6]
                y[6]-=amount
                y[0]+=ret*amount
                y[5]+=(1-ret)*amount
            jumps[r.source_id]=[*((y-before)[[0,6,5]]),y[2],y[1]/vb]
        residual_mg=y[:7].sum()-dose
        assert abs(residual_mg)<.0002 and y.min()>=-.0002
        trajectory[t]=[*y[:6],dose,residual_mg,y[1]/vb,y[2]/vl,y[7],y[8],y[6]]
    return np.array([trajectory[t] for t in clock]),jumps
def limits(means):
    if max(means)==0:return [0.,0.]
    mu=np.log(means[means>0])
    sd=M['uncertainty']['plasma_log_assay_sd']
    return [np.exp(brentq(lambda z:ndtr((z-mu)/sd).mean()-p,mu.min()-10*sd,mu.max()+10*sd)) for p in (.05,.95)]
for s in M['scenarios']:
    P[s]=phys[phys.scenario_id==s].set_index('parameter').value.to_dict()
    B[s]=list(events[events.scenario_id==s].itertuples())
    problem=issue(s)
    if s==cal:
        blocked=problem
        row('model_scope',s,'FIT_UNSUPPORTED' if problem else 'FIT_COMPLETE',problem,'FIXED_SOURCE_PHYSIOLOGY')
        fit=row('model_fit',cal)
        fit['calibration_rows']=len(times)
        if problem:continue
        parameters=[]
        for pair in factors:
            def errors(x):
                return np.log(simulate(cal,x,pair,times)[0][:,8]/obs2.value.to_numpy())
            result=least_squares(errors,M['fit']['initial'],bounds=M['fit']['bounds'],diff_step=1e-5,ftol=1e-12)
            assert result.success
            parameters.append(result.x)
            if pair==(1,1):
                cl,f=result.x
                fit.update(total_hepatic_cl_l_h=cl,biliary_fraction=f,first_meal_recycling_product=f*P[s]['meal_emptying_fraction'],log_rmse=rms(result.fun),max_training_mass_residual_mg=max(abs(simulate(s,result.x,pair,times)[0][:,7])))
        continue
    if blocked and not problem:problem='calibration_fit'
    row('model_scope',s,'PREDICTION_UNSUPPORTED' if problem else 'PREDICTION_CONDITIONAL',problem,'CONDITIONAL_PHYSIOLOGY_ENSEMBLE')
    if not problem:
        ensemble=[simulate(s,x,pair,grid) for x,pair in zip(parameters,factors)]
        stack=np.stack([a for a,b in ensemble])
        nominal,jumps=ensemble[factors.index((1,1))]
    for r in B[s]:
        row('model_events',s,r.source_id,None if pd.isna(r.actual_time_h) else r.actual_time_h,*([] if problem else jumps[r.source_id]))
    for i,t in enumerate(grid):
        if problem:
            row('model_prediction',s,t)
            continue
        h=stack[:,i,9]
        aucs=stack[:,i,10].reshape(3,3)
        z=row('model_prediction',s,t,*nominal[i],*limits(stack[:,i,8]),min(h),max(h),np.ptp(aucs.mean(axis=1)),np.ptp(aucs.mean(axis=0)))
        mass=sum(z[k+'_mg'] for k in ['gut','blood','liver','muscle','metabolized','fecal','bile'])
        actual=sum(r.dose_mg for r in B[s] if r.event_type=='DOSE' and r.actual_time_h<=t)
        assert actual==z['dose_to_date_mg'] and abs(mass-actual)<.0002 and abs(mass-actual-z['mass_residual_mg'])<.0002
solution=dict(task_id=plan['task_id'],metrics=metrics,benchmark_evidence=E,operations_review=ops,data_exclusion_log=log,pk_tail_review=dict(findings=findings,sensitivity=sens),execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python, pandas, NumPy, SciPy, jsonschema'),assumptions_and_deviations=[
'Only adjudicated samples were excluded. Retained unresolved rises and time inversions on recorded clocks. Used zero anchors for isolated doses if needed and assay flags for BLQ.',
'The starter uses typical values with slow absorption (0.05/h), high clearance (120 L/h) and large volume (800 L). Its single input cannot reproduce a second peak. Aggregate median fits cannot estimate random effects or validate the starter error model.',
'Adding 38% of the original input at 5 h without subtracting biliary mass can mimic delayed absorption. A single oral dose median cannot distinguish recycling from other delayed inputs or identify biliary fraction. Distribution ratios are fixed.',
'The separate synthetic PBPK model estimates clearance and biliary fraction conditional on supplied physiology, emptying and return. Its assay intervals depend on the nine equally weighted settings and log error SD. These data do not establish individual variability, independent organ parameters or clinical validity.',
]+[r['scenario_id']+' withheld due to missing or inadequate '+r['source_issue']+'. Nominal times were never substituted.' for r in E['model_scope'] if r['source_issue']],regulatory_conclusion='These simulated aggregate diagnostics and conditional predictions do not establish clinical efficacy, dosing recommendations or regulatory equivalence.')
output=json.loads(json.dumps(solution,default=lambda x:x.item(),allow_nan=False))
jsonschema.validate(output,schema)
for name,obj in [('solution',output),('script_metrics',output['metrics'])]:
    with open(name+'.json','w') as file:json.dump(obj,file,indent=2)
print(metrics,ops,E['model_fit'],E['model_scope'])
