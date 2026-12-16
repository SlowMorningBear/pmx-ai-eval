#!/usr/bin/env python3
import json,os,math
from pathlib import Path
from collections import defaultdict
import pandas as pd,numpy as np
from scipy.stats import binomtest,hypergeom,binom,norm
from scipy.special import expit
os.chdir(Path(__file__).resolve().parent)
def read(f):return json.loads(Path(f).read_text())
schema=read('solution_schema.json')['properties']
tables=schema['benchmark_evidence']['properties']
E={k:[] for k in tables}
def add(table,*values):
 keys=tables[table]['items']['required']
 assert len(keys)==len(values)
 E[table].append(dict(zip(keys,values)))
plan=read('docs/analysis_plan.json')
S=plan['scenario']
task=plan['task_id']
target=S['target_auc_h_ng_ml']
rng=np.random.default_rng(S['seed'])
def csv(f):return pd.read_csv('data/'+f)
ledger=csv('assignment.csv').merge(csv('administration.csv'))
raw=csv(plan['primary_data'][5:])
raw.CONC_ng_mL=pd.to_numeric(raw.CONC_ng_mL,errors="coerce")
levels=raw.groupby('Subj_Identifier').ASSIGNED_DOSE_LEVEL.first() if 'ASSIGNED_DOSE_LEVEL' in raw else {}
excluded={(r.USUBJID,r.PERIOD,r.NOMTIME):r.REASON for r in csv('sample_adjudication.csv').itertuples() if r.DECISION.startswith('EXCLUDE_SAMPLE')}
treat={(r.USUBJID,r.PERIOD):r.ASSIGNED_TREATMENT for r in ledger.itertuples()}
profiles=defaultdict(list)
log=[]; findings=[]; tails=[]; discrepancies=0
for r in raw.itertuples():
 s,p,h,t,c=r.Subj_Identifier,r.Period_Num,r.Nom_Hr,r.Act_Time_hr,r.CONC_ng_mL
 if r.Ev_Flag:continue
 discrepancies+=r.Trt_Arm_Raw!=treat[s,p]
 if (s,p,h) in excluded:
  log.append(dict(usubjid=s,period=p,nominal_h=h,action_taken='EXCLUDE_SAMPLE',defect_type='SPECIMEN_IDENTITY',rationale=excluded[s,p,h]))
 elif r.LLOQ_Flag_Raw:profiles[s,p].append((t,h,None))
 elif not r.Mdv_Flag and np.isfinite(c):profiles[s,p].append((t,h,c))
def auc(rows,end):
 by=defaultdict(list)
 for t,h,c in rows:by[t].append(c)
 pts=sorted((t,sum(v)/len(v)) for t,v in by.items())
 if not pts or pts[-1][0]<end:return None
 a=0
 for (t,c),(u,d) in zip(pts,pts[1:]):
  if t>=end:break
  dt=min(end,u)-t
  if c>d>0:
   k=math.log(d/c)/(u-t)
   a+=c*math.expm1(k*dt)/k
  else:a+=dt*(c+(d-c)*dt/(u-t)/2)
 return a
def gm(v):return np.exp(np.mean(np.log(v))) if len(v) else None
groups=defaultdict(list); adj=defaultdict(list)
expl='EXPLORATORY_LEAD_IN'
for r in ledger.sort_values('USUBJID').itertuples():
 s,p=r.USUBJID,r.PERIOD
 rows=profiles[s,p]
 q=sorted(x for x in rows if x[0]>0 and x[1]>0 and x[2] and x[2]>0)
 peak=max((x[2] for x in q),default=0)
 tp=next((t for t,h,c in q if c==peak),0)
 caps={}
 for rise,seq in [(False,sorted(q,key=lambda x:(x[1],x[0]))),(True,q)]:
  for (t,h,c),(u,j,d) in zip(seq,seq[1:]):
   if rise:
    if not (tp<t<u and d>=1.5*c and d-c>=max(.5,.02*peak)):continue
    caps[u,j]=c
   elif not (j>h and u<t):continue
   findings.append(dict(usubjid=s,period=p,earlier_nominal_h=h,later_nominal_h=j,signal='POST_PEAK_RISE' if rise else 'SAMPLE_ORDER_INVERSION',action='RETAIN_AND_REVIEW',rationale=f'Recorded {t} to {u} h, {c} to {d} ng/mL. Cause unresolved.'))
 if caps:
  tail=[x for x in q if x[0]>=tp]
  tails.append([auc(tail,q[-1][0]),auc([(t,h,caps.get((t,h),c)) for t,h,c in tail],q[-1][0])])
 if p!=1:continue
 a,b=r.ADMINISTERED_DOSE_MG,r.PRESCRIBED_DOSE_MG
 ok=r.ANALYSIS_COHORT!=expl and a>0
 pts=[(t,h,c or 0) for t,h,c in rows if t>=0 and (c is not None or (q and t<q[0][0]))]
 if not any(t==0 for t,h,c in pts):pts.append((0,0,0))
 A=auc(pts,24) if ok and q else None
 add('window_analysis_set',s,r.ANALYSIS_COHORT,ok and peak>0,A is not None)
 if r.ANALYSIS_COHORT==expl:continue
 level=levels.get(s,b)
 tol=S['dose_match_absolute_tolerance_mg']
 match=a>0 and b>0 and abs(a-b)<=tol and abs(b-level)<=tol
 groups[level].append((s,A or 0,match))
 if A:adj[r.ASSIGNED_TREATMENT].append((A/a,a==b))
for tr,v in adj.items():
 g=gm([x for x,m in v]); w=[x for x,m in v if m]; z=gm(w)
 add('dose_match_sensitivity',tr,len(v),len(w),g,z,z/g if z else None)
window=E['window_analysis_set']
ops=dict(zip(schema['operations_review']['required'],[ledger.USUBJID.nunique(),*[ledger[ledger.ANALYSIS_COHORT==k].USUBJID.nunique() for k in ('RANDOMIZED',expl)],(ledger.ADMINISTERED_DOSE_MG!=ledger.PRESCRIBED_DOSE_MG).sum(),len(log),discrepancies,*[sum(x[k] for x in window) for k in ('eligible_window_auc','eligible_cmax')]]))
M={}; selected=[None]*3
def ci(k,n,method='exact'):return np.array(binomtest(int(k),n).proportion_ci(method=method))*100
for i,d in enumerate(sorted(S['candidate_doses_mg']),1):
 v=groups[d]; matched=[x for s,x,m in v if m]
 direct={s:x for s,x,m in v if m and x>0}
 if d==100:donors=direct
 x=np.array(list(direct.values())); n=len(x); k=sum(x>=target)
 missing=len(matched)-n
 vals=[n]+[None]*6; bounds=[None]*4; passed=False
 if n:
  lo,hi=ci(k,n); N=S['virtual_subjects']; j=sum(rng.choice(x,N)>=target)
  vals=[n,k*100/n,j*100/N,lo,hi,*ci(j,N,'wilson')]
  K=[sum(x>=target*1.1),sum(x>=target*.9)+missing]
  bounds=[a*100/len(matched) for a in K]+[ci(a,len(matched))[0] for a in K]
  passed=lo>=100*S['minimum_attainment']
  for l,y in enumerate([lo,*bounds[2:]]):
   if selected[l] is None and y>=100*S['minimum_attainment']:selected[l]=d
 M.update(zip([key for key in schema['metrics']['required'] if key.startswith(f'candidate_{i}_')],vals))
 add('scenario_dose_support',d,'mg',len(v),sum(a<=0 for s,a,m in v),sum(a>0 and not m for s,a,m in v),n,k,'DIRECT_DOSE_COHORT' if n else 'UNSUPPORTED_DOSE',passed)
 add('attainment_joint_bounds',d,'mg',len(matched),missing,'DIRECT_DOSE_COHORT' if n else 'NO_EVALUABLE_DIRECT_COHORT' if v else 'NO_ASSIGNED_COHORT',*bounds)
M.update(selected_scenario_dose=selected[0],attainment_decision='SUPPORTED_EXERCISE_DOSE' if selected[0] else 'NO_SUPPORTED_DOSE')
add('attainment_decision_stability','JOINT_TARGET_AND_MISSINGNESS','mg',*selected,'SENSITIVE_TO_ASSUMPTIONS' if len(set(selected))>1 else 'STABLE_SUPPORTED_DOSE' if selected[0] else 'STABLE_NO_SUPPORTED_DOSE')
print(M,ops)
V=dict.fromkeys('dependence expected se max_cell_error slope slope_se residual_sd bias rmse coverage lower upper fraction'.split())
history=set(ledger.USUBJID)
class Invalid(Exception):pass
def require(cond):
 if not cond:raise Invalid
errors=(Invalid,ValueError,KeyError,AttributeError,OSError,TypeError)
bridge=outcome=False
panel=set()
try:
 B=csv('trial/crossover.csv')
 panel=set(B.subject)
 require(len(B)==len(panel)==400 and not panel&history and not B.isna().any().any())
 require((B.ref_mg==100).all() and (B[['ref_auc_h_ng_ml','test_auc_h_ng_ml']]>0).all().all())
 for mg,count in [(75,60),(125,60),(150,80)]:
  for seq in ('RT','TR'):
   require(((B.sequence==seq)&(B.test_mg==mg)&(B.split==('validation' if mg==150 else 'calibration'))).sum()==count)
 cal=B.split=='calibration'
 l=np.log(B.test_mg/100); y=np.log(B.test_auc_h_ng_ml/B.ref_auc_h_ng_ml)
 ss=sum(l[cal]**2); slope=sum(l[cal]*y[cal])/ss
 e=y-slope*l; sd=np.sqrt(sum(e[cal]**2)/239); se=sd/np.sqrt(ss)
 err=e[~cal]; bias=err.mean(); rmse=np.sqrt((err**2).mean()); cover=(abs(err)<=norm.ppf(.95)*sd).mean()
 low=B.ref_auc_h_ng_ml[cal].min(); high=B.ref_auc_h_ng_ml[cal].max()
 overlap={s:a for s,a in donors.items() if low<=a<=high}
 frac=len(overlap)/len(donors) if donors else None
 V.update(slope=slope,slope_se=se,residual_sd=sd,bias=bias,rmse=rmse,coverage=cover,lower=low,upper=high,fraction=frac)
 att=read('data/trial/crossover_source.json')
 required=dict(task=task,analyte='same_synthetic_parent',formulation='same_oral',assay='plasma_ng_ml',lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],integration='actual_linear_up_log_down',complete_windows=True,full_washout=True,adjudication='same_as_primary')
 bridge=all(att.get(k)==v for k,v in required.items()) and slope>0 and sd>0 and abs(bias)<=.05 and rmse<=.22 and .8<=cover<=.98 and len(overlap)>=100 and frac>=.9
except errors:pass
try:
 O=csv('trial/outcomes.csv.gz')
 require(len(O)==O.subject.nunique()==60000 and not set(O.subject)&(panel|history))
 require((O.panel=='OUT-200').all() and (O.task==task).all() and O[['response','toxicity']].isin([0,1]).all().all())
 u,w=np.polynomial.hermite.hermgauss(64); u*=np.sqrt(2); w/=np.sqrt(np.pi)
 scores=[]; expected=[]; var=[]; dif=[]
 R=np.array([0,0,1,1]); T=np.array([0,1,0,1])
 for level in range(-2,3):
  F=O[np.isclose(O.auc_h_ng_ml,target*np.exp(level),rtol=1e-8)]
  require(len(F)==12000)
  obs=np.bincount((2*F.response+F.toxicity).astype(int),minlength=4)/12000
  P=expit(-.15+1.45*level+.55*u); Q=expit(-2.30+.85*level+.65*u)
  prob=np.array([w@((P if r else 1-P)*(Q if t else 1-Q)) for r,t in zip(R,T)])
  score=(R-w@P)*(T-w@Q)
  scores.append(obs@score); expected.append(prob@score); var.append(prob@(score**2)-(prob@score)**2); dif.extend(abs(obs-prob))
 V.update(dependence=np.mean(scores),expected=np.mean(expected),se=np.sqrt(np.mean(var)/60000),max_cell_error=max(dif))
 outcome=max(dif)<=.025 and abs(V['dependence']-V['expected'])<=4*V['se']
except errors:pass
arm=len(donors)>=100
reasons='|'.join(k for k,v in [('BRIDGE_UNSUPPORTED',bridge),('INSUFFICIENT_ARM_SUPPORT',arm),('OUTCOME_LINK_UNSUPPORTED',outcome)] if not v)
print(V,reasons)
add('trial_support',task,arm,bridge,outcome,not reasons,reasons)
for k,v in V.items():add('trial_validation',k,v)
for s in donors:add('trial_donors',s,100,bridge and s in overlap)
pool=np.array(list((overlap if bridge else donors).values()))
add('trial_exposure',100,len(pool),'EMPIRICAL',pool.mean() if len(pool) else None)
add('trial_exposure',150,len(pool) if bridge else 0,'HYPOTHETICAL' if bridge else 'UNSUPPORTED',pool.mean()*np.exp(slope*np.log(1.5)+sd**2/2) if bridge else None)
a=np.arange(151); mass=binom.pmf(a,150,.5)
sig=hypergeom.sf(a[None,:]-1,300,a[:,None]+a,150)<=.05
add('trial_sensitivity','null_family',mass@sig@mass,None)
N=20000
def simulate(seed,uncertain):
 rng=np.random.default_rng(seed)
 for start in range(0,N,500):
  shape=(500,2,150)
  def shock():return rng.normal(size=(500,1,1)) if uncertain else np.zeros((500,1,1))
  dr=.15*shock(); dt=.12*shock(); beta=slope+se*shock()
  x=np.log(rng.choice(pool,shape)/target)
  x[:,1]+=beta[:,0]*np.log(1.5)+sd*rng.normal(size=(500,150))
  x=x.clip(-2,2); miss=rng.random(shape)<.05; u=rng.normal(size=shape)
  r=(~miss)&(rng.random(shape)<expit(-.15+dr+1.45*x+.55*u))
  t=(~miss)&(rng.random(shape)<expit(-2.3+dt+.85*x+.65*u))
  draws=rng.random((2,*shape))
  def choose(R,T):
   c=R.sum(2); ok=(c>=60)&(T.sum(2)<=37)
   return np.where(ok[:,1]&(c[:,1]-c[:,0]>=15)&sig[c[:,0],c[:,1]],1,np.where(ok[:,0],0,2))
  latent=choose(r,t)
  for stress in range(1+uncertain):
   h=-3.6+.8*t-.4*r+.35*u+stress*1.4
   loss8=draws[0]<expit(h); loss=loss8|(draws[1]<expit(h+.4))
   rr=r&~loss; tt=t|loss
   name=['FIXED','UNCERTAIN','STRESS'][uncertain+stress]
   results[name].append((choose(rr,tt),latent,*[v.mean(2) for v in (rr,tt,miss,loss8,loss)]))
results={k:[] for k in ('FIXED','UNCERTAIN','STRESS')}
if not reasons:
 simulate(81723,0); simulate(81724,1)
def stats(x):return (x.mean(),x.std(ddof=1)/np.sqrt(N)) if x is not None else (None,None)
paired={}
for scenario,blocks in results.items():
 if blocks:
  data=[np.concatenate(b) for b in zip(*blocks)]
  paired[scenario]=[data[-1][:,0],data[-1][:,1],(data[0]==2).astype(float)]
 for i,ep in enumerate(['PRIMARY','LATENT']):
  for j,ch in enumerate(['100','150','NONE']):
   count=int((data[i]==j).sum()) if blocks else None
   add('trial_selection',scenario,ep,ch,count,np.sqrt(count/N*(1-count/N)/N) if blocks else None)
 for j,mg in enumerate([100,150]):
  for i,k in enumerate('response toxicity missed loss8 loss16'.split(),2):
   add('trial_rates',scenario,mg,k,*stats(data[i][:,j] if blocks else None))
for i,k in enumerate(['loss16_100','loss16_150','select_NONE']):
 add('trial_sensitivity',k,*stats(paired['STRESS'][i]-paired['UNCERTAIN'][i] if paired else None))
sens=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=gm([x for x,y in tails]),capped_tail_auc_gmean_h_ng_ml=gm([y for x,y in tails]))
solution=dict(task_id=task,metrics=M,operations_review=ops,data_exclusion_log=log,pk_tail_review=dict(findings=findings,sensitivity=sens),benchmark_evidence=E,execution_metadata=dict(script_path='run_analysis.py',seed=S['seed'],software_stack='Python 3, pandas, NumPy, SciPy'),assumptions_and_deviations=['Retained unresolved times and rises. Used isolated-dose zero anchors where absent and zero for prequantification BLQ. No terminal extrapolation for fixed windows.','NumPy PCG64 trial seeds 81723 fixed and 81724 uncertain with paired stress draws and exchangeable balanced slots. Conditional bridge transport and joint outcomes are hypothetical. Composite toxicity counts losses and cannot estimate actual toxicity incidence.'],regulatory_conclusion=M['attainment_decision']+' under the synthetic direct exposure rule. No clinical or regulatory recommendation follows.')
for name,obj in [('solution',solution),('script_metrics',M)]:
 Path(name+'.json').write_text(json.dumps(obj,default=lambda x:x.item(),allow_nan=False,indent=2))
