import os,json
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.special import logsumexp,log_ndtr,ndtr
from scipy.optimize import minimize
from scipy.integrate import quad_vec
from numpy import exp,log
plan=json.load(open('docs/model_plan.json'))['analysis']
e={k:[] for k in json.load(open('docs/evaluation_contract.json'))['sections']}
def read(n):return pd.read_csv('data/'+n+'.csv')
s,d,a=[read('model/'+n) for n in ['poppk_subjects','poppk_samples','poppk_adjudication']]
d=d.merge(s).merge(a,how='left')
for k in ['elapsed','dose','weight','renal','concentration','lloq']:
 d[k]=d[k+'_value']*d[('concentration' if k=='lloq' else k)+'_unit'].map(plan['units']['concentration' if k=='lloq' else k])
d['blq']=d.assay_status=='BLQ'
def arrays(g):
 t,i=np.unique(g.t.round(10),return_inverse=True)
 u,j=np.unique(g.subject_id,return_inverse=True)
 M=np.eye(len(u))[j].T
 y=log(np.where(g.blq,g.lloq,g.concentration)/g.dose.values).reshape(-1,1)
 b=g.blq.values
 def calc(x,z,pred=False):
  cl,ka,w,r,v,q,l=exp(x)
  k=cl*exp(z*w)/v
  h=q/29
  f=k+q/v+h
  A=(f+np.sqrt(f*f-4*k*h))/2
  B=k*h/A
  c=(A-h)/(A-B)
  T=np.maximum(t[:,None]-l,0)
  def G(K):
   diff=ka-K
   return ka*(exp(-T*K)-exp(-T*ka))/diff
  mu=log(((c*G(A)+(1-c)*G(B))/v)[i]+1e-8/g.dose.values[:,None])
  Z=(y-mu)/r
  if pred:return exp(mu+r*r/2)*g.dose.values[:,None],ndtr((log((g.lloq/g.dose).values[:,None])-mu)/r)
  L=-.5*Z**2-log(r*np.sqrt(2*np.pi))
  L[b]=log_ndtr(Z[b])
  return M@L
 return calc
def marginal(fn,x,n=481):
 eta=np.linspace(-2.4,2.4,n)
 w=exp(x[2]);z=eta/w
 return logsumexp(fn(x,z)-z*z/2,axis=1)+log(4.8/(n-1)/w/np.sqrt(2*np.pi))
def scope(item,code,count=None):e['model_scope'].append(dict(scenario=sc,item=item,code=code,count=count))
def prediction(stratum,metric,value):e['model_prediction'].append(dict(scenario=sc,stratum=stratum,metric=metric,value=value))
P=plan['parameters']
bounds=log([k['bounds'] for k in P.values()])
for sc in ['primary','alternate']:
 d['t']=d[sc+'_elapsed_h'].fillna(d.elapsed)
 for r in d.itertuples():
  if r.action=='EXCLUDE':scope('sample:'+r.sample_id,'EXCLUDED_'+r.reason)
  elif r.assay_status=='MISSING':scope('sample:'+r.sample_id,'MISSING_ASSAY_RESULT')
  if r.action=='CLOCK':scope('clock:'+r.sample_id,'APPLIED_'+sc.upper()+'_CLOCK' if r.assay_status!='MISSING' else 'CLOCK_WITHOUT_ELIGIBLE_ASSAY_RESULT')
 g=d[(d.action!='EXCLUDE')&(d.assay_status!='MISSING')]
 for r in s.itertuples():
  h=g[g.subject_id==r.subject_id]
  if not len(h) or (r.partition=='train' and (len(h)<3 or (~h.blq).sum()<2)):
   scope('subject:'+r.subject_id,'EXCLUDED_INSUFFICIENT_ELIGIBLE_SAMPLES')
   g=g[g.subject_id!=r.subject_id]
 tr=g[g.partition=='train'];ho=g[g.partition=='holdout'].copy()
 for key,subset in [('training',tr),('early_quantifiable',tr[(tr.t<=1)&~tr.blq]),('late_quantifiable',tr[(tr.t>=9)&~tr.blq]),('early_censored',tr[(tr.t<=1)&tr.blq])]:
  n=subset.subject_id.nunique()
  assert n>=(12 if key=='training' else 6)
  scope('support:'+key+'_subjects','SUPPORTED',n)
 scope('training_samples','TRAINING_SAMPLES',len(tr));scope('training_blq_samples','TRAINING_BLQ_SAMPLES',tr.blq.sum())
 scope('bioavailability','APPARENT_ORAL_PARAMETERS_ONLY');scope('random_effects','CLEARANCE_RANDOM_EFFECT_ONLY')
 fn=arrays(tr)
 def obj(x,n=481):return -marginal(fn,x,n).sum()
 results=[]
 for start in log([k['starts'] for k in P.values()]).T:
  res=minimize(obj,start,args=(241,),bounds=bounds,method='L-BFGS-B',options=dict(ftol=1e-11,maxls=60))
  res=minimize(obj,res.x,bounds=bounds,method='L-BFGS-B',options=dict(ftol=1e-12,maxls=60))
  print(sc,res.fun,exp(res.x),res.message,flush=True)
  results.append(res)
 x=min(results,key=lambda r:r.fun).x
 ll=marginal(fn,x)
 integral=quad_vec(lambda z:exp(fn(x,np.array([z]))[:,0]-z*z/2-ll)/np.sqrt(2*np.pi),-12,12,points=np.arange(-11,12,.25))[0]
 err=max(abs(log(integral)))
 assert err<.002
 H=np.array([[(obj(x+i+j)-obj(x+i-j)-obj(x-i+j)+obj(x-i-j))/4e-8 for i in np.eye(7)*1e-4] for j in np.eye(7)*1e-4])
 print(err,np.linalg.eigvalsh(H),flush=True)
 V=np.linalg.inv(H);sd=np.sqrt(V.diagonal())
 scope('fit_status','MODEL_FITTED');scope('observed_information','INTERIOR_POSITIVE_INFORMATION')
 values=dict(zip(P,exp(x)));se=dict(zip(P,exp(x)*sd))
 values.update(plan['fixed_parameters'])
 for name in plan['reported_parameters']:
  scope('parameter:'+name,'ESTIMATED' if name in P else 'FIXED_BY_DESIGN' if name in values else 'OUTSIDE_DECLARED_MODEL')
 values.update(start_1_negative_log_likelihood=results[0].fun,start_2_negative_log_likelihood=results[1].fun,train_negative_log_likelihood=obj(x),integration_max_abs_subject_loglik_error=err,information_condition_number=np.linalg.cond(H),lag_q_correlation=V[-1,-2]/sd[-1]/sd[-2])
 for name in plan['reporting']['model_fit']['terms']:e['model_fit'].append(dict(scenario=sc,term=name,estimate=values.get(name),standard_error=se.get(name)))
 z=np.linspace(-12,12,144);w=exp(-z*z/2);w/=w.sum()
 m,b=arrays(ho)(x,z,True)
 ho['mu']=m@w;ho['prob']=b@w
 for r in ho.itertuples():
  prediction('sample:'+r.sample_id,'population_mean_mg_l',r.mu);prediction('sample:'+r.sample_id,'probability_blq',r.prob)
 for st,h in [('all',ho),('early',ho[ho.t<=1]),('middle',ho[(ho.t>1)&(ho.t<=5)]),('late',ho[ho.t>5])]:
  scope('prediction:'+st+':subjects','HOLDOUT_SUBJECTS',h.subject_id.nunique());scope('prediction:'+st+':samples','HOLDOUT_SAMPLES',len(h))
  errors=log(h.concentration/h.mu)**2
  prediction(st,'mean_subject_negative_log_likelihood',-marginal(arrays(h),x).mean())
  prediction(st,'mean_subject_log_rmse',np.sqrt(errors.groupby(h.subject_id).mean()).mean())
  prediction(st,'mean_predicted_blq_fraction',h.prob.mean());prediction(st,'observed_blq_fraction',h.blq.mean())
L=read('assignment').merge(read('administration'))
D=read('raw_edc_extract').query('Ev_Flag==0').rename(columns=dict(Subj_Identifier='USUBJID',Period_Num='PERIOD',Nom_Hr='NOMTIME',Act_Time_hr='t')).merge(L[['USUBJID','PERIOD','ASSIGNED_TREATMENT']]).merge(read('sample_adjudication'),how='left')
D['c']=pd.to_numeric(D.CONC_ng_mL,errors='coerce').mask(D.LLOQ_Flag_Raw==1)
excluded=[dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,action_taken=r.DECISION,defect_type='SPECIMEN_IDENTITY_DISCREPANCY',rationale=r.REASON) for r in D[D.DECISION.notna()].itertuples()]
def auc(points,end=1e6):
 groups={}
 for t,c in points:groups.setdefault(t,[]).append(c)
 pts=sorted((t,np.mean(c)) for t,c in groups.items())
 area=0
 for (t,c),(u,v) in zip(pts,pts[1:]):
  if t>=end:break
  dt=min(end,u)-t
  if c>v>0:
   k=log(v/c)/(u-t);area+=c*np.expm1(k*dt)/k
  else:area+=dt*(c+.5*(v-c)*dt/(u-t))
 return area
def gm(x):return exp(np.mean(log(x))) if len(x) else None
find=[];obs=[];cap=[];rows=[]
profiles=D[D.DECISION.isna()].groupby(['USUBJID','PERIOD'])
for r in L.itertuples():
 id,p=r.USUBJID,r.PERIOD
 h=profiles.get_group((id,p)) if (id,p) in profiles.groups else D.iloc[:0]
 q=sorted((x.t,x.NOMTIME,x.c) for x in h.itertuples() if x.t>0 and x.NOMTIME>0 and x.c>0)
 if q:
  peak=max(q,key=lambda a:a[2]);nom=sorted(q,key=lambda a:(a[1],a[0]))
  def flag(a,b,signal):
   find.append(dict(usubjid=id,period=p,earlier_nominal_h=a[1],later_nominal_h=b[1],signal=signal,action='RETAIN_AND_REVIEW',rationale=f'Recorded {a[0]} to {b[0]} h, {a[2]} to {b[2]} ng/mL. Cause unresolved.'))
  for a,b in zip(nom,nom[1:]):
   if a[1]<b[1] and a[0]>b[0]:flag(a,b,'SAMPLE_ORDER_INVERSION')
  caps={}
  for a,b in zip(q,q[1:]):
   if b[0]>a[0]>peak[0] and b[2]>=1.5*a[2] and b[2]-a[2]>=max(.5,.02*peak[2]):
    flag(a,b,'POST_PEAK_RISE');caps[b]=a[2]
  if caps:
   obs.append(auc([(x[0],x[2]) for x in q if x[0]>=peak[0]]))
   cap.append(auc([(x[0],caps.get(x,x[2])) for x in q if x[0]>=peak[0]]))
 if p!=1:continue
 dose=r.ADMINISTERED_DOSE_MG
 ok=bool(q and dose>0 and r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN')
 covered=ok and q[-1][0]>=24
 e['window_analysis_set'].append(dict(usubjid=id,assigned_cohort=r.ANALYSIS_COHORT,eligible_cmax=ok,eligible_window_auc=covered))
 if covered:
  pts=[(x.t,0 if x.LLOQ_Flag_Raw else x.c) for x in h.itertuples() if not x.LLOQ_Flag_Raw or x.t<q[0][0]]
  if not any(t==0 for t,c in pts):pts.append((0,0))
  rows.append((r.ASSIGNED_TREATMENT,dose==r.PRESCRIBED_DOSE_MG,auc(pts,24)/dose,h.BodyWt_kg.iloc[0],h.CrCL_mL_min.iloc[0]))
R=pd.DataFrame(rows,columns=['arm','match','auc','wt','crcl'])
for arm,g in R.groupby('arm'):
 m=g[g.match];v=gm(g.auc);u=gm(m.auc)
 e['dose_match_sensitivity'].append(dict(assigned_treatment=arm,n_observed=len(g),n_dose_matched=len(m),observed_gmean_auc_per_mg=v,dose_matched_gmean_auc_per_mg=u,dose_match_ratio=u/v if u else None))
X=np.c_[np.ones(len(R)),log(R.wt/70),log(R.crcl/90)]
Y=log(R.auc)
coef,_,rank,_=np.linalg.lstsq(X,Y,rcond=None)
assert rank==3 and len(R)>=10
e['covariate_screen_fit'].append(dict(model='LOG_AUC_PER_MG',subjects=len(R),design_rank=rank,log_weight_crcl_correlation=np.corrcoef(X[:,1:].T)[0,1],weight_coefficient=coef[1],crcl_coefficient=coef[2],residual_log_rmse=np.sqrt(np.mean((Y-X@coef)**2))))
metrics=dict(n_evaluable_window_auc=len(R),gmean_auc_window_per_mg=gm(R.auc),log_crcl_exposure_association_adjusted_for_log_wt=coef[2],model_scope='DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN')
ops=dict(n_assigned_subjects=L.USUBJID.nunique(),n_randomized_subjects=L[L.ANALYSIS_COHORT=='RANDOMIZED'].USUBJID.nunique(),n_exploratory_subjects=L[L.ANALYSIS_COHORT=='EXPLORATORY_LEAD_IN'].USUBJID.nunique(),n_documented_dose_modifications=(L.ADMINISTERED_DOSE_MG!=L.PRESCRIBED_DOSE_MG).sum(),n_confirmed_samples_excluded=len(excluded),n_assigned_treatment_discrepancies=(D.Trt_Arm_Raw!=D.ASSIGNED_TREATMENT).sum(),n_primary_evaluable_first_period_auc_window=len(R),n_primary_evaluable_first_period_cmax=sum(x['eligible_cmax'] for x in e['window_analysis_set']))
sol=dict(task_id='d2_tierc_052',metrics=metrics,operations_review=ops,data_exclusion_log=excluded,pk_tail_review=dict(findings=find,sensitivity=dict(n_profiles=len(obs),observed_tail_auc_gmean_h_ng_ml=gm(obs),capped_tail_auc_gmean_h_ng_ml=gm(cap))),execution_metadata=dict(script_path='run.py',seed=203485,software_stack='Python NumPy pandas SciPy'),benchmark_evidence=e,assumptions_and_deviations=['Isolated dose zero anchor if missing. Flagged BLQ zero only before first quantified postdose. Unresolved observations retained on recorded clock.','Dense uniform eta quadrature checked by independent adaptive integration. Oral model estimates apparent parameters only with fixed peripheral volume and clearance variability only.'],regulatory_conclusion='The adjusted renal association is descriptive. These synthetic observations cannot establish causal renal effects or justify dosing changes.')
print(metrics,ops)
for name,data in [('solution',sol),('script_metrics',metrics)]:
 with open(name+'.json','w') as f:json.dump(data,f,indent=2,allow_nan=False,default=lambda x:x.item())
