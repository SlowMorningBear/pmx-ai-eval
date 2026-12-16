import json, math, os
import numpy as np, pandas as pd
from scipy.stats import beta, norm, binomtest, binom, hypergeom
from scipy.special import expit
from collections import defaultdict
os.chdir(os.path.dirname(os.path.abspath(__file__)))
task='d8_tierc_200'
E=defaultdict(list)
def add(table,**kw): E[table].append(kw)
def read(name): return pd.read_csv('data/'+name+'.csv')
a=read('assignment').merge(read('administration'))
d=pd.read_csv('data/raw_edc_extract.csv.gz',usecols='Subj_Identifier Period_Num Nom_Hr Act_Time_hr Ev_Flag Mdv_Flag CONC_ng_mL LLOQ_Flag_Raw Trt_Arm_Raw ASSIGNED_DOSE_LEVEL'.split()).rename(columns=dict(Subj_Identifier='USUBJID',Period_Num='PERIOD',Nom_Hr='NOMTIME'))
d.CONC_ng_mL=pd.to_numeric(d.CONC_ng_mL,errors="coerce")
levels=d.groupby('USUBJID').ASSIGNED_DOSE_LEVEL.first()
d=d[d.Ev_Flag==0].merge(a)
bad=(d.Trt_Arm_Raw!=d.ASSIGNED_TREATMENT).sum()
ex=[]; signals=[]; tails=[]; auc={}; peaks=set()
d=d.merge(read('sample_adjudication'),how='left')
for r in d.dropna(subset=['DECISION']).itertuples():
 ex.append(dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,action_taken=r.DECISION,defect_type='SPECIMEN_IDENTITY_DISCREPANCY',rationale=r.REASON))
def area(points,end=math.inf):
 groups=defaultdict(list)
 for t,c in points: groups[t].append(c)
 p=sorted((t,sum(v)/len(v)) for t,v in groups.items())
 total=0
 for (t,x),(u,y) in zip(p,p[1:]):
  if t>=end: break
  dt=min(u,end)-t
  if x>y>0:
   k=math.log(y/x)/(u-t)
   total+=x*math.expm1(k*dt)/k
  else: total+=dt*(x+.5*(y-x)*dt/(u-t))
 return total
def gm(x): return np.exp(np.log(x).mean()) if len(x) else None
for (s,j),g in d[d.DECISION.isna()].groupby(['USUBJID','PERIOD']):
 points=[]; zeros=[]
 for t,h,c,m,b in g[['Act_Time_hr','NOMTIME','CONC_ng_mL','Mdv_Flag','LLOQ_Flag_Raw']].itertuples(index=False,name=None):
  if b: zeros.append(t)
  elif not m and c>=0: points.append((t,h,c))
 q=sorted((t,h,c) for t,h,c in points if min(t,h,c)>0)
 if not q: continue
 peak=max(c for t,h,c in q); tp=min(t for t,h,c in q if c==peak)
 if j==1:
  peaks.add(s)
  if q[-1][0]>=24:
   p=[(t,c) for t,h,c in points if t>=0]+[(t,0) for t in zeros if 0<=t<q[0][0]]
   if not any(t==0 for t,c in p): p.append((0,0))
   auc[s]=area(p,24)
 def flag(code,reason):
  signals.append(dict(usubjid=s,period=j,earlier_nominal_h=h,later_nominal_h=k,signal=code,action='RETAIN_AND_REVIEW',rationale=reason))
 bynom=sorted(q,key=lambda z:(z[1],z[0]))
 for (t,h,c),(u,k,y) in zip(bynom,bynom[1:]):
  if k>h and u<t: flag('SAMPLE_ORDER_INVERSION',f'Recorded time reversed from {t} to {u} h.')
 cap=q.copy()
 for i,((t,h,c),(u,k,y)) in enumerate(zip(q,q[1:]),1):
  if u>t>tp and y>=1.5*c and y-c>=max(.5,.02*peak):
   flag('POST_PEAK_RISE',f'After peak, {c} rose to {y} ng/mL.')
   cap[i]=(u,k,c)
 if q!=cap: tails.append([area([(t,c) for t,h,c in z if t>=tp]) for z in (q,cap)])
tail=dict(findings=signals,sensitivity=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=gm([v[0] for v in tails]),capped_tail_auc_gmean_h_ng_ml=gm([v[1] for v in tails])))
lead='EXPLORATORY_LEAD_IN'
f=a[a.PERIOD==1].set_index('USUBJID').sort_index()
f['level']=levels; f['auc']=pd.Series(auc,dtype=float)
f['mg']=f.ADMINISTERED_DOSE_MG
f['rx']=f.PRESCRIBED_DOSE_MG
for s,r in f.iterrows():
 ok=r.ANALYSIS_COHORT!=lead and r.mg>0
 add('window_analysis_set',usubjid=s,assigned_cohort=r.ANALYSIS_COHORT,eligible_cmax=ok and s in peaks,eligible_window_auc=ok and s in auc)
f=f[f.ANALYSIS_COHORT!=lead]
ops=dict(n_assigned_subjects=a.USUBJID.nunique(),n_randomized_subjects=a[a.ANALYSIS_COHORT=='RANDOMIZED'].USUBJID.nunique(),n_exploratory_subjects=a[a.ANALYSIS_COHORT==lead].USUBJID.nunique(),n_documented_dose_modifications=(a.ADMINISTERED_DOSE_MG!=a.PRESCRIBED_DOSE_MG).sum(),n_confirmed_samples_excluded=len(ex),n_assigned_treatment_discrepancies=bad,n_primary_evaluable_first_period_auc_window=sum(r['eligible_window_auc'] for r in E['window_analysis_set']),n_primary_evaluable_first_period_cmax=sum(r['eligible_cmax'] for r in E['window_analysis_set']))
for tr,g in f[(f.mg>0)&(f.auc>0)].groupby('ASSIGNED_TREATMENT'):
 x=g.auc/g.mg; y=x[g.rx==g.mg]
 add('dose_match_sensitivity',assigned_treatment=tr,n_observed=len(x),n_dose_matched=len(y),observed_gmean_auc_per_mg=gm(x),dose_matched_gmean_auc_per_mg=gm(y),dose_match_ratio=gm(y)/gm(x) if len(y) else None)
M={}; rng=np.random.default_rng(42); target=12000
sel=dict.fromkeys(['primary','pessimistic','optimistic'])
def lower(k,n): return 100*beta.ppf(.025,k,n-k+1) if k else 0
for i,mg in enumerate([100,150],1):
 g=f[f.level==mg]
 match=g[(abs(g.rx-g.mg)<=.01)&(abs(g.rx-mg)<=.01)]
 x=match.auc[match.auc>0]
 if mg==100: donors=x
 n=len(x); hits=(x>=target).sum(); N=len(match)
 lo=hi=v=vl=vu=minimum=None
 if n:
  lo=lower(hits,n); hi=100-lower(n-hits,n)
  minimum=next((k for k in range(n,0,-1) if lower(k,n)>=90 and lower(k-1,n)<90),None)
  b=(rng.choice(x.values,2000)>=target).sum()
  v=b/20; vl,vu=np.array(binomtest(b,2000).proportion_ci(method='wilson'))*100
  if lo>=90 and not sel['primary']: sel['primary']=mg
 est=100*hits/n if n else None
 for key,val in zip('observed_subjects observed_attainment_pct virtual_pta_pct cohort_exact_ci95_lower_pct cohort_exact_ci95_upper_pct virtual_wilson_ci95_lower_pct virtual_wilson_ci95_upper_pct'.split(),[n,est,v,lo,hi,vl,vu]): M[f'candidate_{i}_{key}']=val
 add('decision_claims',source=f'scenario_dose_support.{mg}',population=f'{mg}mg',unit='%',uncertainty='EXACT_95' if n else 'NO_ELIGIBLE',n=n,total=len(g),hits=hits,estimate=est,lower=lo,upper=hi,minimum_hits=minimum,additional_hits=max(0,minimum-hits) if minimum else None)
 direct='DIRECT_DOSE_COHORT'
 add('scenario_dose_support',dose_level=mg,dose_basis='mg',assigned_subjects=len(g),missing_window_auc_subjects=len(g)-(g.auc>0).sum(),dose_deviation_subjects=(g.auc>0).sum()-n,eligible_subjects=n,observed_attainers=hits,evidence_source=direct if n else 'UNSUPPORTED_DOSE',meets_attainment_criterion=lo is not None and lo>=90)
 bounds={}
 for name,k in [('pessimistic',(x>=13200).sum()),('optimistic',(x>=10800).sum()+N-n)]:
  bounds[name+'_attainment_pct']=100*k/N if n else None
  bounds[name+'_exact_lower_pct']=lower(k,N) if n else None
  if n and lower(k,N)>=90 and not sel[name]: sel[name]=mg
 add('attainment_joint_bounds',dose_level=mg,dose_basis='mg',dose_matched_subjects=N,missing_auc_subjects=N-n,direct_support=direct if n else 'NO_EVALUABLE_DIRECT_COHORT' if len(g) else 'NO_ASSIGNED_COHORT',**bounds)
dose=sel['primary']
M.update(selected_scenario_dose=dose,attainment_decision='SUPPORTED_EXERCISE_DOSE' if dose else 'NO_SUPPORTED_DOSE')
add('attainment_decision_stability',assessment='JOINT_TARGET_AND_MISSINGNESS',dose_basis='mg',decision_stability='SENSITIVE_TO_ASSUMPTIONS' if len(set(sel.values()))>1 else 'STABLE_SUPPORTED_DOSE' if dose else 'STABLE_NO_SUPPORTED_DOSE',**{k+'_selected_dose':v for k,v in sel.items()})
print(M,ops,flush=True)
V=dict.fromkeys('dependence expected se max_cell_error slope slope_se residual_sd bias rmse coverage lower upper fraction'.split())
ids=set(a.USUBJID)
def bridge_check():
 panel=read('trial/crossover')
 hist=ids.copy()
 ids.update(panel.subject)
 if len(panel)!=400 or panel.subject.nunique()!=400 or hist.intersection(panel.subject) or not (panel.ref_mg==100).all(): return False
 if panel.groupby(['split','test_mg','sequence']).size().to_dict()!={('validation' if m==150 else 'calibration',m,z):n for m,n in [(75,60),(125,60),(150,80)] for z in ['RT','TR']}: return False
 vals=panel[['ref_auc_h_ng_ml','test_auc_h_ng_ml']].values
 if not (np.isfinite(vals)&(vals>0)).all(): return False
 cal=panel[panel.split=='calibration']
 ref=cal.ref_auc_h_ng_ml
 x=np.log(cal.test_mg/100)
 y=np.log(cal.test_auc_h_ng_ml/ref)
 slope=x.dot(y)/x.dot(x)
 sd=np.sqrt(np.sum((y-slope*x)**2)/239)
 val=panel[panel.split=='validation']
 err=np.log(val.test_auc_h_ng_ml/val.ref_auc_h_ng_ml)-slope*np.log(1.5)
 pool=donors.between(ref.min(),ref.max())
 V.update(slope=slope,slope_se=sd/np.sqrt(x.dot(x)),residual_sd=sd,bias=err.mean(),rmse=np.sqrt((err**2).mean()),coverage=(abs(err)<=norm.ppf(.95)*sd).mean(),lower=ref.min(),upper=ref.max(),fraction=pool.mean() if len(pool) else None)
 att=json.load(open('data/trial/crossover_source.json'))
 return att==dict(task=task,analyte='same_synthetic_parent',formulation='same_oral',assay='plasma_ng_ml',lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],integration='actual_linear_up_log_down',complete_windows=True,full_washout=True,adjudication='same_as_primary') and slope>0 and sd>0 and abs(V['bias'])<=.05 and V['rmse']<=.22 and .8<=V['coverage']<=.98 and pool.sum()>=100 and pool.mean()>=.9
def outcome_check():
 o=pd.read_csv('data/trial/outcomes.csv.gz')
 if len(o)!=60000 or o.subject.nunique()!=60000 or ids.intersection(o.subject) or not ((o.panel=='OUT-200')&(o.task==task)&o.response.isin([0,1])&o.toxicity.isin([0,1])).all(): return False
 u,w=np.polynomial.hermite.hermgauss(64); u*=np.sqrt(2); w/=np.sqrt(np.pi)
 scores=[]; means=[]; variances=[]; errors=[]
 for x in range(-2,3):
  g=o[np.isclose(o.auc_h_ng_ml,target*np.exp(x),rtol=1e-9)]
  if len(g)!=12000: return False
  p=expit(-.15+1.45*x+.55*u); q=expit(-2.3+.85*x+.65*u)
  expected=np.array([w@((p if i else 1-p)*(q if j else 1-q)) for i in range(2) for j in range(2)])
  obs=np.bincount((2*g.response+g.toxicity).astype(int),minlength=4)/12000
  z=np.array([(i-w@p)*(j-w@q) for i in range(2) for j in range(2)])
  scores.append(obs@z); means.append(expected@z); variances.append(expected@((z-means[-1])**2)); errors.extend(abs(obs-expected))
 V.update(dependence=np.mean(scores),expected=np.mean(means),se=np.sqrt(np.mean(variances)/60000),max_cell_error=max(errors))
 return max(errors)<=.025 and abs(V['dependence']-V['expected'])<=4*V['se']
def check(fn):
 try: return bool(fn())
 except (OSError,ValueError,KeyError,AttributeError,TypeError): return False
arm=len(donors)>=100
bridge=check(bridge_check); outcome=check(outcome_check)
valid=arm and bridge and outcome
why='|'.join(sorted(k for k,b in [('INSUFFICIENT_ARM_SUPPORT',arm),('BRIDGE_UNSUPPORTED',bridge),('OUTCOME_LINK_UNSUPPORTED',outcome)] if not b))
add('trial_support',task=task,arm_support=arm,bridge_support=bridge,outcome_support=outcome,selection_supported=valid,reasons=why)
for k,v in V.items(): add('trial_validation',quantity=k,value=v)
pool=donors[donors.between(V['lower'],V['upper'])] if bridge else donors
for s in donors.index: add('trial_donors',subject=s,mg=100,in_pool=bridge and s in pool.index)
proj=pool.mean()*np.exp(V['slope']*np.log(1.5)+V['residual_sd']**2/2) if bridge else None
count=len(pool) if bridge else 0
add('trial_exposure',mg=100,count=len(pool),mean_auc=pool.mean() if len(pool) else None,provenance='EMPIRICAL')
add('trial_exposure',mg=150,count=count,mean_auc=proj,provenance='HYPOTHETICAL' if bridge else 'UNSUPPORTED')
add('decision_scope',source='trial_exposure.150',population='150mg',unit='ng*h/mL',projection='CONDITIONAL_MEAN_ONLY' if bridge else 'WITHHOLD',inference='NO_EFFICACY_VERDICT',donors=count,mean_auc=proj,direct_supported=dose is not None,selection_supported=valid)
print(V,why,flush=True)
N=20000
grid=np.arange(151)
low,high=np.meshgrid(grid,grid,indexing='ij')
reject=hypergeom.sf(high-1,300,low+high,150)<=.05
pm=binom.pmf(grid,150,.5)
add('trial_sensitivity',quantity='null_family',value=pm@reject@pm,mcse=None)
def decide(r,t):
 h=r.sum(axis=2)
 ok=(h>=60)&(t.sum(axis=2)<=37)
 a,b=h.T
 return np.where(ok[:,1]&(b-a>=15)&reject[a,b],1,np.where(ok[:,0],0,2))
def simulate(uncertain):
 rng=np.random.default_rng(779+int(uncertain))
 for start in range(0,N,500):
  shape=(500,2,150)
  sr,st,sb=rng.normal(size=(3,500,1,1))*int(uncertain)
  auc=rng.choice(pool.values,size=shape)
  auc[:,1]*=np.exp((V['slope']+sb[:,0]*V['slope_se'])*np.log(1.5)+rng.normal(size=(500,150))*V['residual_sd'])
  x=np.clip(np.log(auc/target),-2,2)
  miss=rng.random(shape)<.05
  u=rng.normal(size=shape)
  r=~miss&(rng.random(shape)<expit(-.15+.15*sr+1.45*x+.55*u))
  t=~miss&(rng.random(shape)<expit(-2.3+.12*st+.85*x+.65*u))
  latent=decide(r,t)
  first,last=rng.random((2,*shape))
  for scen in (['UNCERTAIN','STRESS'] if uncertain else ['FIXED']):
   logit=-3.6+.8*t-.4*r+.35*u+1.4*(scen=='STRESS')
   l8=first<expit(logit); l16=l8|(last<expit(logit+.4))
   resp=r&~l16; tox=t|l16
   data[scen,'PRIMARY'].append(decide(resp,tox))
   data[scen,'LATENT'].append(latent)
   for k,z in dict(response=resp,toxicity=tox,missed=miss,loss8=l8,loss16=l16).items():
    data[scen,k].append(z.mean(axis=2))
data=defaultdict(list)
if valid:
 simulate(False); simulate(True)
 data={k:np.concatenate(v) for k,v in data.items()}
def stats(z): return dict(value=z.mean(),mcse=z.std(ddof=1)/np.sqrt(N)) if valid else dict(value=None,mcse=None)
for scen in ['FIXED','UNCERTAIN','STRESS']:
 for ep in ['PRIMARY','LATENT']:
  for i,c in enumerate(['100','150','NONE']):
   b=(data[scen,ep]==i).sum() if valid else None
   add('trial_selection',scenario=scen,endpoint=ep,choice=c,count=b,mcse=np.sqrt(b/N*(1-b/N)/N) if valid else None)
 for i,m in enumerate([100,150]):
  for k in ['response','toxicity','missed','loss8','loss16']:
   add('trial_rates',scenario=scen,mg=m,quantity=k,**stats(data[scen,k][:,i] if valid else None))
for i,k in enumerate(['loss16_100','loss16_150','select_NONE']):
 def get(s): return data[s,'loss16'][:,i] if i<2 else (data[s,'PRIMARY']==2).astype(int)
 add('trial_sensitivity',quantity=k,**stats(get('STRESS')-get('UNCERTAIN') if valid else None))
r=E['decision_claims'][0]
memo="In synthetic melanoma period 1, "
if r['n']:
 memo+=f"{r['hits']}/{r['n']} evaluable dose-matched 100 mg participants reached 24-hour AUC ≥12,000 ng·h/mL (exact 95% CI {r['lower']:.2f}–{r['upper']:.2f}%). "
 memo+=(f"At fixed n, {r['minimum_hits']} hits required, shortfall {r['additional_hits']}. " if r['minimum_hits'] else "Criterion impossible at fixed n. ")
else: memo+="100 mg lacked evaluable participants. "
memo+=("150 mg lacked direct cohort evidence. " if not E['decision_claims'][1]['n'] else "150 mg had direct evidence. ")
memo+=f"The ≥90% exact lower-bound rule selects {str(dose)+' mg' if dose else 'no historical dose'}. Incomplete sampling could bias attainment. "
memo+=(f"Assuming crossover transport, {count} overlap donors project mean 150 mg AUC {proj:.1f} ng·h/mL conditional on dosing. " if bridge else "Bridge unsupported, so withhold the conditional 150 mg projection. ")
memo+=(f"Uncertain-parameter prospective simulations selected 150 mg in {(data['UNCERTAIN','PRIMARY']==1).mean():.2%} of trials under composite missingness rules. " if valid else f"Withhold prospective selection ({why}). ")
memo+="Synthetic endpoints cannot establish efficacy or ineffectiveness."
print(memo)
solution=dict(task_id=task,metrics=M,operations_review=ops,pk_tail_review=tail,data_exclusion_log=ex,benchmark_evidence=E,execution_metadata=dict(script_path='run_analysis.py',seed=42,software_stack='Python NumPy pandas SciPy'),assumptions_and_deviations=['NumPy PCG64 seed 42 historical, 779 fixed and 780 uncertain paired with stress. Exchangeable balanced arm slots.','Isolated dose allows a zero anchor if absent. Retained unresolved records. Crossover projection assumes transport conditional on reference exposure. Composite toxicity includes losses.'],regulatory_conclusion=memo)
for name,z in [('solution',solution),('script_metrics',M)]:
 with open(name+'.json','w') as out: json.dump(z,out,default=lambda x:x.item(),allow_nan=False,indent=2)
