import json
from math import log, exp, sqrt, expm1
from statistics import mean, geometric_mean
from scipy.stats import t
import pandas as pd

plan=json.load(open('docs/analysis_plan.json'))
def read(name):
    return pd.read_csv('data/'+name+'.csv')
keys=['USUBJID','PERIOD']
ledger=read('assignment').merge(read('administration'),on=keys,validate='one_to_one')
obs=read('pkpd_imperfect_clinical').query('EVID==0').merge(ledger[keys+['ASSIGNED_TREATMENT']],on=keys)
assert read('sample_adjudication').empty
roles={plan['reference_treatment']:'R',plan['test_treatment']:'T'}
e={k:[] for k in json.load(open('docs/evaluation_contract.json'))['sections']}
findings=[]
tails=[]
profiles={}
def auc(points,end):
    if points[-1][0]<end:return None
    total=0
    for (a,x),(b,y) in zip(points,points[1:]):
        if a>=end:break
        dt=min(end,b)-a
        if x>y>0:
            slope=log(y/x)/(b-a)
            total+=x*expm1(slope*dt)/slope
        else:
            total+=dt*(x+(y-x)*dt/(2*(b-a)))
    return total

for r in ledger.itertuples():
    u,p=r.USUBJID,r.PERIOD
    g=obs[(obs.USUBJID==u)&(obs.PERIOD==p)].sort_values(['TIME','NOMTIME'])
    if g.empty:continue
    q=g.query('MDV==0 and BLOQ==0 and DV>0 and TIME>0 and NOMTIME>0')
    peak=q.DV.max()
    tp=q.loc[q.DV.idxmax(),'TIME']
    good=g.query('MDV==0 and BLOQ==0').DV
    zeros=g[(g.BLOQ==1)&(g.TIME<q.TIME.min())].DV*0
    vals=pd.concat([good,zeros.fillna(0)])
    points=list(vals.groupby(g.TIME).mean().items())
    assert points[0][0]==0
    role=roles[r.ASSIGNED_TREATMENT]
    row=dict(usubjid=u,period=p,assigned_treatment=r.ASSIGNED_TREATMENT,treatment_role=role,
        prescribed_dose_mg=r.PRESCRIBED_DOSE_MG,administered_dose_mg=r.ADMINISTERED_DOSE_MG,
        predose_ng_ml=points[0][1],cmax_ng_ml=peak,auclast_h_ng_ml=auc(points,q.TIME.max()),
        auc_window_h_ng_ml=auc(points,plan['exposure_window_h']))
    e['subject_exposure'].append(row)
    profiles[u,p]=row
    cap={}
    for nominal in [True,False]:
        records=list((q.sort_values(['NOMTIME','TIME']) if nominal else q).itertuples())
        for a,b in zip(records,records[1:]):
            if nominal:
                if not (a.NOMTIME<b.NOMTIME and b.TIME<a.TIME):continue
                signal='SAMPLE_ORDER_INVERSION'
            else:
                if not (tp<a.TIME<b.TIME and b.DV>=1.5*a.DV and b.DV-a.DV>=max(.5,.02*peak)):continue
                signal='POST_PEAK_RISE'
                cap[b.Index]=a.DV
            findings.append(dict(usubjid=u,period=p,earlier_nominal_h=a.NOMTIME,later_nominal_h=b.NOMTIME,
                signal=signal,action='RETAIN_AND_REVIEW',rationale=f'Recorded {a.TIME} to {b.TIME} h, {a.DV} to {b.DV} ng/mL. No confirmed cause.'))
    if cap:
        tails.append([auc([(a.TIME,c.get(a.Index,a.DV)) for a in records if a.TIME>=tp],q.TIME.max()) for c in [{},cap]])

pairs={'RT':[],'TR':[]}
for r in ledger.query('PERIOD==1').itertuples():
    u,s,c=r.USUBJID,r.SEQUENCE,r.ANALYSIS_COHORT
    pop=dict(usubjid=u,sequence=s,cohort=c)
    pair={}
    for p in [1,2]:
        x=profiles.get((u,p),{})
        base=bool(x and c=='RANDOMIZED' and x['administered_dose_mg']>0)
        cm=base and x['cmax_ng_ml']>0
        win=base and (x['auc_window_h_ng_ml'] or 0)>0
        if p==1:e['window_analysis_set'].append(dict(usubjid=u,assigned_cohort=c,eligible_cmax=bool(cm),eligible_window_auc=bool(win)))
        ok=cm and win and x['auclast_h_ng_ml']>0 and x['administered_dose_mg']==x['prescribed_dose_mg'] and x['treatment_role']==s[p-1]
        pop[f'period_{p}_has_profile']=bool(x)
        pop[f'period_{p}_eligible']=bool(ok)
        if ok:pair[s[p-1]]=x
    pop['included_in_primary_pairs']=len(pair)==2
    if len(pair)==2:pairs[s].append(pair)
    e['population'].append(pop)

nr,nt=map(len,pairs.values())
assert min(nr,nt)>=2
df=nr+nt-2
metrics=dict(n_primary_pairs=df+2,decision='EXPOSURE_RATIOS_ONLY')
for endpoint,key,prefix in [('AUCLAST','auclast_h_ng_ml','auc'),('CMAX','cmax_ng_ml','cmax')]:
    means=[]
    ss=0
    for s,group in pairs.items():
        d=[log(x['T'][key]/x['R'][key]) for x in group]
        m=mean(d)
        means.append(m)
        sq=sum((z-m)**2 for z in d)
        ss+=sq
        e['crossover_sequence_summary'].append(dict(scenario='OBSERVED',endpoint=endpoint,sequence=s,
            n_randomized=sum(x['sequence']==s and x['cohort']=='RANDOMIZED' for x in e['population']),
            n_finite_pairs=len(d),mean_log_test_reference=m,centered_sum_squares=sq))
    v=ss/df
    se=sqrt(v*(1/nr+1/nt))/2
    half=t.ppf(.95,df)*se
    effect=mean(means)
    ratios=dict(gmr=exp(effect),ci90_lower=exp(effect-half),ci90_upper=exp(effect+half))
    metrics.update({prefix+'_'+k:w for k,w in ratios.items()})
    e['crossover_model'].append(dict(endpoint=endpoint,n_rt=nr,n_tr=nt,residual_df=df,**ratios,
        period2_vs_period1_ratio=exp((means[0]-means[1])/2),within_subject_cv=sqrt(expm1(v/2))))
    e['crossover_interval_audit'].append(dict(endpoint=endpoint,scenario='OBSERVED',n_finite_pairs=df+2,
        residual_df=df,pooled_log_contrast_variance=v,log_treatment_effect=effect,log_treatment_se=se,
        **ratios,decision=metrics['decision']))
w=e['window_analysis_set']
ops=dict(n_assigned_subjects=len(w),n_randomized_subjects=sum(x['assigned_cohort']=='RANDOMIZED' for x in w),
    n_exploratory_subjects=sum(x['assigned_cohort']=='EXPLORATORY_LEAD_IN' for x in w),
    n_documented_dose_modifications=int((ledger.ADMINISTERED_DOSE_MG!=ledger.PRESCRIBED_DOSE_MG).sum()),
    n_confirmed_samples_excluded=0,n_assigned_treatment_discrepancies=int((obs.TRT!=obs.ASSIGNED_TREATMENT).sum()),
    n_primary_evaluable_first_period_auc_window=sum(x['eligible_window_auc'] for x in w),
    n_primary_evaluable_first_period_cmax=sum(x['eligible_cmax'] for x in w))
sens=dict(n_profiles=len(tails),observed_tail_auc_gmean_h_ng_ml=geometric_mean(x[0] for x in tails) if tails else None,
    capped_tail_auc_gmean_h_ng_ml=geometric_mean(x[1] for x in tails) if tails else None)
solution=dict(task_id=plan['task_id'],metrics=metrics,benchmark_evidence=e,operations_review=ops,
    pk_tail_review=dict(findings=findings,sensitivity=sens),data_exclusion_log=[],
    assumptions_and_deviations=['Used ledger assignments and recorded times, retaining unresolved inversions and rises. Assumed isolated doses without carryover. Reduced doses and incomplete pairs were excluded from the contrast.'],
    regulatory_conclusion=f"With inhibitor versus alone, adjusted AUClast and Cmax ratios were {metrics['auc_gmr']:.3f} and {metrics['cmax_gmr']:.3f}. This DDI analysis has no prespecified BE threshold.",
    execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python, pandas, scipy'))
for name,value in [('solution',solution),('script_metrics',metrics)]:
    with open(name+'.json','w') as f:json.dump(value,f,indent=2,allow_nan=False)
print(metrics,ops,sens)
