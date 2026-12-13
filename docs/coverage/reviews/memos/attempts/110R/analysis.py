import pandas as pd
import numpy as np
import json

def read(name):
    return pd.read_csv('data/'+name+'.csv')

raw = read('raw_edc_extract').rename(columns={'Subj_Identifier':'USUBJID','Period_Num':'PERIOD','Nom_Hr':'NOMTIME'})
subjects = read('assignment').merge(read('administration'),on=['USUBJID','PERIOD'],validate='1:1').query('PERIOD==1 and ANALYSIS_COHORT!="EXPLORATORY_LEAD_IN"')
assert subjects.ADMINISTERED_DOSE_MG.gt(0).all()
subjects['group']=subjects.USUBJID.map(raw.groupby('USUBJID').ORGAN_GROUP.first())
trace=raw.query('Ev_Flag==0 and PERIOD==1').merge(read('sample_adjudication'),how='left',on=['USUBJID','PERIOD','NOMTIME'],validate='m:1')

def integrate(p):
    q=p.loc[p.LLOQ_Flag_Raw==0,'Act_Time_hr']
    if q.max()<24: return np.nan
    c=p.CONC_ng_mL.where(p.LLOQ_Flag_Raw==0,np.nan).astype(float)
    c=c.mask((p.LLOQ_Flag_Raw==1)&(p.Act_Time_hr<q[q>0].min()),0)
    series=c.groupby(p.Act_Time_hr).mean().dropna()
    series.loc[0]=series.get(0,0)
    points=list(series.sort_index().items())
    area=0
    for (t,a),(u,b) in zip(points,points[1:]):
        if t>=24: break
        dt=min(u,24)-t
        if a>b>0:
            k=np.log(b/a)/(u-t)
            area+=a*np.expm1(k*dt)/k
        else:
            area+=dt*(a+(b-a)*dt/(u-t)/2)
    return area

aucs={s:integrate(p) for s,p in trace[trace.DECISION.isna()].groupby('USUBJID')}
subjects['auc']=subjects.USUBJID.map(aucs)/subjects.ADMINISTERED_DOSE_MG
subjects['auc']=subjects.auc.where(np.isfinite(subjects.auc)&subjects.auc.gt(0))
stats=subjects.groupby('group').auc.agg(['size','count',lambda a:np.exp(np.log(a).mean())])
print(stats)
claims=[]
T,N,G=stats.loc['NORMAL']
for group in ['NORMAL','MILD','MODERATE','SEVERE']:
    total,n,gm=stats.loc[group]
    ref=group=='NORMAL'
    ratio=gm/G
    factor=2**((total-n)/total+(T-N)/T)
    claims.append(dict(source=('special_population_exposure.' if ref else 'renal_missingness_bounds.')+group,
        population=group,n=int(n),total=int(total),hits=None,estimate=gm if ref else ratio,
        lower=None if ref else ratio/factor,upper=None if ref else ratio*factor,
        unit='ng*h/mL/mg' if ref else 'ratio',uncertainty='DESCRIPTIVE_ONLY' if ref else 'MISSINGNESS_RANGE',
        scope='REFERENCE' if ref else 'OBSERVED_COMPARISON'))
s=claims[-1]
assert s['lower']<1<s['upper']
memo=f"""No dose change can be justified from this comparison because the study prespecified no clinical exposure target. Among evaluable period-one participants, the observed geometric mean AUC0–24 per administered mg was {s['estimate']:.2f} times as high with severe renal impairment as with normal function. Three severe and one normal profile lacked evaluable exposure. Assigning missing values half or twice their own group's observed geometric mean yielded a ratio range of {s['lower']:.2f}–{s['upper']:.2f}. This sensitivity range includes equality and a possible reversal. It does not quantify sampling uncertainty or establish a causal effect."""
assert len(memo.split())<=120
with open('memo.json','w') as out:
    json.dump(dict(memo=memo,claims=claims),out,indent=2,allow_nan=False)
