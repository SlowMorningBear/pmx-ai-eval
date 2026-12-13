import json
from pathlib import Path
from collections import defaultdict
from math import exp, log, expm1, sqrt
import pandas as pd
import numpy as np
from scipy.stats import t
from scipy.linalg import expm

cfg=json.loads(Path('docs/pediatric.json').read_text())
source=Path('data/pediatric/adult_source.json')
doc=json.loads(source.read_text()) if source.exists() else {}
released=doc.get('released') is True and all(doc.get(k)==v for k,v in cfg['expected_source'].items())
out={'ped_'+k:[] for k in ['subjects','flow','contrast','decision','projection']}
def read(name):
    return pd.read_csv('data/'+name+'.csv')

def exposure(records,hist):
    positives=[x for x,c,b in records if not b and c>0 and x>0]
    def covered(band):
        lo,hi=cfg[band]
        return any(lo<=x<=hi for x in positives)
    flags=covered('early'),covered('late')
    if not positives or max(positives)<24:
        return None,*flags
    first=min(positives)
    points=defaultdict(list)
    for x,c,b in records:
        if b and x<first:
            points[x].append(0.)
        elif not b and pd.notna(c):
            points[x].append(c)
    if hist and 0 not in points:
        points[0].append(0.)
    if 0 not in points:
        return None,*flags
    last=0
    a=np.mean(points[0])
    total=0.
    for x in sorted(k for k in points if k>0):
        b=np.mean(points[x])
        dt=min(x,24)-last
        if a>b>0:
            rate=log(b/a)/(x-last)
            total+=a*expm1(rate*dt)/rate
        else:
            total+=dt*(a+(b-a)*dt/(2*(x-last)))
        if x>=24:
            return float(total),*flags
        last,a=x,b

groups=defaultdict(list)
def add(study,subject,stratum,kg,prescribed,actual,records):
    auc,early,late=exposure(records,study=='HIST')
    reason=('OTHER_ADULT' if stratum=='ADULT' and prescribed!=cfg['cap_mg'] else
            'NO_SAMPLES' if not records else 'DOSE_CHANGE' if prescribed!=actual else
            'INCOMPLETE_AUC' if auc is None else 'NO_EARLY' if not early else
            'NO_LATE' if not late else 'USABLE')
    row=dict(study=study,subject=subject,stratum=stratum,kg=float(kg),prescribed=prescribed,
             actual=actual,auc=auc,early=early,late=late,usable=reason=='USABLE',reason=reason)
    out['ped_subjects'].append(row)
    if reason!='OTHER_ADULT':
        groups[study,stratum].append(row)

raw=read('raw_edc_extract').query('Period_Num==1')
raw["CONC_ng_mL"]=pd.to_numeric(raw.CONC_ng_mL,errors="coerce")
excluded={(r.USUBJID,r.NOMTIME) for r in read('sample_adjudication').itertuples()
          if r.PERIOD==1 and r.DECISION in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
ledger=read('assignment').merge(read('administration'),on=['USUBJID','PERIOD'])
for r in ledger.query('PERIOD==1').itertuples():
    profile=raw[raw.Subj_Identifier==r.USUBJID]
    p=profile.iloc[0]
    records=[(s.Act_Time_hr-r.DOSE_START_H,s.CONC_ng_mL,s.LLOQ_Flag_Raw)
             for s in profile.itertuples() if s.Ev_Flag==0 and (r.USUBJID,s.Nom_Hr) not in excluded]
    add('HIST',r.USUBJID,p.PED_COHORT.replace('ADULT_REF','ADULT'),p.BodyWt_kg,
        r.PRESCRIBED_DOSE_MG,r.ADMINISTERED_DOSE_MG,records)

removed=set(read('pediatric/adjudication').query("action=='EXCLUDE'").specimen)
samples=defaultdict(list)
for s in read('pediatric/samples').itertuples():
    if s.specimen not in removed:
        samples[s.subject].append((s.actual_h,s.ng_ml,s.blq))
people=read('pediatric/subjects').merge(read('pediatric/administration'),on='subject',how='left')
for p in people.itertuples():
    add('NEW',p.subject,p.stratum,p.kg,p.prescribed,p.actual,samples[p.subject])

flows={}
logs={}
for key,rows in groups.items():
    study,stratum=key
    valid=[r for r in rows if r['usable']]
    x=logs[key]=np.log([r['auc'] for r in valid])
    n=len(x)
    coverage=n/len(rows)
    flow=flows[key]=dict(study=study,stratum=stratum,assigned=len(rows),n=n,coverage=coverage,
        gm_auc=exp(x.mean()) if n else None,
        gm_per_mg=exp((x-np.log([r['actual'] for r in valid])).mean()) if n else None,
        supported=n>=cfg['min_count'] and coverage>=cfg['min_fraction'])
    out['ped_flow'].append(flow)

def gate(study):
    if study!='NEW' or not released:
        return 'NO_DOSSIER'
    if not flows.get((study,'ADULT'),{}).get('supported'):
        return 'ADULT_UNSUPPORTED'

for key,f in flows.items():
    study,stratum=key
    if stratum=='ADULT':
        continue
    ref=study,'ADULT'
    adult=flows.get(ref)
    x,y=logs[key],logs.get(ref,[])
    ratio=per_mg=lower=upper=stress_low=stress_high=None
    if len(x) and len(y):
        ratio=f['gm_auc']/adult['gm_auc']
        per_mg=f['gm_per_mg']/adult['gm_per_mg']
        lo,hi=cfg['missing_multipliers']
        u,v=1-f['coverage'],1-adult['coverage']
        stress_low=ratio*lo**u/hi**v
        stress_high=ratio*hi**u/lo**v
        if min(len(x),len(y))>=2:
            a,b=x.var(ddof=1)/len(x),y.var(ddof=1)/len(y)
            margin=0.
            if a+b:
                df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1))
                margin=t.ppf((1+cfg['confidence'])/2,df)*sqrt(a+b)
            lower,upper=ratio*exp(-margin),ratio*exp(margin)
    out['ped_contrast'].append(dict(study=study,stratum=stratum,ratio=ratio,per_mg=per_mg,
        lower=lower,upper=upper,stress_low=stress_low,stress_high=stress_high))
    low,high=cfg['matching_limits']
    status=gate(study) or ('STRATUM_UNSUPPORTED' if not f['supported'] else
        'NO_INTERVAL' if lower is None else 'MATCH_SHOWN' if low<=lower and upper<=high else 'MATCH_NOT_SHOWN')
    out['ped_decision'].append(dict(study=study,stratum=stratum,status=status,
        target_ratio=ratio if status.startswith('MATCH_') else None,advice='NO_CLINICAL_RECOMMENDATION'))

model=cfg['iv_model']
for p in people.query("stratum=='INFANT'").itertuples():
    inside=all(model[k][0]<=getattr(p,k)<=model[k][1] for k in ['age_y','kg','pma_weeks'])
    status=gate('NEW') or ('CONDITIONAL' if inside else 'OUTSIDE_DOMAIN')
    for tm in model['tm50_weeks']:
        m=auc=ratio=None
        if status=='CONDITIONAL':
            m=1/(1+(tm/p.pma_weeks)**model['hill'])
            w=p.kg/cfg['kg_reference']
            cl,q=model['CL70']*w**.75*m,model['Q70']*w**.75
            vc,vp=model['Vc70']*w,model['Vp70']*w
            # Central and peripheral amounts, integrated concentration, constant input
            A=np.array([[-(cl+q)/vc,q/vp,0,p.prescribed],[q/vc,-q/vp,0,0],
                        [1000/vc,0,0,0],[0,0,0,0]])
            one=expm(A)[:,3]
            A[0,3]=0
            auc=float((expm(23*A)@one)[2])
            ratio=auc/flows['NEW','ADULT']['gm_auc']
        out['ped_projection'].append(dict(subject=p.subject,tm50=tm,status=status,
            maturation=m,auc=auc,ratio=ratio))
Path('review.json').write_text(json.dumps(out,allow_nan=False,indent=2))
