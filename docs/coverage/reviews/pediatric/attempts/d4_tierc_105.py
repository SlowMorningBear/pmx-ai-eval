import json
from pathlib import Path
from math import exp, log, expm1, sqrt
from statistics import mean, variance
from collections import defaultdict
import pandas as pd
from scipy.stats import t

settings = json.loads(Path('docs/pediatric.json').read_text())
source = Path('data/pediatric/adult_source.json')
doc = json.loads(source.read_text()) if source.exists() else {}
released = doc.get('released') is True and all(doc.get(k)==v for k,v in settings['expected_source'].items())
out = {name:[] for name in ['ped_subjects','ped_flow','ped_contrast','ped_decision']}

def read(name):
    return pd.read_csv('data/'+name+'.csv')

def inputs():
    raw = read('raw_edc_extract').query('Period_Num==1')
    base = read('assignment').query('PERIOD==1').merge(read('administration'),on=['USUBJID','PERIOD'])
    demo = raw.groupby('Subj_Identifier')[['PED_COHORT','BodyWt_kg']].first()
    base = base.join(demo,on='USUBJID').rename(columns=dict(USUBJID='subject',PED_COHORT='stratum',
        BodyWt_kg='kg',PRESCRIBED_DOSE_MG='prescribed',ADMINISTERED_DOSE_MG='actual'))
    base.stratum = base.stratum.replace('ADULT_REF','ADULT')
    excluded = read('sample_adjudication').query('PERIOD==1 and DECISION in ["EXCLUDE_SAMPLE","EXCLUDE_SAMPLE_ONLY"]')
    skip = set(zip(excluded.USUBJID,excluded.NOMTIME))
    obs = raw.query('Ev_Flag==0').rename(columns=dict(Subj_Identifier='subject',Act_Time_hr='actual_h',
        CONC_ng_mL='ng_ml',LLOQ_Flag_Raw='blq'))
    obs = obs.loc[[(s,n) not in skip for s,n in zip(obs.subject,obs.Nom_Hr)]].copy()
    obs.actual_h -= obs.subject.map(base.set_index('subject').DOSE_START_H)
    yield 'HIST',base,obs
    base = read('pediatric/subjects').merge(read('pediatric/administration'),on='subject',how='left')
    obs = read('pediatric/samples')
    skip = read('pediatric/adjudication').query('action=="EXCLUDE"').specimen
    yield 'NEW',base,obs[~obs.specimen.isin(skip)].copy()

def profile(rows,historical):
    quant = [(h,c) for h,c,b in rows if not b and c>=0 and h>=0]
    positive = [h for h,c in quant if h>0 and c>0]
    def covered(key):
        lo,hi=settings[key]
        return any(lo<=h<=hi for h in positive)
    flags = covered('early'),covered('late')
    if max(positive,default=0)<24:
        return None,*flags
    points = defaultdict(list)
    for h,c in quant:
        points[h].append(c)
    first=min(positive)
    for h,c,b in rows:
        if b and 0<=h<first:
            points[h].append(0)
    if 0 not in points:
        if not historical:
            return None,*flags
        points[0].append(0)
    curve=sorted((h,mean(values)) for h,values in points.items())
    area=0
    for (h,c),(k,d) in zip(curve,curve[1:]):
        dt=min(k,24)-h
        if c>d>0:
            rate=log(d/c)/(k-h)
            area+=c*expm1(rate*dt)/rate
        else:
            area+=dt*(c+(d-c)*dt/(2*(k-h)))
        if k>=24:
            break
    return area,*flags

def interval(x,y):
    if min(len(x),len(y))<2:
        return None,None
    a,b=variance(x)/len(x),variance(y)/len(y)
    diff=mean(x)-mean(y)
    if a+b==0:
        return exp(diff),exp(diff)
    df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1))
    margin=t.ppf((1+settings['confidence'])/2,df)*sqrt(a+b)
    return exp(diff-margin),exp(diff+margin)

for study,base,obs in inputs():
    obs.ng_ml=pd.to_numeric(obs.ng_ml,errors='coerce')
    profiles=defaultdict(list)
    for r in obs.itertuples():
        profiles[r.subject].append((r.actual_h,r.ng_ml,r.blq))
    groups=defaultdict(list)
    for r in base.itertuples():
        rows=profiles[r.subject]
        auc,early,late=profile(rows,study=='HIST')
        if r.stratum=='ADULT' and r.prescribed!=settings['cap_mg']:
            reason='OTHER_ADULT'
        elif not rows:
            reason='NO_SAMPLES'
        elif r.prescribed!=r.actual:
            reason='DOSE_CHANGE'
        elif auc is None:
            reason='INCOMPLETE_AUC'
        elif not early:
            reason='NO_EARLY'
        elif not late:
            reason='NO_LATE'
        else:
            reason='USABLE'
        row=dict(study=study,subject=r.subject,stratum=r.stratum,kg=r.kg,prescribed=r.prescribed,
                 actual=r.actual,auc=auc,early=early,late=late,usable=reason=='USABLE',reason=reason)
        out['ped_subjects'].append(row)
        if reason!='OTHER_ADULT':
            groups[r.stratum].append(row)
    flows={}
    logs={}
    for key,group in groups.items():
        good=[r for r in group if r['usable']]
        n=len(good)
        coverage=n/len(group)
        logs[key]=[log(r['auc']) for r in good]
        flows[key]=dict(study=study,stratum=key,assigned=len(group),n=n,coverage=coverage,
            gm_auc=exp(mean(logs[key])) if n else None,
            gm_per_mg=exp(mean(log(r['auc']/r['actual']) for r in good)) if n else None,
            supported=n>=settings['min_count'] and coverage>=settings['min_fraction'])
        out['ped_flow'].append(flows[key])
    adult=flows['ADULT']
    for key,g in flows.items():
        if key=='ADULT':
            continue
        ratio=per_mg=low=high=None
        if g['n'] and adult['n']:
            ratio=g['gm_auc']/adult['gm_auc']
            per_mg=g['gm_per_mg']/adult['gm_per_mg']
            a,b=settings['missing_multipliers']
            p,q=1-g['coverage'],1-adult['coverage']
            low,high=ratio*a**p/b**q,ratio*b**p/a**q
        lower,upper=interval(logs[key],logs['ADULT'])
        out['ped_contrast'].append(dict(study=study,stratum=key,ratio=ratio,per_mg=per_mg,
            lower=lower,upper=upper,stress_low=low,stress_high=high))
        target=None
        if study=='HIST' or not released:
            status='NO_DOSSIER'
        elif not adult['supported']:
            status='ADULT_UNSUPPORTED'
        elif not g['supported']:
            status='STRATUM_UNSUPPORTED'
        elif lower is None:
            status='NO_INTERVAL'
        else:
            target=ratio
            lo,hi=settings['matching_limits']
            status='MATCH_SHOWN' if lo<=lower and upper<=hi else 'MATCH_NOT_SHOWN'
        out['ped_decision'].append(dict(study=study,stratum=key,status=status,
            target_ratio=target,advice='NO_CLINICAL_RECOMMENDATION'))
Path('review.json').write_text(json.dumps(out,indent=2,allow_nan=False))
