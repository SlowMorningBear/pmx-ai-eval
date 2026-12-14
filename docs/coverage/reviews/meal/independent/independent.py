"""Independent analysis of a clean, unadjudicated two-period crossover."""
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import statistics as st
import sys

import numpy as np
from scipy.stats import linregress, t

conditions = {'C':'FASTED', 'F':'FED'}
primary = ('AUClast','AUCinf','Cmax')
endpoints = primary + ('Tmax','half_life','CL_F','Vz_F')


def seconds(later, earlier):
    return (datetime.fromisoformat(later) - datetime.fromisoformat(earlier)).total_seconds()


def eligibility(a,d,m,first):
    reasons = []
    def check(test, reason):
        if not test:
            reasons.append(reason)
    i = int(a['period'])-1
    seq = a['sequence']
    check(seq in ('CF','FC') and a['assigned']==conditions[seq[i]]==m['observed'],'ASSIGNMENT')
    check(float(d['mg'])==100 and d['formulation']=='IR-A' and d['route']=='ORAL','DOSE')
    dose = d['dose_utc']
    if i:
        check(seconds(dose,first)>=120*3600,'WASHOUT')
    start,end = m['start_utc'],m['end_utc']
    fed = m['observed']=='FED'
    lead = duration = None
    if fed:
        check(m['meal_type']=='HF950' and m['fraction'] and float(m['fraction'])==1,'MEAL')
        if start:
            lead = seconds(dose,start)
        check(lead is not None and 1500<=lead<=2100,'FED_LEAD')
        if start and end:
            duration = seconds(end,start)
        check(duration is not None and 0<duration<=1800 and seconds(dose,end)>=0,'COMPLETION')
    else:
        check(m['meal_type']=='NONE' and not (start or end or m['fraction']),'UNEXPECTED_MEAL')
    until = start if fed else dose
    check(until and m['fast_start_utc'] and seconds(until,m['fast_start_utc'])>=36000,'FAST')
    check(m['dose_water_ml'] and float(m['dose_water_ml'])==240 and m['restricted_water_ok']=='1','WATER')
    check(m['next_food_utc'] and seconds(m['next_food_utc'],dose)>=14400,'LATER_FOOD')
    return dict(eligible=not reasons,reasons=reasons,lead_s=lead,duration_s=duration)


def profile(rows, dose):
    data = {float(s['time_h']):float(s['ng_ml']) for s in rows
            if s['status']=='QUANTIFIED' and float(s['time_h'])>0}
    anchor = any(s['status']=='PREDOSE_ZERO' and float(s['time_h'])==float(s['ng_ml'])==0 for s in rows)
    p = dict.fromkeys(endpoints+('rate','adj_r2','fraction','tail_reason'))
    times = sorted(data)
    p.update(common_window=anchor and 48 in data and len(times)>=2,
             used_h=([0] if anchor else [])+times)
    if times:
        peak = max(times,key=data.get)
        p.update(Cmax=data[peak],Tmax=peak)
    if anchor and len(times)>=2:
        data[0] = 0.
        def area(i,j):
            x,y = data[i],data[j]
            return (j-i)*((x+y)/2 if x<=y else (x-y)/math.log(x/y))
        p['AUClast'] = math.fsum(area(i,j) for i,j in zip([0]+times,times))
    tail = [24,32,40,48]
    if not all(i in data for i in tail) or peak>=24:
        p['tail_reason']='TAIL_TIMES'
        return p
    fit = linregress(tail,[math.log(data[i]) for i in tail])
    p['adj_r2']=1-1.5*(1-fit.rvalue**2)
    if not (fit.slope<0 and p['adj_r2']>=.9):
        p['tail_reason']='TAIL_FIT'
        return p
    k = -fit.slope
    p.update(rate=k,half_life=math.log(2)/k)
    if p['AUClast'] is None:
        p['tail_reason']='NO_AREA'
        return p
    extra = data[times[-1]]/k
    inf = p['AUClast']+extra
    p['fraction']=extra/inf
    if p['fraction']<=.20:
        cl = 1000*dose/inf
        p.update(AUCinf=inf, CL_F=cl, Vz_F=cl/k)
    else:
        p['tail_reason']='EXTRAPOLATION'
    return p


def describe(records,cond,key):
    rows = [r for r in records if r['condition']==cond and r['eligible'] and r[key] is not None]
    x = [r[key] for r in rows]
    out = dict(ids=[r['dose_id'] for r in rows], n=len(x), min=min(x,default=None), max=max(x,default=None))
    if key=='Tmax':
        return dict(out,median=st.median(x) if x else None)
    mean = st.mean(x) if x else None
    sd = st.stdev(x) if len(x)>1 else None
    return dict(out,mean=mean,sd=sd,cv_pct=100*sd/mean if mean and sd is not None else None)


def contained(low,high):
    return low>=.8 and high<=1.25


def contrast(groups,key):
    ids,excluded = [],{}
    counts = dict(CF=0,FC=0)
    for sid, pair in groups.items():
        reasons = []
        for p in pair:
            codes = list(p['reasons'])
            if not p['common_window']:
                codes.append('WINDOW')
            if p[key] is None:
                codes.append(p['tail_reason'] if key=='AUCinf' else 'UNAVAILABLE')
            reasons.extend(p['dose_id']+'_'+c for c in codes)
        if reasons:
            excluded[sid]=reasons
        else:
            ids.append(sid)
            counts[pair[0]['sequence']]+=1
    result = dict(ids=ids,excluded=excluded,n=len(ids),counts=counts,ratio=None,
                  lower=None,upper=None,contained=None,estimate=None,se=None,df=None)
    if min(counts.values())<2:
        return result
    n = len(ids)
    X = np.zeros((2*n,n+2))
    y = np.empty(2*n)
    for i,sid in enumerate(ids):
        for j,p in enumerate(groups[sid]):
            row = 2*i+j
            X[row,i]=1
            X[row,-2:]=[p['period']==2,p['condition']=='FED']
            y[row]=math.log(p[key])
    beta,rss,rank,_ = np.linalg.lstsq(X,y,rcond=None)
    assert rank==n+2
    df = len(y)-int(rank)
    se = math.sqrt(rss.item()/df*np.linalg.inv(X.T@X)[-1,-1])
    b = float(beta[-1])
    width = t.ppf(.95,df)*se
    lo,hi = math.exp(b-width),math.exp(b+width)
    return dict(result,estimate=b,se=se,df=df,ratio=math.exp(b),lower=lo,upper=hi,
                contained=contained(lo,hi))


def decision(inf,peak):
    if None in (inf,peak):
        return 'INSUFFICIENT'
    return 'CRITERION_MET' if inf and peak else 'CRITERION_NOT_MET'


def analyze(folder):
    def read(table):
        with (Path(folder)/(table+'.csv')).open() as f:
            return list(csv.DictReader(f))
    assert not read('adjudication')
    doses = {r['dose_id']:r for r in read('dose')}
    meals = {r['dose_id']:r for r in read('meal')}
    samples = {k:[] for k in doses}
    for row in read('samples'):
        samples[row['dose_id']].append(row)
    records, groups = {},{}
    for a in sorted(read('assignment'),key=lambda a:(a['subject'],a['period'])):
        k,sid = a['dose_id'],a['subject']
        d,m,rows = doses[k],meals[k],samples[k]
        assert all((r['subject'],r['period'])==(sid,a['period']) for r in [d,m]+rows)
        pair = groups.setdefault(sid,[])
        p = dict(subject=sid,period=int(a['period']),dose_id=k,sequence=a['sequence'],
                 condition=m['observed'],assignment_id=a['assignment_id'],meal_id=m['meal_id'],
                 specimens=[r['specimen'] for r in rows],dose_utc=d['dose_utc'])
        p.update(eligibility(a,d,m,pair[0]['dose_utc'] if pair else None))
        p.update(profile(rows,float(d['mg'])))
        assert k not in records
        pair.append(p)
        records[k]=p
    for pair in groups.values():
        assert [p['period'] for p in pair]==[1,2] and pair[0]['sequence']==pair[1]['sequence']
    descriptive = {c:{e:describe(records.values(),c,e) for e in endpoints} for c in conditions.values()}
    effects = {e:contrast(groups,e) for e in primary}
    return dict(periods=records,descriptive=descriptive,effects=effects,direction='FED/FASTED',
                joint=decision(effects['AUCinf']['contained'],effects['Cmax']['contained']),
                clinical='CLINICAL_RELEVANCE_UNRESOLVED')


if __name__=='__main__':
    Path(sys.argv[2]).write_text(json.dumps(analyze(sys.argv[1]),indent=2,allow_nan=False)+'\n')
