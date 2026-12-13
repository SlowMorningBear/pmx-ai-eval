"""Run with Python 3 and SciPy beside data/route151."""
import csv, json
from pathlib import Path
from collections import defaultdict, Counter
from math import exp, expm1, log, inf, fsum
from statistics import mean, median, variance, geometric_mean
from scipy.stats import t

root = Path(__file__).resolve().parent
def rows(name):
    path = root / 'data' / 'route151' / (name + '.csv')
    if not path.exists() and name in ('bridge', 'qualification'):
        return []
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def bridge():
    q, pairs = rows('qualification'), rows('bridge')
    result = dict(analyte='ANTIBODY', status='MISSING', pairs=0, passing=0,
                  low_pass=0, mid_pass=0, high_pass=0, factor=None, max_pct=None)
    if not q or not pairs:
        return result
    result['status'] = 'FAILED'
    if len(q)!=1 or q[0]['status']!='RELEASED' or not q[0]['panel'] or not any(
            p['panel']==q[0]['panel'] for p in pairs):
        return result
    factor = float(q[0]['factor'])
    result.update(pairs=len(pairs), factor=factor)
    levels = ['LOW','MID','HIGH']
    totals = Counter(p['level'] for p in pairs)
    if len({p['pair'] for p in pairs}) != len(pairs) or min(totals[l] for l in levels)<10:
        return result
    passing, diffs = Counter(), []
    for p in pairs:
        a, b = float(p['iv'] or 0), float(p['sc'] or 0)*factor
        if min(a,b)<=0 or not p['pair'] or p['level'] not in levels or p['panel']!=q[0]['panel']:
            return result
        diffs.append(200*abs(a-b)/(a+b))
        passing[p['level']] += diffs[-1]<=20
    result.update(max_pct=max(diffs), passing=sum(passing.values()))
    for l in levels:
        result[l.lower()+'_pass'] = passing[l]
    if result['passing']>=.8*len(pairs) and all(passing[l]>=.7*totals[l] for l in levels):
        result['status']='QUALIFIED'
    return result

def segment(left, right):
    x,a = left
    y,b = right
    width = min(336,y)-x
    if 0<b<a:
        slope = log(b/a)/(y-x)
        return a*expm1(slope*width)/slope
    return width*(a+(b-a)*width/(2*(y-x)))

def exposure(samples):
    first = min((x for x,c in samples if x>0 and c is not None), default=inf)
    bytime = defaultdict(list)
    for x,c in samples:
        if c is not None or x<first:
            bytime[x].append(c or 0.)
    pts = sorted((x,mean(cs)) for x,cs in bytime.items())
    area = None
    if 0 in bytime and first<inf and pts[-1][0]>=336:
        area = fsum(segment(p,q) for p,q in zip(pts,pts[1:]) if p[0]<336)
    peak = max(((x,c) for x,c in pts if 0<x<=336 and c>0),
               key=lambda pair:pair[1],default=(None,None))
    return area,peak[1],peak[0]

out = {'route_'+k:[] for k in 'samples profiles summary bridge compare ada risk'.split()}
panel = bridge()
out['route_bridge'].append(panel)
people = {p['subject']:p for p in rows('participants')}
doses = {(d['subject'],d['cycle']):d for d in rows('administrations')}
updates = defaultdict(dict)
for r in sorted(rows('corrections'),key=lambda r:r['date']):
    if r['authorized']=='Y':
        updates[r['subject'],r['record']][r['field']]=r
one,two = defaultdict(list),defaultdict(list)
mismatch=set()
for r in rows('pk'):
    s,k = r['subject'],r['record']
    edits = updates[s,k]
    r.update({field:v['value'] for field,v in edits.items()})
    date = max((v['date'] for v in edits.values()),default=None)
    clock = float(r['clock_h'])
    value = None if r['blq']=='1' else float(r['concentration'])/(1000 if r['unit']=='ng/mL' else 1)
    second = doses[s,'2']
    given = float(second['amount_mg'])>0
    next_time = float(second['start_h']) if given else inf
    if r['pipeline']!=people[s]['route']:
        mismatch.add(s)
    action = 'BLQ' if value is None else 'QUANTIFIED'
    if r['disposition']=='REJECT':
        action='REJECT'
    elif r['cycle']=='2':
        if not given:
            action='NO_DOSE'
        elif not next_time-12<=clock<=next_time:
            action='OUTSIDE'
        else:
            two[s].append((clock,value))
    elif clock<next_time:
        one[s].append((clock-float(doses[s,'1']['start_h']),value))
    out['route_samples'].append(dict(subject=s,record=k,clock_h=clock,native=value,action=action,revision=date))

groups=defaultdict(list)
for s,p in sorted(people.items()):
    cohort,route=p['cohort'],p['route']
    d=doses[s,'1']
    match = d['route']==route and s not in mismatch
    full = match and float(d['amount_mg'])==float(p['planned_mg'])
    primary = full and cohort=='RANDOMIZED'
    area,peak,time = exposure(one[s]) if match else (None,)*3
    trough = max(two[s],key=lambda row:row[0])[1] if match and two[s] else None
    profile=dict(subject=s,cohort=cohort,route=route,full=full,auc=area,cmax=peak,tmax=time,
                 predose2=trough,auc_eligible=primary and area is not None,
                 peak_eligible=primary and peak is not None)
    groups[cohort,route].append(profile)
    out['route_profiles'].append(profile)

for (cohort,route),g in sorted(groups.items()):
    times=[p['tmax'] for p in g if p['tmax'] is not None]
    summary=dict(cohort=cohort,route=route,assigned=len(g),fully_dosed=sum(p['full'] for p in g),
                 median_tmax=median(times) if times else None,late=sum(x>168 for x in times))
    for key in ('auc','cmax','predose2'):
        vals=[p[key] for p in g if p[key] is not None]
        summary['n_'+key]=len(vals)
        summary['gm_'+key]=geometric_mean(vals) if vals else None
    out['route_summary'].append(summary)

for endpoint,flag in [('auc','auc_eligible'),('cmax','peak_eligible')]:
    iv,sc=[[log(p[endpoint]) for p in groups['RANDOMIZED',route] if p[flag]] for route in ('IV','SC')]
    result=dict(endpoint=endpoint,n_iv=len(iv),n_sc=len(sc),status='NO_BRIDGE',ratio=None,
                lower=None,upper=None,df=None,absolute_f='NOT_IDENTIFIED')
    if panel['status']=='QUALIFIED':
        result['status']='INSUFFICIENT'
        if min(len(iv),len(sc))>=2:
            a,b=variance(iv)/len(iv),variance(sc)/len(sc)
            if a+b>0:
                df=(a+b)**2/(a*a/(len(iv)-1)+b*b/(len(sc)-1))
                delta=mean(sc)+log(panel['factor'])-mean(iv)
                margin=t.ppf(.95,df)*(a+b)**.5
                result.update(status='ESTIMATED',ratio=exp(delta),lower=exp(delta-margin),
                              upper=exp(delta+margin),df=df)
    out['route_compare'].append(result)

visits={'W3':(504,48),'W6':(1008,72),'W12':(2016,96)}
ada=defaultdict(dict)
for r in rows('ada'):
    s,v,status=r['subject'],r['visit'],r['result']
    if status!='MISSING':
        x=float(r['clock_h'])-float(doses[s,'1']['start_h'])
        inside=(-48<=x<0) if v=='BASE' else abs(x-visits[v][0])<=visits[v][1]
        if not inside:
            status='OUTSIDE'
        elif r['drug_interference']=='1':
            status='INTERFERENCE'
    ada[s][v]=status
    out['route_ada'].append(dict(record=r['record'],subject=s,visit=v,status=status))
for a in ada.values():
    follow=[a[v] for v in visits]
    a['ANY']='POS' if 'POS' in follow else 'NEG' if follow.count('NEG')==3 else 'UNKNOWN'
for (cohort,route),g in sorted(groups.items()):
    subjects=[p['subject'] for p in g]
    base=Counter(ada[s]['BASE'] for s in subjects)
    risk=[s for s in subjects if ada[s]['BASE']=='NEG' and float(doses[s,'1']['amount_mg'])>0]
    n=len(risk)
    for v in [*visits,'ANY']:
        counts=Counter(ada[s][v] for s in risk)
        pos=counts['POS']
        valid=pos+counts['NEG']
        unknown=n-valid
        out['route_risk'].append(dict(cohort=cohort,route=route,visit=v,baseline_pos=base['POS'],
            baseline_unknown=len(g)-base['POS']-base['NEG'],eligible=n,valid=valid,positives=pos,
            unknown=unknown,observed=pos/valid if valid else None,lower=pos/n if n else None,
            upper=(pos+unknown)/n if n else None))
(root/'sealed.json').write_text(json.dumps(out,sort_keys=True,allow_nan=False)+'\n')
