import csv
import json
from collections import defaultdict
from datetime import datetime
from math import log, exp, sqrt
from statistics import mean
from scipy.stats import t

plan = json.load(open('docs/source_plan.json'))
def read(name):
    with open('data/'+name+'.csv') as f:
        return list(csv.DictReader(f))

def occasion(r):
    return r['USUBJID'], int(r['PERIOD'])

def key(r):
    return (*occasion(r), float(r['NOMTIME']))

def check(condition):
    if not condition:
        raise ValueError('invalid source')

def utc(s):
    return datetime.fromisoformat(s.replace('Z','+00:00'))

assignment = {occasion(r):r for r in read('assignment')}
admin = {occasion(r):r for r in read('administration')}
base = {key(r) for r in read('sample_adjudication')
        if r['DECISION'] in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
profiles = defaultdict(list)
samples = {}
for r in read('raw_edc_extract'):
    if int(r['Ev_Flag']) != 0:
        continue
    k = s,p,h = r['Subj_Identifier'],int(r['Period_Num']),float(r['Nom_Hr'])
    check(k not in samples and (s,p) in assignment)
    row = dict(subject=s,period=p,nominal=h,actual=float(r['Act_Time_hr']),
               concentration=float(r['CONC_ng_mL']),inverted=False,
               mismatch=r['Trt_Arm_Raw'] != assignment[s,p]['ASSIGNED_TREATMENT'])
    for other in profiles[s,p]:
        if (other['nominal']-h)*(other['actual']-row['actual']) < 0:
            other['inverted'] = row['inverted'] = True
    profiles[s,p].append(row)
    samples[k] = row

chains = defaultdict(list)
ids = set()
for r in read('source/history'):
    check(r['source_id'] and r['source_id'] not in ids and key(r) in samples)
    ids.add(r['source_id'])
    chains[key(r)].append(r)
for chain in chains.values():
    chain.sort(key=lambda r:int(r['version']))
    for i,r in enumerate(chain):
        check(int(r['version']) == i+1)
        check(r['supersedes'] == (chain[i-1]['source_id'] if i else ''))
        check((r['field'],r['status']) in [('identity','CONFIRMED'),
            ('identity','UNRESOLVED'),('shape','OPEN')])
        if i:
            prev = chain[i-1]
            check(prev['field']==r['field'] and utc(prev['effective_utc']) < utc(r['effective_utc']))

def endpoints(rows):
    points = defaultdict(list)
    for x in rows:
        points[x['actual']].append(x['concentration'])
    peak = max((x['concentration'] for x in rows if x['actual']>0), default=None)
    curve = sorted((h,mean(cs)) for h,cs in points.items() if h>=0)
    last = max((h for h,c in curve if h>0 and c>0), default=None)
    def auc(end):
        if end is None or 0 not in points or curve[-1][0]<end:
            return None
        total = 0.
        for (a,x),(b,y) in zip(curve,curve[1:]):
            if a>=end:
                break
            span = min(end,b)-a
            if x>y>0:
                rate = log(x/y)/(b-a)
                z = y if b<=end else x*exp(-rate*span)
                total += (x-z)/rate
            else:
                z = x+(y-x)*span/(b-a)
                total += span*(x+z)/2
        return total
    return dict(cmax=peak,last=auc(last),window=auc(plan['window_h']))

out = {'source_samples':list(samples.values()),'source_decisions':[],
       'source_periods':[],'source_population':[],'source_summary':[]}
for view,opts in plan['views'].items():
    flag = 'keep_'+view.lower()
    for k,row in samples.items():
        row[flag] = k not in base
    events = defaultdict(list)
    for k,chain in sorted(chains.items()):
        s,p,h = k
        active = [r for r in chain if utc(r['effective_utc'])<=utc(opts['through'])]
        event = status = 'NONE'
        action = 'EXCLUDE' if k in base else 'RETAIN'
        if active:
            event,status = active[-1]['source_id'],active[-1]['status']
            events[s,p].append(event)
            if status=='CONFIRMED':
                action='EXCLUDE'
            elif status=='UNRESOLVED':
                action='SENSITIVITY_EXCLUDE' if opts['exclude_unresolved'] else 'RETAIN_FLAG'
            elif k not in base:
                action='RETAIN_FLAG'
        samples[k][flag]=action.startswith('RETAIN')
        out['source_decisions'].append(dict(view=view,subject=s,period=p,nominal=h,
            event=event,status=status,action=action))
    persons = defaultdict(list)
    missing = excluded = 0
    predose = set()
    for (s,p),a in sorted(assignment.items()):
        rows = profiles[s,p]
        kept = [x for x in rows if x[flag]]
        missing += not rows
        excluded += len(rows)-len(kept)
        if any(x['actual']==0 for x in kept):
            predose.add((s,p))
        pk = endpoints(kept)
        d = admin[s,p]
        dose = float(d['ADMINISTERED_DOSE_MG'])
        reason = ('NO_RECORDS' if not rows else 'ALL_EXCLUDED' if not kept else
                  'NO_WINDOW' if pk['window'] is None else 'COMPLETE')
        row = dict(view=view,subject=s,period=p,cohort=a['ANALYSIS_COHORT'],
                   arm=a['ASSIGNED_TREATMENT'],dose=dose,modified=dose!=float(d['PRESCRIBED_DOSE_MG']),
                   n_raw=len(rows),n_used=len(kept),reason=reason,
                   sources='|'.join(sorted(events[s,p])) or 'NONE',**pk)
        out['source_periods'].append(row)
        persons[s].append(row)
    pairs = {'RT':[],'TR':[]}
    for s,rows in persons.items():
        seq = assignment[s,rows[0]['period']]['SEQUENCE']
        order = ''.join('R' if x['arm']=='VICTIM_ALONE' else 'T' for x in rows)
        if any(x['cohort']!='RANDOMIZED' for x in rows):
            reason='OUTSIDE_COHORT'
        elif len(rows)!=2 or any(not x['n_used'] for x in rows):
            reason='MISSING_PROFILE'
        elif any(x['modified'] for x in rows):
            reason='DOSE_DEVIATION'
        elif any((s,x['period']) not in predose or
                 any((x[y] or 0)<=0 for y in ('cmax','last','window')) for x in rows):
            reason='INCOMPLETE_ENDPOINT'
        elif seq!=order or seq not in pairs:
            reason='WRONG_SEQUENCE'
        else:
            reason='INCLUDED'
            pairs[seq].append(dict(zip(order,rows)))
        out['source_population'].append(dict(view=view,subject=s,sequence=seq,
            included=reason=='INCLUDED',reason=reason))
    n = sum(map(len,pairs.values()))
    for endpoint,y in [('CMAX','cmax'),('AUCLAST','last')]:
        estimate=lower=upper=None
        scope='INSUFFICIENT'
        if min(map(len,pairs.values()))>=plan['min_per_sequence']:
            groups = [[log(r['T'][y]/r['R'][y]) for r in group] for group in pairs.values()]
            center = mean(map(mean,groups))
            variance = sum(sum((x-m)**2 for x in g) for g,m in zip(groups,map(mean,groups)))/(n-2)
            half = t.ppf((1+plan['confidence'])/2,n-2)*sqrt(variance*sum(1/len(g) for g in groups))/2
            estimate,lower,upper = map(exp,[center,center-half,center+half])
            scope='EXPOSURE_RATIOS_ONLY'
        out['source_summary'].append(dict(view=view,endpoint=endpoint,assigned=len(persons),
            missing=missing,excluded=excluded,n=n,estimate=estimate,lower=lower,upper=upper,scope=scope))

with open('review.json','w') as f:
    json.dump(out,f,allow_nan=False,indent=2)
