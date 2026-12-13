import csv,json
from datetime import datetime
from math import log,exp,sqrt,expm1
from statistics import mean
from pathlib import Path
from collections import defaultdict
from scipy.stats import t

def key(r):
    return r['USUBJID'],int(r['PERIOD'])

def sample(r):
    return (*key(r),float(r['NOMTIME']))

def utc(x):
    return datetime.fromisoformat(x.replace('Z','+00:00'))

def endpoints(rows,h):
    cmax=max((c for a,c in rows if a>0),default=None)
    bytime=defaultdict(list)
    for a,c in rows:
        bytime[a].append(c)
    points=sorted((a,mean(v)) for a,v in bytime.items())
    def auc(stop):
        if len(points)<2 or not points[0][0]<stop<=points[-1][0]:
            return None
        area=0
        for (a,c),(b,d) in zip(points,points[1:]):
            if a>=stop:
                break
            dt=min(b,stop)-a
            if c>d>0:
                k=log(d/c)/(b-a)
                area+=c*expm1(k*dt)/k
            else:
                area+=dt*(c+(d-c)*dt/(b-a)/2)
        return area
    return cmax,auc(max((a for a,c in points if c>0),default=0)),auc(h) if 0 in bytime else None

def solve(path):
    plan=json.loads((path/'docs/source_plan.json').read_text())
    def read(file):
        with (path/file).open() as f:
            return list(csv.DictReader(f))
    assign={key(r):r for r in read('data/assignment.csv')}
    admin={key(r):r for r in read('data/administration.csv')}
    paired='-D5-' in next(iter(assign))[0]
    base={sample(r) for r in read('data/sample_adjudication.csv') if r['DECISION']=='EXCLUDE_SAMPLE'}
    obs={}
    group=defaultdict(list)
    for r in read('data/raw_edc_extract.csv'):
        if int(r['Ev_Flag']):
            continue
        s,p,n=r['Subj_Identifier'],int(r['Period_Num']),float(r['Nom_Hr'])
        assert (s,p,n) not in obs
        group[s,p].append((s,p,n))
        obs[s,p,n]=dict(subject=s,period=p,nominal=n,actual=float(r['Act_Time_hr']),
                        concentration=float(r['CONC_ng_mL']),mismatch=r['Trt_Arm_Raw']!=assign[s,p]['ASSIGNED_TREATMENT'])
    for k,r in obs.items():
        r['inverted']=any((k[2]-j[2])*(r['actual']-obs[j]['actual'])<0 for j in group[k[:2]])
    history=defaultdict(list)
    ids=set()
    for e in read(plan['history']):
        if sample(e) not in obs or not e['source_id'] or e['source_id'] in ids:
            raise ValueError('invalid source')
        ids.add(e['source_id'])
        history[sample(e)].append(e)
    for chain in history.values():
        chain.sort(key=lambda e:utc(e['effective_utc']))
        prev=''
        for v,e in enumerate(chain,1):
            if (int(e['version'])!=v or e['supersedes']!=prev
                or (e['field'],e['status']) not in [('identity','CONFIRMED'),('identity','UNRESOLVED'),('shape','OPEN')]
                or v>1 and (utc(e['effective_utc'])<=utc(last['effective_utc']) or
                    (last['field'],last['status'],e['field'],e['status'])!=('identity','CONFIRMED','identity','UNRESOLVED'))):
                raise ValueError('invalid source')
            prev=e['source_id']
            last=e
    decisions,periods,population,summary=[],[],[],[]
    subjects=sorted({s for s,p in assign})
    for view,cfg in plan['views'].items():
        sources=defaultdict(list)
        exclude=base.copy()
        for k,chain in history.items():
            event=status='NONE'
            for e in chain:
                if utc(e['effective_utc'])<=utc(cfg['through']):
                    event,status=e['source_id'],e['status']
            if event!='NONE':
                sources[k[:2]].append(event)
            sensitive=status=='UNRESOLVED' and cfg['exclude_unresolved']
            if status=='CONFIRMED' or sensitive:
                exclude.add(k)
            elif status=='UNRESOLVED':
                exclude.discard(k)
            action=('SENSITIVITY_EXCLUDE' if sensitive else 'EXCLUDE' if k in exclude else
                    'RETAIN_FLAG' if status!='NONE' else 'RETAIN')
            decisions.append(dict(view=view,subject=k[0],period=k[1],nominal=k[2],event=event,status=status,action=action))
        profiles={}
        predose=set()
        for (s,p),r in sorted(assign.items()):
            a=admin[s,p]
            dose=float(a['ADMINISTERED_DOSE_MG'])
            rows=[]
            for k in group[s,p]:
                obs[k]['keep_'+view.lower()]=k not in exclude
                if k not in exclude:
                    rows.append((obs[k]['actual'],obs[k]['concentration']))
                    if obs[k]['actual']==0:
                        predose.add((s,p))
            cmax,last,window=endpoints(rows,plan['window_h'])
            raw=len(group[s,p])
            reason='NO_RECORDS' if not raw else 'ALL_EXCLUDED' if not rows else 'NO_WINDOW' if window is None else 'COMPLETE'
            profiles[s,p]=dict(view=view,subject=s,period=p,cohort=r['ANALYSIS_COHORT'],arm=r['ASSIGNED_TREATMENT'],
                dose=dose,modified=dose!=float(a['PRESCRIBED_DOSE_MG']),n_raw=raw,n_used=len(rows),reason=reason,
                cmax=cmax,last=last,window=window,sources='|'.join(sorted(sources[s,p])) or 'NONE')
            periods.append(profiles[s,p])
        contributors=[]
        for s in subjects:
            seq=assign[s,1]['SEQUENCE']
            rr=[profiles[s,p] for p in ([1,2] if paired else [1])]
            order=''.join('R' if r['arm']=='VICTIM_ALONE' else 'T' for r in rr)
            if any(r['cohort']!=('RANDOMIZED' if paired else 'PK_COHORT') for r in rr):
                reason='OUTSIDE_COHORT'
            elif any(not r['n_used'] for r in rr):
                reason='MISSING_PROFILE'
            elif paired and any(r['modified'] for r in rr):
                reason='DOSE_DEVIATION'
            elif any((r['cmax'] or 0)<=0 or (r['last'] or 0)<=0 or paired and
                     ((r['window'] or 0)<=0 or (s,r['period']) not in predose) for r in rr):
                reason='INCOMPLETE_ENDPOINT'
            elif paired and order!=seq:
                reason='WRONG_SEQUENCE'
            else:
                reason='INCLUDED'
                contributors.append((seq,rr))
            population.append(dict(view=view,subject=s,sequence=seq,included=reason=='INCLUDED',reason=reason))
        for endpoint,col in [('CMAX','cmax'),('AUCLAST','last')]+([] if paired else [('WINDOW','window')]):
            estimate=lower=upper=None
            scope='INSUFFICIENT'
            if paired:
                groups={'RT':[],'TR':[]}
                for seq,rr in contributors:
                    groups[seq].append(log(rr[seq.index('T')][col]/rr[seq.index('R')][col]))
                n=len(contributors)
                if min(map(len,groups.values()))>=plan['min_per_sequence']:
                    center=mean(map(mean,groups.values()))
                    var=sum((x-mean(g))**2 for g in groups.values() for x in g)/(n-2)
                    half=t.ppf((1+plan['confidence'])/2,n-2)*sqrt(var*sum(1/len(g) for g in groups.values()))/2
                    estimate,lower,upper=map(exp,[center,center-half,center+half])
                    scope='EXPOSURE_RATIOS_ONLY'
            else:
                values=[log(rr[0][col]) for seq,rr in contributors if (rr[0][col] or 0)>0]
                n=len(values)
                if n:
                    estimate=exp(mean(values))
                    scope='DESCRIPTIVE'
            summary.append(dict(view=view,endpoint=endpoint,assigned=len(subjects),missing=sum(not r['n_raw'] for r in profiles.values()),
                excluded=len(exclude),n=n,estimate=estimate,lower=lower,upper=upper,scope=scope))
    return dict(source_samples=list(obs.values()),source_decisions=decisions,source_periods=periods,
                source_population=population,source_summary=summary)

if __name__=='__main__':
    for path in Path('.').glob('*/docs/source_plan.json'):
        case=path.parents[1]
        data=solve(case)
        Path(case.name+'.json').write_text(json.dumps(data,allow_nan=False))
