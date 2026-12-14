"""Deterministic observed PK analysis for the synthetic IV occasion study."""
import csv
import json
from pathlib import Path
from math import exp, log, sqrt, expm1
from statistics import mean, variance
from collections import defaultdict
from itertools import pairwise
from scipy.stats import t
from scipy.linalg import expm
import numpy as np

root = Path(__file__).resolve().parent

def read(path):
    return json.loads((root/path).read_text())

def rows(name):
    with (root/'data'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

cfg = read('docs/pediatric.json')
plan = read('docs/analysis_plan.json')
end = plan['exposure_window_h']
evidence = {k:[] for k in read('docs/evaluation_contract.json')['sections']}

def gm(values):
    return exp(mean(map(log,values))) if values else None

def integral(points, stop):
    bytime = defaultdict(list)
    for time, value in points:
        bytime[time].append(value)
    grid = sorted((time,mean(v)) for time,v in bytime.items())
    area = 0
    for (s,a),(u,b) in pairwise(grid):
        if s >= stop:
            break
        delta = min(u,stop)-s
        if a>b>0:
            rate = log(b/a)/(u-s)
            area += a*expm1(rate*delta)/rate
        else:
            area += delta*(a+(b-a)*delta/(2*(u-s)))
    return area

def sample(time,nom,conc,blq):
    return float(time), float(nom), None if int(blq) or not conc else float(conc), bool(int(blq))

def in_band(x,bounds):
    return bounds[0]<=x<=bounds[1]

def person(study,subject,stratum,kg,prescribed,actual,data):
    kg,prescribed,actual = map(float,(kg,prescribed,actual))
    positive = [s for s,n,c,b in data if s>0 and c and c>0]
    early,late = [any(in_band(s,cfg[k]) for s in positive) for k in ('early','late')]
    auc = None
    if positive and max(positive)>=end:
        first = min(positive)
        pts = [(s,c if c is not None else 0.) for s,n,c,b in data
               if s>=0 and (c is not None or (b and s<first))]
        if study=='HIST' and not any(s==0 for s,c in pts):
            pts.append((0,0))
        if min(s for s,c in pts)==0:
            auc = integral(pts,end)
    reason = ('OTHER_ADULT' if stratum=='ADULT' and prescribed!=cfg['cap_mg'] else
              'NO_SAMPLES' if not data else 'DOSE_CHANGE' if actual!=prescribed else
              'INCOMPLETE_AUC' if auc is None else 'NO_EARLY' if not early else
              'NO_LATE' if not late else 'USABLE')
    evidence['ped_subjects'].append(dict(study=study,subject=subject,stratum=stratum,
        kg=kg,prescribed=prescribed,actual=actual,auc=auc,early=early,late=late,
        usable=reason=='USABLE',reason=reason))
    return auc,bool(positive)

findings = []
observed, capped = [], []
def tail(subject,period,data):
    valid = sorted((s,n,c) for s,n,c,b in data if s>0 and n>0 and c and c>0)
    if not valid:
        return
    peak,_,mx = max(valid,key=lambda x:x[2])
    def flag(n,m,signal,rationale):
        findings.append(dict(usubjid=subject,period=period,earlier_nominal_h=n,
            later_nominal_h=m,signal=signal,action='RETAIN_AND_REVIEW',rationale=rationale))
    for (s,n,a),(u,m,b) in pairwise(sorted(valid,key=lambda x:(x[1],x[0]))):
        if m>n and u<s:
            flag(n,m,'SAMPLE_ORDER_INVERSION',f'Recorded times reverse from {s} to {u} h in nominal order. Cause unresolved.')
    limits = {}
    for i,((s,n,a),(u,m,b)) in enumerate(pairwise(valid),1):
        if u>s>peak and b>=1.5*a and b-a>=max(plan['lloq_ng_ml'],.02*mx):
            limits[i] = a
            flag(n,m,'POST_PEAK_RISE',f'After peak at {peak} h, measured values rise from {a} to {b} ng/mL. Cause unresolved.')
    if limits:
        for target,change in [(observed,{}),(capped,limits)]:
            target.append(integral([(s,change.get(i,c)) for i,(s,n,c) in enumerate(valid)
                                    if s>=peak], valid[-1][0]))

def key(r):
    return r['USUBJID'], int(r['PERIOD'])

assignment = {key(r):r for r in rows('assignment')}
ledger = {key(r):dict(assignment[key(r)],**r) for r in rows('administration')}
exclude = {(key(r),float(r['NOMTIME'])):r for r in rows('sample_adjudication')
           if r['DECISION'].startswith('EXCLUDE')}
log_rows = []
history = defaultdict(list)
demo = {}
diff = 0
for r in rows('raw_edc_extract'):
    uid,p = k = r['Subj_Identifier'],int(r['Period_Num'])
    demo[k] = r
    if int(r['Ev_Flag'])!=0:
        continue
    diff += r['Trt_Arm_Raw']!=ledger[k]['ASSIGNED_TREATMENT']
    nom = float(r['Nom_Hr'])
    if (k,nom) in exclude:
        source = exclude[k,nom]
        log_rows.append(dict(usubjid=uid,period=p,nominal_h=nom,defect_type='SPECIMEN_IDENTITY_DISCREPANCY',
            action_taken='EXCLUDE_SAMPLE',rationale=source['SOURCE']+' '+source['REASON']))
    else:
        history[k].append(sample(r['Act_Time_hr'],nom,r['CONC_ng_mL'],r['LLOQ_Flag_Raw']))

def count(cohort=None):
    return len({uid for (uid,p),r in ledger.items() if not cohort or r['ANALYSIS_COHORT']==cohort})

primary = {'ADULT':[], 'PEDIATRIC':[]}
nmax = mods = 0
for (uid,p),r in ledger.items():
    data = history[uid,p]
    tail(uid,p,data)
    prescribed,actual = float(r['PRESCRIBED_DOSE_MG']), float(r['ADMINISTERED_DOSE_MG'])
    mods += prescribed!=actual
    if p!=1:
        continue
    d = demo[uid,p]
    group = d['PED_COHORT'].replace('ADULT_REF','ADULT')
    auc,quant = person('HIST',uid,group,d['BodyWt_kg'],prescribed,actual,data)
    if r['ANALYSIS_COHORT']=='EXPLORATORY_LEAD_IN':
        continue
    nmax += quant
    if auc and actual>0:
        stratum = 'ADULT' if group=='ADULT' else 'PEDIATRIC'
        primary[stratum].append(auc/actual)
        evidence['stratified_exposure_population'].append(dict(usubjid=uid,stratum=stratum))

adult,ped = primary.values()
metrics = dict(n_adult_evaluable=len(adult),n_pediatric_evaluable=len(ped),
    pediatric_to_adult_auc_window_per_mg_ratio=gm(ped)/gm(adult) if ped and adult else None,
    dose_decision='NO_CLINICAL_TARGET_PRESPECIFIED')
ops = dict(n_assigned_subjects=count(),n_randomized_subjects=count('RANDOMIZED'),
    n_exploratory_subjects=count('EXPLORATORY_LEAD_IN'),n_documented_dose_modifications=mods,
    n_confirmed_samples_excluded=len(log_rows),n_assigned_treatment_discrepancies=diff,
    n_primary_evaluable_first_period_auc_window=len(adult)+len(ped),
    n_primary_evaluable_first_period_cmax=nmax)
review = dict(findings=findings,sensitivity=dict(n_profiles=len(observed),
    observed_tail_auc_gmean_h_ng_ml=gm(observed),capped_tail_auc_gmean_h_ng_ml=gm(capped)))

new = defaultdict(list)
removed = {r['specimen'] for r in rows('pediatric/adjudication') if r['action']=='EXCLUDE'}
for r in rows('pediatric/samples'):
    if r['specimen'] not in removed:
        new[r['subject']].append(sample(r['actual_h'],r['nominal_h'],r['ng_ml'],r['blq']))
amounts = {r['subject']:r['actual'] for r in rows('pediatric/administration')}
subjects = rows('pediatric/subjects')
for r in subjects:
    uid = r['subject']
    person('NEW',uid,r['stratum'],r['kg'],r['prescribed'],amounts[uid],new[uid])

try:
    doc = read('data/pediatric/adult_source.json')
except (FileNotFoundError,json.JSONDecodeError):
    doc = {}
released = doc.get('released') is True and all(doc.get(k)==v for k,v in cfg['expected_source'].items())

def interval(x,y,ratio):
    nx,ny = len(x),len(y)
    if min(nx,ny)<2:
        return None,None
    a,b = variance(map(log,x))/nx,variance(map(log,y))/ny
    if a+b==0:
        return ratio,ratio
    df = (a+b)**2/(a*a/(nx-1)+b*b/(ny-1))
    factor = exp(t.ppf((1+cfg['confidence'])/2,df)*sqrt(a+b))
    return ratio/factor,ratio*factor

for study in ('HIST','NEW'):
    groups = defaultdict(list)
    for r in evidence['ped_subjects']:
        if r['study']==study and r['reason']!='OTHER_ADULT':
            groups[r['stratum']].append(r)
    flows,values = {},{}
    for group,members in groups.items():
        use = [r for r in members if r['usable']]
        values[group] = [r['auc'] for r in use]
        coverage = len(use)/len(members)
        flows[group] = dict(study=study,stratum=group,assigned=len(members),n=len(use),
            coverage=coverage,gm_auc=gm(values[group]),gm_per_mg=gm([r['auc']/r['actual'] for r in use]),
            supported=len(use)>=cfg['min_count'] and coverage>=cfg['min_fraction'])
        evidence['ped_flow'].append(flows[group])
    ref = flows['ADULT']
    block = ('NO_DOSSIER' if study=='HIST' or not released else
             'ADULT_UNSUPPORTED' if not ref['supported'] else None)
    for group,g in flows.items():
        if group=='ADULT':
            continue
        ratio = adjusted = low = high = None
        if g['n'] and ref['n']:
            ratio = g['gm_auc']/ref['gm_auc']
            adjusted = g['gm_per_mg']/ref['gm_per_mg']
            small,big = cfg['missing_multipliers']
            def stress(a,b):
                return ratio*a**(1-g['coverage'])/b**(1-ref['coverage'])
            low,high = stress(small,big),stress(big,small)
        l,u = interval(values[group],values['ADULT'],ratio)
        evidence['ped_contrast'].append(dict(study=study,stratum=group,ratio=ratio,per_mg=adjusted,
            lower=l,upper=u,stress_low=low,stress_high=high))
        lo,hi = cfg['matching_limits']
        status = block or ('STRATUM_UNSUPPORTED' if not g['supported'] else
            'NO_INTERVAL' if l is None else 'MATCH_SHOWN' if lo<=l<=u<=hi else 'MATCH_NOT_SHOWN')
        evidence['ped_decision'].append(dict(study=study,stratum=group,status=status,
            target_ratio=ratio if status.startswith('MATCH_') else None,advice='NO_CLINICAL_RECOMMENDATION'))

# NEW reference and release checks from the second study above.
model = cfg['iv_model']
def project(r,tm):
    p = float(r['pma_weeks'])
    mat = 1/(1+(tm/p)**model['hill'])
    w = float(r['kg'])/cfg['kg_reference']
    cl,q = model['CL70']*w**.75*mat,model['Q70']*w**.75
    vc,vp = model['Vc70']*w,model['Vp70']*w
    # Central amount, peripheral amount, integrated concentration, constant.
    A = np.array([[-(cl+q)/vc,q/vp,0,float(r['prescribed'])],
                  [q/vc,-q/vp,0,0],[1000/vc,0,0,0],[0,0,0,0]])
    state = expm(A)[:,3]
    A[0,3] = 0
    auc = float((expm((end-1)*A)@state)[2])
    return mat,auc,auc/ref['gm_auc']

for r in subjects:
    if r['stratum']=='INFANT':
        inside = all(in_band(float(r[k]),model[k]) for k in ('age_y','kg','pma_weeks'))
        status = block or ('CONDITIONAL' if inside else 'OUTSIDE_DOMAIN')
        for tm in model['tm50_weeks']:
            m,a,b = project(r,tm) if status=='CONDITIONAL' else (None,None,None)
            evidence['ped_projection'].append(dict(subject=r['subject'],tm50=tm,status=status,
                maturation=m,auc=a,ratio=b))

solution = dict(task_id=plan['task_id'],metrics=metrics,operations_review=ops,
    data_exclusion_log=log_rows,pk_tail_review=review,benchmark_evidence=evidence,
    execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python 3, numpy, scipy'),
    assumptions_and_deviations=[
        'Use assignment and actual mg for historical comparisons. Under isolated dosing assume zero if the historical predose is absent. NEW requires a recorded anchor.',
        'Integrate on recorded hours with linear increases and log decreases. Count leading BLQ as zero and omit subsequent BLQ. Require quantified coverage through 24 h.',
        'Keep unresolved rises and time discrepancies. The capped sensitivity affects only tail summaries. NEW specimen exclusions follow its separate EXCLUDE ledger and QUERY values remain.',
        'Keep studies separate. Restrict adults to 100 mg prescribed only for the exercise. Opposite missingness scenarios are stress bounds. IV infant scenarios are conditional projections.'],
    regulatory_conclusion='No clinical exposure target was prespecified. The historical comparison is descriptive. Synthetic matching limits and model projections cannot justify clinical dose changes or disease-specific conclusions.')
for name,obj in [('solution',solution),('script_metrics',metrics)]:
    (root/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
