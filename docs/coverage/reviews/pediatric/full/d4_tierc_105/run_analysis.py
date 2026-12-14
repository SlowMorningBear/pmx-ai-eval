"""Observed oral exposure for two independent synthetic studies."""
import csv
import json
from collections import defaultdict
from math import exp, log, expm1, sqrt
from pathlib import Path
from statistics import mean, variance
from scipy.stats import t as student

root = Path(__file__).resolve().parent

def read(path):
    return json.loads((root / path).read_text())

def rows(path):
    with (root / 'data' / (path + '.csv')).open() as f:
        return list(csv.DictReader(f))

plan = read('docs/analysis_plan.json')
cfg = read('docs/pediatric.json')
tables = {name: [] for name in read('docs/evaluation_contract.json')['sections']}
findings, original, capped, exclusions = [], [], [], []

def gm(values):
    logs = [log(x) for x in values]
    return exp(mean(logs)) if logs else None

def ratio(x, y):
    return x/y if x and y else None

def integrate(points, end):
    # Collapse simultaneous measurements before time interpolation.
    by_time = defaultdict(list)
    for t, c in points:
        by_time[t].append(c)
    curve = sorted((t, mean(cs)) for t, cs in by_time.items())
    area = 0
    for (t0, a), (t1, b) in zip(curve, curve[1:]):
        if t0 >= end:
            break
        dt = min(t1, end) - t0
        frac = dt / (t1-t0)
        if a > b > 0:
            z = log(b/a)*frac
            area += dt*a*expm1(z)/z
        else:
            area += dt*(a + (b-a)*frac/2)
    return area

def screen(subject, period, positive):
    points = sorted(p for p in positive if p[1] > 0)
    if not points:
        return
    def flag(a, b, signal):
        findings.append(dict(usubjid=subject, period=period, signal=signal,
            earlier_nominal_h=a[1], later_nominal_h=b[1], action='RETAIN_AND_REVIEW',
            rationale=f'Recorded {a[0]} to {b[0]} h, {a[2]} to {b[2]} ng/mL. Cause unresolved.'))
    nominal = sorted(points, key=lambda p:(p[1], p[0]))
    for a,b in zip(nominal, nominal[1:]):
        if b[1]>a[1] and b[0]<a[0]:
            flag(a,b,'SAMPLE_ORDER_INVERSION')
    peak, _, maximum = max(points, key=lambda p:p[2])
    tail = [(t,c) for t,_,c in points if t>=peak]
    scenario = tail.copy()
    for i,(a,b) in enumerate(zip(points,points[1:]),1):
        if b[0]>a[0]>peak and b[2]>=1.5*a[2] and b[2]-a[2]>=max(plan['lloq_ng_ml'],.02*maximum):
            flag(a,b,'POST_PEAK_RISE')
            scenario[i-len(points)] = (b[0],a[2])
    if scenario != tail:
        original.append(integrate(tail,tail[-1][0]))
        capped.append(integrate(scenario,tail[-1][0]))

def analyze(study, subject, group, kg, prescribed, actual, samples, period=1):
    positive = [(t,n,c) for t,n,c,blq in samples if t>0 and not blq and c>0]
    if study=='HIST':
        screen(subject,period,positive)
    if period != 1:
        return
    first = min((p[0] for p in positive), default=float('inf'))
    points = [(t,0 if blq else c) for t,n,c,blq in samples
              if t>=0 and ((blq and t<first) or (not blq and c>=0))]
    if study=='HIST' and not any(t==0 for t,c in points):
        points.append((0,0))
    auc = None
    end = plan['exposure_window_h']
    if any(t==0 for t,c in points) and any(t>=end for t,n,c in positive):
        auc = integrate(points,end)
    def band(l,h):
        return any(l<=t<=h for t,n,c in positive)
    early,late = band(*cfg['early']),band(*cfg['late'])
    if group=='ADULT_REF':
        group='ADULT'
    if group=='ADULT' and prescribed!=cfg['cap_mg']:
        reason='OTHER_ADULT'
    elif not samples:
        reason='NO_SAMPLES'
    elif actual!=prescribed:
        reason='DOSE_CHANGE'
    elif not auc:
        reason='INCOMPLETE_AUC'
    elif not early:
        reason='NO_EARLY'
    elif not late:
        reason='NO_LATE'
    else:
        reason='USABLE'
    tables['ped_subjects'].append(dict(study=study,subject=subject,stratum=group,kg=kg,
        prescribed=prescribed,actual=actual,early=early,late=late,auc=auc,
        usable=reason=='USABLE',reason=reason))
    return max((p[2] for p in positive),default=0),auc

def key(r):
    return r['USUBJID'],int(r['PERIOD'])

assign = {key(r):r for r in rows('assignment')}
admin = {key(r):r for r in rows('administration')}
reject = {(key(r),float(r['NOMTIME'])):r for r in rows('sample_adjudication')
          if r['DECISION'] in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
profiles = defaultdict(list)
groups,weights = {},{}
discrepancies = 0
for r in rows('raw_edc_extract'):
    s=r['Subj_Identifier']
    k=s,int(r['Period_Num'])
    if r['PED_COHORT']:
        groups.setdefault(s,r['PED_COHORT'])
    if r['BodyWt_kg']:
        weights.setdefault(s,float(r['BodyWt_kg']))
    if int(r['Ev_Flag']):
        continue
    discrepancies += r['Trt_Arm_Raw']!=assign[k]['ASSIGNED_TREATMENT']
    n=float(r['Nom_Hr'])
    if (k,n) in reject:
        source=reject[k,n]
        exclusions.append(dict(usubjid=s,period=k[1],nominal_h=n,action_taken='EXCLUDE_SAMPLE',
            defect_type='CONFIRMED_SPECIMEN_IDENTITY_DISCREPANCY',
            rationale=source['SOURCE']+' '+source['REASON']))
        continue
    blq=int(r['LLOQ_Flag_Raw'])
    c=0 if blq else float(r['CONC_ng_mL'] or -1)
    profiles[k].append((float(r['Act_Time_hr']),n,c,blq))

lead='EXPLORATORY_LEAD_IN'
def count(cohort=None):
    return len({s for (s,p),r in assign.items() if cohort is None or r['ANALYSIS_COHORT']==cohort})

modifications=0
assigned=defaultdict(int)
per_mg=defaultdict(list)
by_arm=defaultdict(list)
matched=defaultdict(list)
complete,incomplete=[],[]
for k,r in assign.items():
    s,p=k
    dose=admin[k]
    rx=float(dose['PRESCRIBED_DOSE_MG'])
    mg=float(dose['ADMINISTERED_DOSE_MG'])
    modifications += rx!=mg
    group=groups[s]
    result=analyze('HIST',s,group,weights[s],rx,mg,profiles[k],p)
    if p!=1:
        continue
    peak,auc=result
    cohort=r['ANALYSIS_COHORT']
    primary=cohort!=lead and mg>0
    tables['window_analysis_set'].append(dict(usubjid=s,assigned_cohort=cohort,
        eligible_cmax=primary and peak>0,eligible_window_auc=primary and bool(auc)))
    if cohort!=lead:
        assigned[group]+=1
    if primary and peak>0:
        (complete if auc else incomplete).append(peak)
    if primary and auc:
        arm=r['ASSIGNED_TREATMENT']
        per_mg[group].append(auc/mg)
        by_arm[arm].append(auc/mg)
        if rx==mg:
            matched[arm].append(auc/mg)

ops=dict(n_assigned_subjects=count(),n_randomized_subjects=count('RANDOMIZED'),
    n_exploratory_subjects=count(lead),n_documented_dose_modifications=modifications,
    n_confirmed_samples_excluded=len(exclusions),n_assigned_treatment_discrepancies=discrepancies,
    n_primary_evaluable_first_period_auc_window=len(complete),
    n_primary_evaluable_first_period_cmax=len(complete)+len(incomplete))
tables['window_exposure_diagnostic'].append(dict(diagnostic='PERIOD1_WINDOW',
    n_with_window=len(complete),n_without_window=len(incomplete),
    cmax_with_window_ng_ml=gm(complete),cmax_without_window_ng_ml=gm(incomplete)))
for arm,v in by_arm.items():
    w=matched[arm]
    tables['dose_match_sensitivity'].append(dict(assigned_treatment=arm,n_observed=len(v),
        n_dose_matched=len(w),observed_gmean_auc_per_mg=gm(v),dose_matched_gmean_auc_per_mg=gm(w),
        dose_match_ratio=ratio(gm(w),gm(v))))
adult=per_mg['ADULT_REF']
ped=[x for g,v in per_mg.items() if g!='ADULT_REF' for x in v]
for g,total in assigned.items():
    v=per_mg[g]
    tables['special_population_exposure'].append(dict(stratum=g,assigned_subjects=total,
        evaluable_subjects=len(v),gmean_auc_window_per_mg=gm(v),ratio_to_reference=ratio(gm(v),gm(adult))))
metrics=dict(n_adult_evaluable=len(adult),n_pediatric_evaluable=len(ped),
    pediatric_to_adult_auc_window_per_mg_ratio=ratio(gm(ped),gm(adult)),
    dose_decision='NO_CLINICAL_TARGET_PRESPECIFIED')

new=defaultdict(list)
actions=rows('pediatric/adjudication')
excluded={r['specimen'] for r in actions if r['action']=='EXCLUDE'}
for r in rows('pediatric/samples'):
    if r['specimen'] not in excluded:
        new[r['subject']].append((float(r['actual_h']),float(r['nominal_h']),
                                   float(r['ng_ml'] or -1),int(r['blq'])))
amount={r['subject']:float(r['actual']) for r in rows('pediatric/administration')}
for r in rows('pediatric/subjects'):
    s=r['subject']
    analyze('NEW',s,r['stratum'],float(r['kg']),float(r['prescribed']),amount[s],new[s])

try:
    source=read('data/pediatric/adult_source.json')
except (FileNotFoundError,json.JSONDecodeError):
    source={}
released=isinstance(source,dict) and source.get('released') is True and all(
    source.get(k)==v for k,v in cfg['expected_source'].items())

def welch(x,y):
    if min(len(x),len(y))<2:
        return None,None
    a,b=variance(x)/len(x),variance(y)/len(y)
    diff=mean(x)-mean(y)
    if a+b==0:
        return exp(diff),exp(diff)
    df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1))
    margin=student.ppf((1+cfg['confidence'])/2,df)*sqrt(a+b)
    return exp(diff-margin),exp(diff+margin)

for study in ['HIST','NEW']:
    members=defaultdict(list)
    for r in tables['ped_subjects']:
        if r['study']==study and r['reason']!='OTHER_ADULT':
            members[r['stratum']].append(r)
    flow={}
    logs={}
    for g,all_rows in members.items():
        usable=[r for r in all_rows if r['usable']]
        logs[g]=[log(r['auc']) for r in usable]
        n=len(usable)
        fraction=n/len(all_rows)
        flow[g]=dict(study=study,stratum=g,assigned=len(all_rows),n=n,coverage=fraction,
            gm_auc=gm(r['auc'] for r in usable),gm_per_mg=gm(r['auc']/r['actual'] for r in usable),
            supported=n>=cfg['min_count'] and fraction>=cfg['min_fraction'])
        tables['ped_flow'].append(flow[g])
    ref=flow.get('ADULT',dict(gm_auc=None,gm_per_mg=None,supported=False))
    for g,row in flow.items():
        if g=='ADULT':
            continue
        value=ratio(row['gm_auc'],ref['gm_auc'])
        lower,upper=welch(logs[g],logs.get('ADULT',[]))
        low=high=None
        if value:
            a,b=cfg['missing_multipliers']
            u,v=1-row['coverage'],1-ref['coverage']
            low,high=value*a**u/b**v,value*b**u/a**v
        tables['ped_contrast'].append(dict(study=study,stratum=g,ratio=value,
            per_mg=ratio(row['gm_per_mg'],ref['gm_per_mg']),lower=lower,upper=upper,
            stress_low=low,stress_high=high))
        target=None
        if study=='HIST' or not released:
            status='NO_DOSSIER'
        elif not ref['supported']:
            status='ADULT_UNSUPPORTED'
        elif not row['supported']:
            status='STRATUM_UNSUPPORTED'
        elif lower is None:
            status='NO_INTERVAL'
        else:
            target=value
            a,b=cfg['matching_limits']
            status='MATCH_SHOWN' if a<=lower and upper<=b else 'MATCH_NOT_SHOWN'
        tables['ped_decision'].append(dict(study=study,stratum=g,status=status,target_ratio=target,
            advice='NO_CLINICAL_RECOMMENDATION'))

solution=dict(task_id=plan['task_id'],metrics=metrics,benchmark_evidence=tables,
    data_exclusion_log=exclusions,operations_review=ops,
    pk_tail_review=dict(findings=findings,sensitivity=dict(n_profiles=len(original),
        observed_tail_auc_gmean_h_ng_ml=gm(original),capped_tail_auc_gmean_h_ng_ml=gm(capped))),
    execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python 3 and SciPy'),
    assumptions_and_deviations=[
        'Historical primary analysis combines eligible pediatric individuals and uses all eligible adult references. Actual dose is the denominator.',
        'For isolated historical oral doses without predose data, assume zero at time zero because there is no carryover. NEW requires recorded anchors.',
        'Leading BLQ enters as zero. Later BLQ is omitted. Unresolved timing and concentration changes remain observed. Only the tail sensitivity caps flagged rises.',
        'NEW specimen decisions apply independently. '+', '.join(r['specimen']+' '+r['action']+' '+r['reason'] for r in actions)+'. Queries retained.',
        'The separate exercise uses adults prescribed 100 mg. Missingness extremes describe stress scenarios, distinct from log-Welch confidence intervals.'],
    regulatory_conclusion='No clinical target was prespecified. Observed historical dose-normalized exposure cannot justify a pediatric dose recommendation. The independent synthetic matching limits concern only relative absolute exposure and have no clinical interpretation.')
for filename,obj in [('solution.json',solution),('script_metrics.json',metrics)]:
    (root/filename).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
