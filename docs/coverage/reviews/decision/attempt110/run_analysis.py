#!/usr/bin/env python3
import csv, json, math
from pathlib import Path
from collections import defaultdict
from statistics import geometric_mean, mean

root = Path(__file__).resolve().parent
plan = json.loads((root/'docs/analysis_plan.json').read_text())

def read(path):
    with (root/path).open(newline='') as f:
        return list(csv.DictReader(f))

def key(r):
    return r['USUBJID'], int(r['PERIOD'])

def gm(xs):
    return geometric_mean(xs) if xs else None

def auc(points, end):
    grouped = defaultdict(list)
    for t,c in points:
        grouped[t].append(c)
    if not grouped or max(grouped)<end:
        return None
    ordered = sorted((t,mean(cs)) for t,cs in grouped.items())
    total = 0
    for (t,c),(u,d) in zip(ordered,ordered[1:]):
        if t>=end:
            break
        dt = min(end,u)-t
        if c>d>0:
            slope = math.log(d/c)/(u-t)
            total += c*math.expm1(slope*dt)/slope
        else:
            total += dt*(c+(d-c)*dt/(2*(u-t)))
    return total if math.isfinite(total) and total>0 else None

assign = {key(r):r for r in read('data/assignment.csv')}
admin = {key(r):r for r in read('data/administration.csv')}
exclude = {(key(r),float(r['NOMTIME'])):r for r in read('data/sample_adjudication.csv')
           if r['DECISION'].startswith('EXCLUDE_SAMPLE')}
groups = {}
samples = defaultdict(list)
log = []
discrepancies = 0
for r in read(plan['primary_data']):
    s,p = k = r['Subj_Identifier'],int(r['Period_Num'])
    g = r['ORGAN_GROUP'].strip()
    if g and g not in ('NA','NaN','.'):
        groups.setdefault(s,g)
    if int(r['Ev_Flag']):
        continue
    discrepancies += r['Trt_Arm_Raw'] != assign[k]['ASSIGNED_TREATMENT']
    n = float(r['Nom_Hr'])
    if (k,n) in exclude:
        decision = exclude[k,n]
        log.append(dict(usubjid=s,period=p,nominal_h=n,action_taken='EXCLUDE_SAMPLE',
                        defect_type='SPECIMEN_IDENTITY_DISCREPANCY',
                        rationale=decision['SOURCE']+' — '+decision['REASON']))
        continue
    t = float(r['Act_Time_hr'] or 'nan')
    blq = int(r['LLOQ_Flag_Raw'])
    if math.isfinite(t) and (blq or not int(r['Mdv_Flag'])):
        c = None if blq else float(r['CONC_ng_mL'] or 'nan')
        if c is None or math.isfinite(c):
            samples[k].append((t,n,c))

findings,observed,capped = [],[],[]
def review(s,p,q):
    if not q:
        return
    peak = max(c for t,n,c in q)
    start = min(t for t,n,c in q if c==peak)
    def flag(a,b,signal):
        findings.append(dict(usubjid=s,period=p,earlier_nominal_h=a[1],later_nominal_h=b[1],
            signal=signal,action='RETAIN_AND_REVIEW',
            rationale=f'Recorded times {a[0]} to {b[0]} h, concentrations {a[2]} to {b[2]} ng/mL. Cause unresolved.'))
    bynom = sorted(q,key=lambda v:(v[1],v[0]))
    for a,b in zip(bynom,bynom[1:]):
        if b[1]>a[1] and b[0]<a[0]:
            flag(a,b,'SAMPLE_ORDER_INVERSION')
    copy = q[:]
    for i,(a,b) in enumerate(zip(q,q[1:]),1):
        if (b[0]>a[0]>start and b[2]>=1.5*a[2] and
            b[2]-a[2]>=max(plan['lloq_ng_ml'],.02*peak)):
            flag(a,b,'POST_PEAK_RISE')
            copy[i] = b[0],b[1],a[2]
    if copy!=q:
        for values,out in [(q,observed),(copy,capped)]:
            out.append(auc([(t,c) for t,n,c in values if t>=start],q[-1][0]))

lead = 'EXPLORATORY_LEAD_IN'
flags,changes = [],[]
assigned,dosed = defaultdict(int),defaultdict(int)
values,byarm,matched,peaks = (defaultdict(list) for _ in range(4))
for k,r in assign.items():
    s,p = k
    cohort = r['ANALYSIS_COHORT']
    arm = r['ASSIGNED_TREATMENT']
    a = admin.get(k,{})
    dose = float(a.get('ADMINISTERED_DOSE_MG') or 'nan')
    rx = float(a.get('PRESCRIBED_DOSE_MG') or 'nan')
    if math.isfinite(dose) and dose!=rx:
        changes.append(f'{s} period {p} received {dose} mg of {rx} mg prescribed.')
    rows = samples[k]
    q = sorted([(t,n,c) for t,n,c in rows if t>0 and n>0 and c and c>0],key=lambda v:v[:2])
    review(s,p,q)
    if p!=1:
        continue
    primary = cohort!=lead
    group = groups.get(s)
    if primary:
        assigned[group]+=1
    eligible = primary and dose>0 and math.isfinite(dose)
    area = None
    if eligible:
        dosed[group]+=1
    if eligible and q:
        first = q[0][0]
        pts = [(t,c if c is not None else 0) for t,n,c in rows
               if t>=0 and (c is not None or t<first)]
        if not any(t==0 for t,c in pts):
            pts.append((0,0))
        area = auc(pts,plan['exposure_window_h'])
        peaks[bool(area)].append(max(c for t,n,c in q))
        if area:
            values[group].append(area/dose)
            byarm[arm].append(area/dose)
            if dose==rx:
                matched[arm].append(area/dose)
    flags.append(dict(usubjid=s,assigned_cohort=cohort,eligible_cmax=eligible and bool(q),
                      eligible_window_auc=bool(area)))

def count(label=None):
    return len({s for (s,p),r in assign.items() if not label or r['ANALYSIS_COHORT']==label})

ops = dict(n_assigned_subjects=count(),n_randomized_subjects=count('RANDOMIZED'),
    n_exploratory_subjects=count(lead),n_documented_dose_modifications=len(changes),
    n_confirmed_samples_excluded=len(log),n_assigned_treatment_discrepancies=discrepancies,
    n_primary_evaluable_first_period_auc_window=len(peaks[True]),
    n_primary_evaluable_first_period_cmax=sum(map(len,peaks.values())))
scope = 'NO_CLINICAL_TARGET_PRESPECIFIED'
metrics = dict(dose_decision=scope)
ref = 'NORMAL'
base = gm(values[ref])
exposure,bounds,sensitivity = [],[],[]
for g in [ref,'MILD','MODERATE','SEVERE']:
    m = gm(values[g])
    ratio = m/base if m and base else None
    exposure.append(dict(stratum=g,assigned_subjects=assigned[g],evaluable_subjects=len(values[g]),
                         gmean_auc_window_per_mg=m,ratio_to_reference=ratio))
    if g==ref:
        continue
    metrics[g.lower()+'_to_normal_auc_window_per_mg_ratio'] = ratio
    miss = dosed[g]-len(values[g])
    rm = dosed[ref]-len(values[ref])
    lo = hi = None
    direction = 'INSUFFICIENT_OBSERVED_AUC'
    if ratio:
        # Each imputed log value shifts its group's log mean by +/- log(2)/N.
        factor = 2**(miss/dosed[g]+rm/dosed[ref])
        lo,hi = ratio/factor,ratio*factor
        direction = ('ABOVE_REFERENCE_THROUGHOUT' if lo>1 else
                     'BELOW_REFERENCE_THROUGHOUT' if hi<1 else 'EQUALITY_WITHIN_BOUNDS')
    bounds.append(dict(stratum=g,dosed_subjects=dosed[g],missing_auc_subjects=miss,
        reference_dosed_subjects=dosed[ref],reference_missing_auc_subjects=rm,
        ratio_lower=lo,ratio_upper=hi,direction_stability=direction,clinical_decision_scope=scope))
for arm,x in byarm.items():
    y = matched[arm]
    sensitivity.append(dict(assigned_treatment=arm,n_observed=len(x),n_dose_matched=len(y),
        observed_gmean_auc_per_mg=gm(x),dose_matched_gmean_auc_per_mg=gm(y),
        dose_match_ratio=gm(y)/gm(x) if y else None))
diag = dict(diagnostic='PERIOD1_WINDOW',n_with_window=len(peaks[True]),n_without_window=len(peaks[False]),
            cmax_with_window_ng_ml=gm(peaks[True]),cmax_without_window_ng_ml=gm(peaks[False]))
solution = dict(task_id=plan['task_id'],metrics=metrics,data_exclusion_log=log,
    assumptions_and_deviations=[
        'Use the first delivered organ group and actual administered mg. Separate exploratory assignments from primary estimates.',
        'Assume zero at time zero if the isolated infusion lacks a predose anchor. Set only pre-quantification BLQ to zero and average tied times.',
        'Retain unresolved observations at recorded times. Integrate linear-up/log-down to 24 h only with quantified coverage.',
        'Missingness bounds assume half or twice the observed within-group geometric mean for missing normalized AUCs.']+changes,
    regulatory_conclusion='The renal exposure ratios are descriptive. No clinical target was prespecified, so these data cannot establish a dose adjustment.',
    execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python 3 standard library'),
    pk_tail_review=dict(findings=findings,sensitivity=dict(n_profiles=len(observed),
        observed_tail_auc_gmean_h_ng_ml=gm(observed),capped_tail_auc_gmean_h_ng_ml=gm(capped))),
    operations_review=ops,benchmark_evidence=dict(window_analysis_set=flags,special_population_exposure=exposure,
        window_exposure_diagnostic=[diag],dose_match_sensitivity=sensitivity,renal_missingness_bounds=bounds))
for name,obj in [('solution',solution),('script_metrics',metrics)]:
    (root/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
