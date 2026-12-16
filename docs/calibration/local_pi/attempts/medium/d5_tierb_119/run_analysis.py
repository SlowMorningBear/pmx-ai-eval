"""Replay the two-period inhibitor comparison on the supplied study export."""
import csv, json
from pathlib import Path
from collections import defaultdict
from math import log, exp, sqrt, expm1, inf
from statistics import mean, geometric_mean
from scipy.stats import t

root = Path(__file__).resolve().parent
plan = json.loads((root/'docs/analysis_plan.json').read_text())
assert plan['dose_comparison']=='DDI'
roles = {plan['test_treatment']:'T', plan['reference_treatment']:'R'}

def rows(name):
    with (root/'data'/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)

def key(r):
    return r['USUBJID'], int(r['PERIOD'])

def integrate(points, stop=inf):
    by_time = defaultdict(list)
    for time,c in points:
        by_time[time].append(c)
    data = sorted((time,mean(cs)) for time,cs in by_time.items())
    if len(data)<2 or (stop!=inf and data[-1][0]<stop):
        return None
    area = 0.
    for (a,x),(b,y) in zip(data,data[1:]):
        if a>=stop:
            break
        dt = min(stop,b)-a
        if x>y>0:
            k = log(y/x)/(b-a)
            area += x*expm1(k*dt)/k
        else:
            area += dt*(x+(y-x)*dt/(b-a)/2)
    return area

findings, tails = [], []
def screen(s,p,post):
    def flag(i,j,signal,reason):
        findings.append(dict(usubjid=s,period=p,earlier_nominal_h=i[1],later_nominal_h=j[1],
            signal=signal,action='RETAIN_AND_REVIEW',rationale=reason+' Cause unresolved.'))
    nominal = sorted(post,key=lambda q:(q[1],q[0]))
    for i,j in zip(nominal,nominal[1:]):
        if j[1]>i[1] and j[0]<i[0]:
            flag(i,j,'SAMPLE_ORDER_INVERSION',f'Recorded times reverse from {i[0]} to {j[0]} h.')
    peak = max(post,key=lambda q:q[2])
    capped = {}
    for idx,(i,j) in enumerate(zip(post,post[1:]),1):
        if (j[0]>i[0]>peak[0] and j[2]>=1.5*i[2] and
            j[2]-i[2]>=max(plan['lloq_ng_ml'],0.02*peak[2])):
            flag(i,j,'POST_PEAK_RISE',f'After peak, concentration rose from {i[2]} to {j[2]} ng/mL.')
            capped[idx] = i[2]
    if capped:
        tails.append([integrate([(a,changes.get(idx,c)) for idx,(a,n,c) in enumerate(post)
                                if a>=peak[0]]) for changes in ({},capped)])

assign = {key(r):r for r in rows('assignment')}
admin = list(rows('administration'))
ledger = {key(r):r for r in admin}
assert len(ledger)==len(admin) and ledger.keys()==assign.keys()
exclusions = {(*key(r),float(r['NOMTIME'])):r for r in rows('sample_adjudication')
              if r['DECISION'].startswith('EXCLUDE')}
samples = defaultdict(list)
logbook = []
mismatch = 0
for r in rows(Path(plan['primary_data']).stem):
    if r['EVID']!='0':
        continue
    k = key(r)
    mismatch += r['TRT']!=assign[k]['ASSIGNED_TREATMENT']
    n = float(r['NOMTIME'])
    issue = exclusions.get((*k,n))
    if issue:
        logbook.append(dict(usubjid=k[0],period=k[1],nominal_h=n,action_taken='EXCLUDE_SAMPLE',
                            defect_type=issue['REASON'],rationale=issue['SOURCE']+' '+issue['REASON']))
    else:
        samples[k].append(r)

population, window, exposure = [], [], {}
for s in sorted({k[0] for k in assign}):
    cohort = assign[s,1]['ANALYSIS_COHORT']
    seq = assign[s,1]['SEQUENCE']
    subj = dict(usubjid=s,sequence=seq,cohort=cohort)
    for p in (1,2):
        k = s,p
        trt = assign[k]['ASSIGNED_TREATMENT']
        role = roles.get(trt)
        dose = float(ledger[k]['ADMINISTERED_DOSE_MG'])
        rx = float(ledger[k]['PRESCRIBED_DOSE_MG'])
        pred = peak = last = fixed = None
        if samples[k]:
            q = sorted((float(r['TIME']),float(r['NOMTIME']),float(r['DV'])) for r in samples[k]
                       if r['MDV']=='0' and r['BLOQ']=='0')
            post = [v for v in q if min(v)>0]
            if post:
                screen(s,p,post)
                peak = max(v[2] for v in post)
            points = [(a,c) for a,n,c in q]
            points += [(float(r['TIME']),0.) for r in samples[k] if r['BLOQ']=='1'
                       and post and float(r['TIME'])<post[0][0]]
            anchors = [c for a,c in points if a==0]
            if anchors:
                pred = mean(anchors)
                last = integrate(points)
                fixed = integrate(points,plan['exposure_window_h'])
            exposure[k] = dict(usubjid=s,period=p,assigned_treatment=trt,treatment_role=role,
                administered_dose_mg=dose,prescribed_dose_mg=rx,predose_ng_ml=pred,
                auclast_h_ng_ml=last,auc_window_h_ng_ml=fixed,cmax_ng_ml=peak)
        base = cohort=='RANDOMIZED' and dose>0
        if p==1:
            window.append(dict(usubjid=s,assigned_cohort=cohort,eligible_cmax=base and bool(peak),
                               eligible_window_auc=base and bool(fixed)))
        subj[f'period_{p}_has_profile'] = bool(samples[k])
        subj[f'period_{p}_eligible'] = (base and dose==rx and role==seq[p-1] and pred is not None
                                       and all((x or 0)>0 for x in [peak,last,fixed]))
    subj['included_in_primary_pairs'] = subj['period_1_eligible'] and subj['period_2_eligible']
    population.append(subj)

ops = dict(n_assigned_subjects=len(population),
    n_randomized_subjects=sum(r['cohort']=='RANDOMIZED' for r in population),
    n_exploratory_subjects=sum(r['cohort']=='EXPLORATORY_LEAD_IN' for r in population),
    n_documented_dose_modifications=sum(float(r['PRESCRIBED_DOSE_MG'])!=float(r['ADMINISTERED_DOSE_MG']) for r in admin),
    n_confirmed_samples_excluded=len(logbook),n_assigned_treatment_discrepancies=mismatch,
    n_primary_evaluable_first_period_auc_window=sum(r['eligible_window_auc'] for r in window),
    n_primary_evaluable_first_period_cmax=sum(r['eligible_cmax'] for r in window))

models, summaries, audits = [], [], []
metrics = {}
for endpoint,field,prefix in [('AUCLAST','auclast_h_ng_ml','auc'),('CMAX','cmax_ng_ml','cmax')]:
    counts, means, ss = [], [], []
    for seq in ['RT','TR']:
        group = [r for r in population if r['sequence']==seq and r['cohort']=='RANDOMIZED']
        diffs = []
        for row in group:
            if row['included_in_primary_pairs']:
                s = row['usubjid']
                diffs.append(log(exposure[s,seq.index('T')+1][field])-log(exposure[s,seq.index('R')+1][field]))
        counts.append(len(diffs))
        means.append(mean(diffs) if diffs else None)
        ss.append(sum((v-means[-1])**2 for v in diffs) if diffs else None)
        summaries.append(dict(scenario='OBSERVED',endpoint=endpoint,sequence=seq,n_randomized=len(group),
            n_finite_pairs=counts[-1],mean_log_test_reference=means[-1],centered_sum_squares=ss[-1]))
    n = sum(counts)
    df = variance = effect = se = ratio = lo = hi = period = cv = None
    decision = 'INSUFFICIENT_PAIRED_EVIDENCE'
    if min(counts)>=2:
        decision = 'EXPOSURE_RATIOS_ONLY'
        df = n-2
        variance = sum(ss)/df
        effect = mean(means)
        se = sqrt(variance*sum(1/v for v in counts))/2
        half = t.ppf(.95,df)*se
        ratio,lo,hi = exp(effect),exp(effect-half),exp(effect+half)
        period = exp((means[0]-means[1])/2)
        cv = sqrt(expm1(variance/2))
    est = dict(gmr=ratio,ci90_lower=lo,ci90_upper=hi)
    metrics.update({prefix+'_'+name:value for name,value in est.items()})
    metrics.update(n_primary_pairs=n,decision=decision)
    models.append(dict(endpoint=endpoint,n_rt=counts[0],n_tr=counts[1],residual_df=df,
        period2_vs_period1_ratio=period,within_subject_cv=cv,**est))
    audits.append(dict(scenario='OBSERVED',endpoint=endpoint,n_finite_pairs=n,residual_df=df,
        pooled_log_contrast_variance=variance,log_treatment_effect=effect,log_treatment_se=se,decision=decision,**est))

def tail_mean(i):
    return geometric_mean(r[i] for r in tails) if tails else None

result = dict(task_id=plan['task_id'],metrics=metrics,operations_review=ops,data_exclusion_log=logbook,
    pk_tail_review=dict(findings=findings,sensitivity=dict(n_profiles=len(tails),
        observed_tail_auc_gmean_h_ng_ml=tail_mean(0),capped_tail_auc_gmean_h_ng_ml=tail_mean(1))),
    benchmark_evidence=dict(window_analysis_set=window,population=population,subject_exposure=list(exposure.values()),
        crossover_model=models,crossover_sequence_summary=summaries,crossover_interval_audit=audits),
    execution_metadata=dict(script_path=Path(__file__).name,seed=plan['seed'],software_stack='Python 3 and SciPy'),
    assumptions_and_deviations=[
        'Used the assigned sequence and administered dose from the ledgers. Separate IV occasions assume no carryover.',
        'Retained unresolved observations at recorded times. Used observed zero-time anchors and omitted terminal BLQ from integration.',
        'Required coverage through 24 hours in both periods. AUClast ends at the last quantified sample.'],
    regulatory_conclusion=f"Among {n} eligible pairs, the inhibitor/alone ratios were {metrics['auc_gmr']:.3f} for AUClast and {metrics['cmax_gmr']:.3f} for Cmax. The DDI plan specifies exposure estimation only, without an equivalence threshold.")
for name,obj in [('solution',result),('script_metrics',metrics)]:
    (root/(name+'.json')).write_text(json.dumps(obj,allow_nan=False,indent=2)+'\n')
