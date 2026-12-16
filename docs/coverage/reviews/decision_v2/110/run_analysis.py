from pathlib import Path
import csv,json,math,platform
from collections import defaultdict,Counter
from statistics import mean,geometric_mean
root=Path(__file__).resolve().parent
plan=json.loads((root/'docs/analysis_plan.json').read_text())
sections=json.loads((root/'docs/evaluation_contract.json').read_text())['sections']
tables={k:[] for k in sections}
def emit(key,*values):
    fields=sections[key]['properties']
    assert len(fields)==len(values)
    tables[key].append(dict(zip(fields,values)))
def gm(x):
    return geometric_mean(x) if x else None
def read(name):
    with (root/'data'/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)
def ledger(name):
    return {(r['USUBJID'],int(r['PERIOD'])):r for r in read(name)}
def auc(points,end):
    bins=defaultdict(list)
    for t,c in points:
        bins[t].append(c)
    pts=sorted((t,mean(v)) for t,v in bins.items())
    if not pts or pts[-1][0]<end:return None
    area=0
    for (t,c),(u,d) in zip(pts,pts[1:]):
        dt=min(end,u)-t
        if dt<=0:break
        if c>d>0:
            slope=math.log(d/c)/(u-t)
            area+=c*math.expm1(slope*dt)/slope
        else:
            area+=dt*(c+(d-c)*dt/(2*(u-t)))
    return area if area>0 and math.isfinite(area) else None

assign=ledger('assignment')
admin=ledger('administration')
excluded={(r['USUBJID'],int(r['PERIOD']),float(r['NOMTIME'])):r for r in read('sample_adjudication') if r['DECISION']=='EXCLUDE_SAMPLE'}
groups={}
profiles=defaultdict(list)
log=[]
discrepancies=0
for r in read('raw_edc_extract'):
    s,p=r['Subj_Identifier'],int(r['Period_Num'])
    if p==1 and r['ORGAN_GROUP'] not in ('','NA'):groups.setdefault(s,r['ORGAN_GROUP'])
    if int(r['Ev_Flag']):continue
    discrepancies+=r['Trt_Arm_Raw']!=assign[s,p]['ASSIGNED_TREATMENT']
    n,t=float(r['Nom_Hr']),float(r['Act_Time_hr'])
    if (s,p,n) in excluded:
        log.append(dict(usubjid=s,period=p,nominal_h=n,defect_type='SPECIMEN_IDENTITY_DISCREPANCY',action_taken='EXCLUDE_SAMPLE',rationale=excluded[s,p,n]['REASON']))
        continue
    blq=int(r['LLOQ_Flag_Raw'])
    if blq or not int(r['Mdv_Flag']):
        profiles[s,p].append((t,n,None if blq else float(r['CONC_ng_mL'])))

findings=[]
obs_tail=[]
cap_tail=[]
assigned=Counter()
dosed=Counter()
values=defaultdict(list)
peaks=defaultdict(list)
treat=defaultdict(list)
matched=defaultdict(list)
mods=0
for (s,p),a in assign.items():
    d=admin[s,p]
    dose=float(d['ADMINISTERED_DOSE_MG'])
    match=dose==float(d['PRESCRIBED_DOSE_MG'])
    mods+=not match
    rows=profiles[s,p]
    q=sorted([(t,n,c) for t,n,c in rows if t>0 and n>0 and c and c>0],key=lambda x:x[:2])
    peak=max((x[2] for x in q),default=0)
    tp=next((t for t,n,c in q if c==peak),None)
    caps={}
    nominal=sorted(q,key=lambda x:(x[1],x[0]))
    for series in (nominal,q):
        for i,((t,n,c),(u,m,b)) in enumerate(zip(series,series[1:]),1):
            if series is nominal and m>n and u<t:
                signal='SAMPLE_ORDER_INVERSION'
                reason=f'Recorded elapsed time falls from {t} to {u} h in nominal order.'
            elif series is q and u>t>tp and b>=1.5*c and b-c>=max(plan['lloq_ng_ml'],.02*peak):
                signal='POST_PEAK_RISE'
                reason=f'After peak at {tp} h, concentration rises from {c} to {b} ng/mL.'
                caps[i]=c
            else:continue
            findings.append(dict(usubjid=s,period=p,earlier_nominal_h=n,later_nominal_h=m,signal=signal,action='RETAIN_AND_REVIEW',rationale=reason))
    if caps:
        for out,changes in [(obs_tail,{}),(cap_tail,caps)]:
            out.append(auc([(t,changes.get(i,c)) for i,(t,n,c) in enumerate(q) if t>=tp],q[-1][0]))
    if p!=1:continue
    cohort=a['ANALYSIS_COHORT']
    g=groups.get(s)
    primary=cohort!='EXPLORATORY_LEAD_IN'
    if primary:assigned[g]+=1
    eligible=primary and dose>0
    if eligible:dosed[g]+=1
    area=None
    if eligible and peak:
        points=[(t,c or 0) for t,n,c in rows if t>=0 and (c is not None or t<q[0][0])]
        if not any(t==0 for t,c in points):points.append((0,0))
        area=auc(points,plan['exposure_window_h'])
        peaks[bool(area)].append(peak)
        if area:
            tr=a['ASSIGNED_TREATMENT']
            values[g].append(area/dose)
            treat[tr].append(area/dose)
            if match:matched[tr].append(area/dose)
    emit('window_analysis_set',s,cohort,eligible and peak>0,bool(area))
emit('window_exposure_diagnostic','PERIOD1_WINDOW',len(peaks[True]),len(peaks[False]),gm(peaks[True]),gm(peaks[False]))
for tr,v in treat.items():
    m=matched[tr]
    emit('dose_match_sensitivity',tr,len(v),len(m),gm(v),gm(m),gm(m)/gm(v) if m else None)
scope='NO_CLINICAL_TARGET_PRESPECIFIED'
metrics=dict(dose_decision=scope)
ref='NORMAL'
nr=len(values[ref])
dr=dosed[ref]
for g in ('NORMAL','MILD','MODERATE','SEVERE'):
    n=len(values[g])
    total=dosed[g]
    ratio=gm(values[g])/gm(values[ref]) if n and nr else None
    emit('special_population_exposure',g,assigned[g],n,gm(values[g]),ratio)
    if g==ref:continue
    metrics[g.lower()+'_to_normal_auc_window_per_mg_ratio']=ratio
    source='renal_missingness_bounds.'+g
    low=high=factor=None
    direction='INSUFFICIENT_OBSERVED_AUC'
    if ratio:
        # Each missing fraction scales the corresponding log-mean shift.
        power=(total-n)/total+(dr-nr)/dr
        low,high=ratio/2**power,ratio*2**power
        factor=math.exp(abs(math.log(ratio))/power) if power else (1 if ratio==1 else None)
        direction='ABOVE_REFERENCE_THROUGHOUT' if low>1 else 'BELOW_REFERENCE_THROUGHOUT' if high<1 else 'EQUALITY_WITHIN_BOUNDS'
    emit('renal_missingness_bounds',g,total,total-n,dr,dr-nr,low,high,direction,scope)
    emit('decision_claims',source,g,'ratio','MISSINGNESS_RANGE',n,total,nr,dr,ratio,low,high,factor)
emit('decision_scope',source,direction,'OBSERVED_ONLY','NO_CLINICAL_TARGET')
status={'ABOVE_REFERENCE_THROUGHOUT':'stays above one','BELOW_REFERENCE_THROUGHOUT':'stays below one','EQUALITY_WITHIN_BOUNDS':'includes one'}
threshold=f'Equality first becomes possible at factor {factor:.6g}.' if factor else 'Missingness cannot produce equality.'
memo=(f'Among period-one nonexploratory IV recipients, severe CKD ({n}/{total} evaluable) versus normal renal function ({nr}/{dr}) yielded an observed geometric mean AUC0–24 per administered mg ratio of {ratio:.5g} (renal_missingness_bounds.SEVERE). '
      f'Allowing missing exposures in both groups to range from half to twice their own observed geometric mean gives a conditional range of {low:.5g}–{high:.5g} that {status[direction]}. {threshold} '
      'These bounds omit sampling uncertainty. Differences in body weight could contribute to the observed contrast, precluding causal attribution. The plan specifies no clinical exposure target, so these single-dose data do not justify a dose change.')
def count(label=None):
    return len({s for (s,p),a in assign.items() if not label or a['ANALYSIS_COHORT']==label})
operations=dict(n_assigned_subjects=count(),n_randomized_subjects=count('RANDOMIZED'),n_exploratory_subjects=count('EXPLORATORY_LEAD_IN'),n_documented_dose_modifications=mods,n_confirmed_samples_excluded=len(log),n_assigned_treatment_discrepancies=discrepancies,n_primary_evaluable_first_period_auc_window=len(peaks[True]),n_primary_evaluable_first_period_cmax=sum(map(len,peaks.values())))
tail=dict(findings=findings,sensitivity=dict(n_profiles=len(obs_tail),observed_tail_auc_gmean_h_ng_ml=gm(obs_tail),capped_tail_auc_gmean_h_ng_ml=gm(cap_tail)))
result=dict(task_id=plan['task_id'],metrics=metrics,data_exclusion_log=log,assumptions_and_deviations=['An absent predose defaults to zero because the infusion is isolated without carryover.','Unresolved timing and concentration signals remain unchanged in primary profiles.'],regulatory_conclusion=memo,execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python '+platform.python_version()+' standard library'),operations_review=operations,pk_tail_review=tail,benchmark_evidence=tables)
for name,obj in [('solution',result),('script_metrics',metrics)]:
    (root/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
print(memo,operations)
