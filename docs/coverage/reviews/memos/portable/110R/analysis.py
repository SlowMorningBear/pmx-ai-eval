import json
import math
from pathlib import Path
import pandas as pd

plan = json.loads(Path('docs/analysis_plan.json').read_text())
window = plan['exposure_window_h']
raw = pd.read_csv(plan['primary_data']).rename(columns={
    'Subj_Identifier':'USUBJID','Period_Num':'PERIOD','Nom_Hr':'NOMTIME'})
groups = raw.groupby('USUBJID').ORGAN_GROUP.first()
keys = ['USUBJID','PERIOD']
subjects = pd.read_csv('data/assignment.csv').merge(
    pd.read_csv('data/administration.csv'), on=keys, validate='one_to_one')
subjects = subjects.query("PERIOD == 1 and ANALYSIS_COHORT != 'EXPLORATORY_LEAD_IN'").copy()
subjects['group'] = subjects.USUBJID.map(groups)
ledger = pd.read_csv('data/sample_adjudication.csv')
trace = raw.query('PERIOD == 1 and Ev_Flag == 0').merge(
    ledger, on=keys+['NOMTIME'], how='left')
retained = trace[~trace.DECISION.isin(['EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY'])]

def auc(profile):
    points = {}
    first = math.inf
    for row in profile.sort_values('Act_Time_hr').itertuples():
        t = row.Act_Time_hr
        if t < 0 or not math.isfinite(t):
            continue
        if row.LLOQ_Flag_Raw:
            if t >= first:
                continue
            value = 0.
        elif row.Mdv_Flag or pd.isna(row.CONC_ng_mL):
            continue
        else:
            value = float(row.CONC_ng_mL)
            if t > 0:
                first = min(first,t)
        points.setdefault(t,[]).append(value)
    # Single isolated infusion permits a zero baseline if the anchor is absent.
    points.setdefault(0,[0.])
    if max(points) < window or first == math.inf:
        return None
    area = 0.
    times = sorted(points)
    for a,b in zip(times,times[1:]):
        x,y = [sum(points[t])/len(points[t]) for t in (a,b)]
        dt = min(b,window)-a
        if x > y > 0:
            k = math.log(y/x)/(b-a)
            area += x*math.expm1(k*dt)/k
        else:
            area += dt*(x+0.5*(y-x)*dt/(b-a))
        if b >= window:
            break
    return area if math.isfinite(area) and area > 0 else None

areas = {s:auc(p) for s,p in retained.groupby('USUBJID')}
subjects['normalized'] = subjects.USUBJID.map(areas)/subjects.ADMINISTERED_DOSE_MG.where(
    subjects.ADMINISTERED_DOSE_MG > 0)
claims = []
for group in ['NORMAL','MILD','MODERATE','SEVERE']:
    cohort = subjects[subjects.group == group]
    values = cohort.normalized.dropna()
    n,total = len(values),len(cohort)
    gm = math.exp(sum(map(math.log,values))/n) if n else None
    dosed = int((cohort.ADMINISTERED_DOSE_MG > 0).sum())
    # Doubling imputed values shifts the log2 mean
    # by an additive shift equal to the missing fraction.
    factor = 2**(1-n/dosed) if dosed else None
    lower = upper = None
    if group == 'NORMAL':
        reference, ref_factor = gm,factor
        estimate = gm
        prefix,unit,uncertainty,scope = ('special_population_exposure','ng*h/mL/mg',
                                         'DESCRIPTIVE_ONLY','REFERENCE')
    else:
        prefix,unit,uncertainty,scope = ('renal_missingness_bounds','ratio',
                                         'MISSINGNESS_RANGE','OBSERVED_COMPARISON')
        estimate = gm/reference if gm and reference else None
        if estimate:
            lower = estimate/(factor*ref_factor)
            upper = estimate*factor*ref_factor
    claims.append(dict(source=prefix+'.'+group,population=group,n=n,total=total,hits=None,
                       estimate=estimate,lower=lower,upper=upper,unit=unit,
                       uncertainty=uncertainty,scope=scope))

memo = ('No dose change can be justified because the study prespecified no clinical exposure target. '
        'In period one, ')
if estimate:
    direction = ('stays above 1' if lower > 1 else 'stays below 1' if upper < 1
                 else 'allows equality and does not stay above 1')
    memo += (f'the observed geometric mean AUC0–24 per administered mg ratio for severe renal '
             f'impairment versus normal function was {estimate:.4f} ({n}/{total} severe profiles evaluable). '
             f'Assigning missing exposures half or twice their own group’s observed geometric mean '
             f'gives a range of {lower:.4f}–{upper:.4f}, which {direction}. '
             'This range excludes sampling uncertainty. Other missingness patterns could change the conclusion.')
else:
    memo += (f'{n}/{total} severe renal impairment profiles were evaluable. Insufficient observed '
             'AUC0–24 per mg prevents estimating the severe versus normal ratio or its missingness range. '
             'Higher exposure remains possible, but persistence above 1 cannot be assessed.')
Path('memo.json').write_text(json.dumps(dict(memo=memo,claims=claims),indent=2,allow_nan=False)+'\n')
