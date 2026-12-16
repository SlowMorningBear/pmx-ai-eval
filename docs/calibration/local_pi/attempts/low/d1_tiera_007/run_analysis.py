import json
from pathlib import Path
import numpy as np
import pandas as pd
from math import log
from statistics import geometric_mean

root = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(root/'data'/f'{name}.csv')

plan = json.loads((root/'docs/analysis_plan.json').read_text())
window = plan['exposure_window_h']
keys = ['USUBJID','PERIOD']
ledger = read('assignment').merge(read('administration'),on=keys,validate='1:1')
obs = read('pkpd_clean').query('EVID==0').merge(ledger[keys+['ASSIGNED_TREATMENT']],on=keys,validate='m:1')
assert read('sample_adjudication').empty
explore = ledger.ANALYSIS_COHORT=='EXPLORATORY_LEAD_IN'
ops = dict(n_assigned_subjects=ledger.USUBJID.nunique(),
           n_randomized_subjects=ledger[ledger.ANALYSIS_COHORT=='RANDOMIZED'].USUBJID.nunique(),
           n_exploratory_subjects=ledger[explore].USUBJID.nunique(),
           n_documented_dose_modifications=int((ledger.PRESCRIBED_DOSE_MG!=ledger.ADMINISTERED_DOSE_MG).sum()),
           n_confirmed_samples_excluded=0,
           n_assigned_treatment_discrepancies=int((obs.TRT!=obs.ASSIGNED_TREATMENT).sum()))

def auc(profile):
    area = 0.
    for (t,a),(u,b) in zip(profile.items(),list(profile.items())[1:]):
        mean = (a-b)/log(a/b) if a>b>0 else (a+b)/2
        area += (u-t)*mean
    return area

def reliable(q, last):
    tail = q[q.index>q.idxmax()].tail(3)
    if len(tail)<3:
        return False
    x,y = tail.index.to_numpy(), np.log(tail.values)
    slope = np.polyfit(x,y,1)[0]
    if slope>=0 or np.corrcoef(x,y)[0,1]**2<0.8:
        return False
    extra = -tail.iloc[-1]/slope
    return bool(extra/(last+extra)<=0.2)

rows, areas, windows, covered, missing = [],[],[],[],[]
count = 0
for r in ledger.query('PERIOD==1').itertuples():
    p = obs[(obs.PERIOD==1)&(obs.USUBJID==r.USUBJID)]
    # Complete observed profiles have exact window samples and predose anchors.
    assert p.MDV.eq(0).all() and p.BLOQ.eq(0).all() and p.DV.notna().all()
    c = p.groupby('TIME').DV.mean()
    assert c.index.min()==0 and c.iloc[0]==0 and window in c.index
    q = c[(c.index>0)&(c>0)]
    peak = p.loc[p.TIME>0,'DV'].max()
    last = auc(c.loc[:q.index.max()])
    fixed = auc(c.loc[:window])
    primary = r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN' and r.ADMINISTERED_DOSE_MG>0
    eligible = bool(primary and peak>0)
    valid = bool(primary and q.index.max()>=window and fixed>0)
    rows.append(dict(usubjid=r.USUBJID,assigned_cohort=r.ANALYSIS_COHORT,
                     eligible_cmax=eligible,eligible_window_auc=valid))
    if eligible:
        (covered if valid else missing).append(peak)
        count += reliable(q,last)
    if primary and last>0:
        areas.append(last)
    if valid:
        windows.append(fixed)

def gm(values):
    return geometric_mean(values) if values else None

ops.update(n_primary_evaluable_first_period_auc_window=len(windows),
           n_primary_evaluable_first_period_cmax=len(covered)+len(missing))
diagnostic = dict(diagnostic='PERIOD1_WINDOW',n_with_window=len(covered),n_without_window=len(missing),
                  cmax_with_window_ng_ml=gm(covered),cmax_without_window_ng_ml=gm(missing))
metrics = dict(gmean_cmax_ng_ml=gm(covered+missing),gmean_auclast_h_ng_ml=gm(areas),
               gmean_auc_window_h_ng_ml=gm(windows),n_reliable_aucinf=count)
solution = dict(task_id=plan['task_id'],metrics=metrics,operations_review=ops,data_exclusion_log=[],
    assumptions_and_deviations=['Period 1 was summarized across assigned treatments without paired-period restrictions.',
    'Recorded zero predose values anchored integration. All observations including late rises were retained.',
    'Extrapolation used observed last concentration divided by the terminal rate constant.'],
    regulatory_conclusion=f'All {len(windows)} profiles supported observed 24-hour exposure. Only {count} met terminal reliability criteria. Pooled first-period results cannot establish a DDI effect.',
    execution_metadata=dict(script_path='run_analysis.py',seed=plan['seed'],software_stack='Python, pandas, NumPy'),
    benchmark_evidence=dict(window_analysis_set=rows,window_exposure_diagnostic=[diagnostic]))
for name,obj in [('solution',solution),('script_metrics',metrics)]:
    (root/f'{name}.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
