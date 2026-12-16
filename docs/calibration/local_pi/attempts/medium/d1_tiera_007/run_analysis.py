#!/usr/bin/env python3
"""Period-one NCA for the supplied isolated-dose profiles."""
import csv
import json
import platform
from collections import defaultdict
from pathlib import Path
from math import log
from statistics import geometric_mean, linear_regression, correlation

root = Path(__file__).resolve().parent
plan = json.loads((root / 'docs/analysis_plan.json').read_text())
window = plan['exposure_window_h']

def read(name):
    with (root / 'data' / name).open(newline='') as f:
        return list(csv.DictReader(f))

def key(r):
    return r['USUBJID'], int(r['PERIOD'])

def ledger(name):
    rows = read(name)
    result = {key(r): r for r in rows}
    assert len(rows) == len(result)
    return result

assigned = ledger('assignment.csv')
admin = ledger('administration.csv')
assert assigned.keys() == admin.keys()
# This export has an empty confirmed-exclusion ledger. Fail on new decisions.
assert not read('sample_adjudication.csv')
profiles = defaultdict(list)
discrepancies = 0
for r in read('pkpd_clean.csv'):
    if r['EVID'] == '0':
        discrepancies += r['TRT'] != assigned[key(r)]['ASSIGNED_TREATMENT']
        profiles[key(r)].append(r)

def auc(points):
    total = 0
    for (s, a), (t, b) in zip(points, points[1:]):
        level = (a-b)/log(a/b) if a > b > 0 else (a+b)/2
        total += (t-s)*level
    return total

def nca(rows):
    # Verify the supplied fully quantified, distinct-time design before integration.
    assert all(r['MDV'] == r['BLOQ'] == '0' for r in rows)
    pts = sorted((float(r['TIME']), float(r['DV'])) for r in rows)
    assert len(set(t for t,c in pts)) == len(pts) and pts[0] == (0,0)
    post = [(t,c) for t,c in pts if t > 0 and c > 0]
    tmax, peak = max(post, key=lambda p:p[1])
    last = auc(pts)
    assert window in [t for t,c in post]  # exact measured boundary
    fixed = auc([p for p in pts if p[0] <= window])
    tail = [(t,log(c)) for t,c in post if t > tmax][-3:]
    reliable = False
    if len(tail) == 3:
        x,y = zip(*tail)
        slope = linear_regression(x,y).slope
        if slope < 0 and correlation(x,y)**2 >= .80:
            extra = post[-1][1]/(-slope)
            reliable = extra/(last+extra) <= .20
    return peak,last,fixed,reliable

flags, peaks, lasts, windows, missing = [], [], [], [], []
reliable = 0
for k,r in assigned.items():
    if k[1] != 1:
        continue
    cohort = r['ANALYSIS_COHORT']
    eligible = cohort != 'EXPLORATORY_LEAD_IN' and float(admin[k]['ADMINISTERED_DOSE_MG']) > 0
    peak,last,fixed,ok = nca(profiles[k])
    flags.append(dict(usubjid=k[0],assigned_cohort=cohort,
                      eligible_cmax=eligible and peak>0, eligible_window_auc=eligible and fixed>0))
    if eligible:
        if peak>0:
            peaks.append(peak)
            if not fixed:
                missing.append(peak)
        if last>0:
            lasts.append(last)
        if fixed>0:
            windows.append(fixed)
        reliable += ok

metrics = dict(gmean_cmax_ng_ml=geometric_mean(peaks),
               gmean_auclast_h_ng_ml=geometric_mean(lasts),
               gmean_auc_window_h_ng_ml=geometric_mean(windows),
               n_reliable_aucinf=reliable)
def count(label):
    return len({k[0] for k,r in assigned.items() if r['ANALYSIS_COHORT']==label})

review = dict(n_assigned_subjects=len({k[0] for k in assigned}),
              n_randomized_subjects=count('RANDOMIZED'),
              n_exploratory_subjects=count('EXPLORATORY_LEAD_IN'),
              n_documented_dose_modifications=sum(float(r['ADMINISTERED_DOSE_MG']) != float(r['PRESCRIBED_DOSE_MG']) for r in admin.values()),
              n_confirmed_samples_excluded=0,
              n_assigned_treatment_discrepancies=discrepancies,
              n_primary_evaluable_first_period_auc_window=len(windows),
              n_primary_evaluable_first_period_cmax=len(peaks))
assert not missing
diagnostic = dict(diagnostic='PERIOD1_WINDOW', n_with_window=len(peaks), n_without_window=len(missing),
                  cmax_with_window_ng_ml=geometric_mean(peaks), cmax_without_window_ng_ml=None)
solution = dict(task_id=plan['task_id'], metrics=metrics, data_exclusion_log=[],
                operations_review=review, benchmark_evidence=dict(window_analysis_set=flags,window_exposure_diagnostic=[diagnostic]),
                assumptions_and_deviations=[
                    'Pooled assigned period-1 treatments for descriptive exposure in non-exploratory subjects with positive administration. No paired contrast was requested.',
                    'Used recorded zero predoses and measured 24 h samples. All observation times were distinct within each profile and no BLQ substitutions were needed. Unresolved late rises were retained.',
                    'Used the last observed concentration divided by the negative of the terminal log slope to estimate residual area. Extrapolated fraction uses AUCinf as denominator.'],
                regulatory_conclusion=f'All {len(peaks)} primary profiles covered 24 h. Only {reliable} met terminal reliability criteria. These pooled summaries cannot establish a treatment interaction.',
                execution_metadata=dict(script_path='run_analysis.py', seed=plan['seed'], software_stack='Python '+platform.python_version()+' standard library'))
for name, obj in [('script_metrics',metrics), ('solution',solution)]:
    (root / (name+'.json')).write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')
