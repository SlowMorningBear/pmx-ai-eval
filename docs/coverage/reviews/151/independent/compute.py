"""Independent descriptive analysis. Run with the synthetic task directory as argument."""
import csv
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

root = Path(sys.argv[1])
window = json.loads((root/'docs/analysis_plan.json').read_text())['exposure_window_h']

def read(name):
    with (root/'data'/f'{name}.csv').open(newline='') as handle:
        yield from csv.DictReader(handle)

def exposure(samples):
    quantified = [(t, c) for t, c in samples if t > 0 and c is not None and c > 0]
    if not quantified:
        return None, None
    peak = max(c for t, c in quantified)
    first = min(t for t, c in quantified)
    points = defaultdict(list)
    for t, c in samples:
        if c is not None or t < first:
            points[t].append(c or 0.)
    if 0 not in points or max(t for t, c in quantified) < window:
        return None, peak
    curve = sorted((t, statistics.mean(cs)) for t, cs in points.items() if t >= 0)
    area = 0.
    for (t, a), (u, b) in zip(curve, curve[1:]):
        h = min(window, u) - t
        if a > b > 0:
            k = math.log(b/a)/(u-t)
            area += a * math.expm1(k*h)/k
        else:
            area += h * (a + .5*(b-a)*h/(u-t))
        if u >= window:
            break
    return area, peak

cohort = {r['USUBJID']:r['ANALYSIS_COHORT'] for r in read('assignment') if r['PERIOD']=='1'}
dose = {r['USUBJID']:float(r['ADMINISTERED_DOSE_MG']) for r in read('administration') if r['PERIOD']=='1'}
exclude = {(r['USUBJID'], int(r['PERIOD']), float(r['NOMTIME'])) for r in read('sample_adjudication')
           if r['DECISION'] in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
pk, trough, ada = defaultdict(list), {}, defaultdict(list)
for r in read('raw_edc_extract'):
    if r['Ev_Flag'] != '0':
        continue
    s, p, nom = r['Subj_Identifier'], int(r['Period_Num']), float(r['Nom_Hr'])
    if (s,p,nom) in exclude:
        continue
    c = None if r['LLOQ_Flag_Raw']=='1' else float(r['CONC_ng_mL'])
    if p == 1 and dose[s] > 0:
        pk[s].append((float(r['Act_Time_hr']), c))
    if p == 2 and nom == 0 and c is not None and c > 0:
        assert s not in trough
        trough[s] = c
    if p > 1 and r['ADA_STATUS'] in ('0','1'):
        ada[s].append(int(r['ADA_STATUS']))

profiles = []
for s in sorted(cohort):
    auc, peak = exposure(pk[s])
    profiles.append(dict(subject=s, auc=auc, cmax=peak, predose2=trough.get(s),
                         ada=max(ada[s], default=None)))
primary = [r for r in profiles if cohort[r['subject']]=='RANDOMIZED']
def gm(key):
    return statistics.geometric_mean(r[key] for r in primary if r[key] and r[key]>0)
positive = Counter(cohort[r['subject']] for r in profiles if r['ada'])
metrics = dict(gmean_cmax_ng_ml=gm('cmax'), gmean_auc_window_h_ng_ml=gm('auc'),
               gmean_cycle2_predose_ng_ml=gm('predose2'),
               n_observed_postbaseline_ada_subjects=positive['RANDOMIZED'],
               n_exploratory_postbaseline_ada_subjects=positive['EXPLORATORY_LEAD_IN'],
               rp2d_status='NOT_SUPPORTED')
Path('blind.json').write_text(json.dumps(dict(metrics=metrics, profiles=profiles),indent=2)+'\n')
print(metrics)
for group in sorted(set(cohort.values())):
    subset = [r for r in profiles if cohort[r['subject']]==group]
    print(group,len(subset),{k: sum(r[k] is not None for r in subset) for k in subset[0]})
