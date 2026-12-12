"""Independent 054 period-one screen. Run from phase4_054 using Python and NumPy."""
import csv, gzip, json, math
from pathlib import Path
from collections import defaultdict
import numpy as np

root = Path(__file__).resolve().parent.parent/'pmx-benchmark-v3/tasks/d2_tierc_054'
plan = json.loads((root/'docs/analysis_plan.json').read_text())
limit = plan['exposure_window_h']

def first(name):
    with (root/'data'/f'{name}.csv').open() as f:
        yield from (r for r in csv.DictReader(f) if r['PERIOD']=='1')

cohort = {r['USUBJID']:r['ANALYSIS_COHORT'] for r in first('assignment')}
dose = {r['USUBJID']:float(r['ADMINISTERED_DOSE_MG']) for r in first('administration')}
exclude = {(r['USUBJID'],float(r['NOMTIME'])) for r in first('sample_adjudication')
           if r['DECISION'].startswith('EXCLUDE_SAMPLE')}
records = defaultdict(list)
cov = {}
removed = []
with gzip.open(root/plan['primary_data'],'rt') as f:
    for row in csv.DictReader(f):
        if row['Period_Num']!='1' or row['Ev_Flag']!='0':
            continue
        uid = row['Subj_Identifier']
        key = (uid,float(row['Nom_Hr']))
        if key in exclude:
            removed.append(key)
            continue
        pair = float(row['BodyWt_kg']),float(row['CrCL_mL_min'])
        assert cov.setdefault(uid,pair)==pair
        time = float(row['Act_Time_hr'])
        if row['LLOQ_Flag_Raw']=='1':
            records[uid].append((time,None))
        elif row['Mdv_Flag']=='0':
            records[uid].append((time,float(row['CONC_ng_mL'])))
assert sorted(removed)==sorted(exclude)

def auc(samples):
    post = [t for t,c in samples if t>0 and c is not None]
    if not post or max(post)<limit:
        return None
    values = defaultdict(list)
    for t,c in samples:
        if c is not None or t<min(post):
            values[t].append(c or 0.)
    pts = sorted((t,sum(cs)/len(cs)) for t,cs in values.items())
    assert pts[0][0]==0.  # Keep observed predose, including nonzero values.
    area = 0.
    for (a,c),(b,d) in zip(pts,pts[1:]):
        span = min(b,limit)-a
        if c>d>0:
            slope = math.log(d/c)/(b-a)
            area += c*math.expm1(slope*span)/slope
        else:
            area += span*(c+(d-c)*span/(2*(b-a)))
        if b>=limit:
            return area

support = {}
fit = []
for uid in sorted(cohort):
    assert cohort[uid]!='EXPLORATORY_LEAD_IN' and dose[uid]>0
    wt,crcl = cov[uid]
    area = auc(records[uid])
    norm = area/dose[uid] if area is not None else None
    support[uid] = [area,dose[uid],norm,wt,crcl]
    if norm and min(norm,wt,crcl)>0:
        fit.append([math.log(wt/70),math.log(crcl/90),math.log(norm)])
w,r,y = np.array(fit).T
X = np.column_stack((np.ones(len(y)),w,r))
beta,_,rank,_ = np.linalg.lstsq(X,y,rcond=None)
assert len(y)>=10 and rank==3
metrics = dict(n_evaluable_window_auc=len(y),gmean_auc_window_per_mg=math.exp(y.mean()),
               log_crcl_exposure_association_adjusted_for_log_wt=beta[2],
               model_scope='DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN')
diagnostics = dict(model='LOG_AUC_PER_MG',subjects=len(y),design_rank=int(rank),
                   log_weight_crcl_correlation=np.corrcoef(w,r)[0,1],weight_coefficient=beta[1],
                   crcl_coefficient=beta[2],residual_log_rmse=np.sqrt(np.mean((y-X@beta)**2)))
out = dict(metrics=metrics,covariate_screen_fit=[diagnostics],excluded_samples=removed,
           columns=['auc0_24_h_ng_ml','actual_mg','auc_per_mg','weight_kg','crcl_ml_min'],
           by_usubjid=support)
Path('screen.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
print(metrics,diagnostics,len(support),len(removed))
