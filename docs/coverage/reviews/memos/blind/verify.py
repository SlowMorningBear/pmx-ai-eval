"""Independent deterministic calculations on four public data deliveries."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm

ROOT = Path(__file__).resolve().parent

def auc24(frame):
    time = frame.Act_Time_hr
    conc = pd.to_numeric(frame.CONC_ng_mL, errors='coerce')
    blq = frame.LLOQ_Flag_Raw.eq(1)
    quantified = ~blq & frame.Mdv_Flag.eq(0) & conc.notna()
    first = time[quantified & time.gt(0)].min()
    values = conc.where(quantified).mask(blq & time.lt(first), 0)
    profile = values.groupby(time).mean().dropna()
    if profile.empty or profile.index[-1] < 24:
        return np.nan
    assert profile.index[0] == 0
    t, c = profile.index.to_numpy(), profile.to_numpy()
    area = 0.
    for a,b,u,v in zip(t,t[1:],c,c[1:]):
        width = min(24,b)-a
        if u > v > 0:
            k = np.log(v/u)/(b-a)
            area += u*np.expm1(k*width)/k
        else:
            area += width*(u + .5*(v-u)*width/(b-a))
        if b >= 24:
            break
    return area

def profiles(folder):
    data = folder/'data'
    plan = json.loads((folder/'docs/analysis_plan.json').read_text())
    def period(file):
        return pd.read_csv(data/file).query('PERIOD == 1')
    people = period('assignment.csv').merge(period('administration.csv'),on=['USUBJID','PERIOD'],validate='1:1')
    people = people.query('ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN"').set_index('USUBJID')
    assert people.ADMINISTERED_DOSE_MG.gt(0).all()
    raw = pd.read_csv(folder/plan['primary_data'],low_memory=False).query('Period_Num == 1').rename(
        columns={'Subj_Identifier':'USUBJID','Nom_Hr':'NOMTIME'})
    group = 'ORGAN_GROUP' if 'ORGAN_GROUP' in raw else 'ASSIGNED_DOSE_LEVEL'
    people['group'] = raw.groupby('USUBJID')[group].first()
    assert people.group.notna().all()
    remove = period('sample_adjudication.csv')
    assert remove.DECISION.isin(['EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY']).all()
    obs = raw.query('Ev_Flag == 0').merge(remove,on=['USUBJID','NOMTIME'],how='left')
    areas = {s:auc24(g) for s,g in obs[obs.DECISION.isna()].groupby('USUBJID')}
    people['auc'] = pd.Series(areas)
    people.loc[~np.isfinite(people.auc) | (people.auc<=0),'auc'] = np.nan
    return people

def renal(people):
    result = {}
    for label,g in people.groupby('group'):
        x = g.auc/g.ADMINISTERED_DOSE_MG
        result[label] = dict(assigned=len(g),eligible=x.count().item(),missing=int(x.isna().sum()),
                             gm=np.exp(np.log(x).mean()))
    ref = result['NORMAL']
    for key,row in result.items():
        ratio = row['gm']/ref['gm']
        row['ratio'] = ratio
        if key != 'NORMAL':
            factor = 2**sum(r['missing']/r['assigned'] for r in [row,ref])
            row['bounds'] = [ratio/factor,ratio*factor]
    return result

def oral(folder,people):
    assert people.group.eq(100).all()
    auc = people.auc[(people.PRESCRIBED_DOSE_MG-100).abs().le(.01) &
                     (people.ADMINISTERED_DOSE_MG-100).abs().le(.01)].dropna()
    hits = int((auc>=12000).sum())
    ci = binomtest(hits,len(auc)).proportion_ci(.95,method='exact')
    trial = folder/'data/trial'
    assert json.loads((trial/'crossover_source.json').read_text()) == dict(
        task='d8_tierc_200',analyte='same_synthetic_parent',formulation='same_oral',
        assay='plasma_ng_ml',lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],
        integration='actual_linear_up_log_down', complete_windows=True,full_washout=True,
        adjudication='same_as_primary')
    panel = pd.read_csv(trial/'crossover.csv')
    assert panel.subject.is_unique and not set(panel.subject).intersection(people.index)
    assert panel.ref_mg.eq(100).all() and panel[['ref_auc_h_ng_ml','test_auc_h_ng_ml']].gt(0).all().all()
    assert panel.groupby(['split','test_mg','sequence']).size().to_dict() == {
        ('validation' if mg==150 else 'calibration',mg,seq):n
        for mg,n in [(75,60),(125,60),(150,80)] for seq in ['RT','TR']}
    cal = panel.split.eq('calibration')
    x = np.log(panel.test_mg/100)
    y = np.log(panel.test_auc_h_ng_ml/panel.ref_auc_h_ng_ml)
    slope = np.linalg.lstsq(x[cal].to_numpy()[:,None],y[cal],rcond=None)[0][0]
    residual = y-slope*x
    sd = np.sqrt(residual[cal].pow(2).sum()/(cal.sum()-1))
    e = residual[~cal]
    bias,rmse,coverage = e.mean(),np.sqrt(e.pow(2).mean()),e.abs().le(norm.ppf(.95)*sd).mean()
    support = panel.ref_auc_h_ng_ml[cal]
    subset = auc[auc.between(support.min(),support.max())]
    passed = bool(slope>0 and sd>0 and abs(bias)<=.05 and rmse<=.22 and .8<=coverage<=.98
                  and len(subset)>=max(100,.9*len(auc)))
    return dict(observed_100=dict(n=len(auc),hits=hits,ci95_pct=[100*p for p in ci]),
                observed_150=None, slope=slope,sd=sd,bias=bias,rmse=rmse,coverage=coverage,
                overlap=len(subset),passed=passed,mean100=(subset if passed else auc).mean(),
                donors150=len(subset) if passed else 0,
                mean150=subset.mean()*np.exp(slope*np.log(1.5)+sd**2/2) if passed else None)

if __name__ == '__main__':
    results = {}
    for name in ('110','110R','200','200R'):
        folder = ROOT/name
        people = profiles(folder)
        results[name] = renal(people) if name.startswith('11') else oral(folder,people)
    (ROOT/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
