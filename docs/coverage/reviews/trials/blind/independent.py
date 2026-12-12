"""Audit frozen D8 inputs. Run python independent.py REPO INPUTS [output.json]."""
import hashlib, json, math, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import expit, ndtri

repo, inputs = map(Path,sys.argv[1:3])
hashes={}
def source(p):
    label = 'repo/'+str(p.relative_to(repo)) if p.is_relative_to(repo) else 'inputs/'+str(p.relative_to(inputs))
    hashes[label]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p

def integral(profile,window):
    points=defaultdict(list)
    first=min((r.Act_Time_hr for r in profile if not r.LLOQ_Flag_Raw and r.Act_Time_hr>0),default=math.inf)
    for r in profile:
        t=r.Act_Time_hr
        if not r.LLOQ_Flag_Raw:
            points[t].append(float(r.CONC_ng_mL))
        elif t<first:
            points[t].append(0.)
    if first==math.inf or 0 not in points or max(points)<window:
        return None
    total=0.
    t0=0
    c0=np.mean(points[0])
    for t in sorted(points):
        if t<=0: continue
        c=np.mean(points[t])
        h=min(t,window)-t0
        if 0<c<c0:
            k=math.log(c/c0)/(t-t0)
            total+=c0*math.expm1(k*h)/k
        else:
            total+=h*(c0+0.5*(c-c0)*h/(t-t0))
        if t>=window: return float(total)
        c0,t0=c,t

def historical(task,plan):
    def read(name,**kwargs):
        return pd.read_csv(source(task/'data'/name),**kwargs)
    ledger=read('assignment.csv').merge(read('administration.csv'),on=['USUBJID','PERIOD'],validate='1:1')
    ids=set(ledger.USUBJID)
    ledger=ledger.query("PERIOD==1 and ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN'").set_index('USUBJID')
    cols='Subj_Identifier Period_Num Nom_Hr Act_Time_hr Ev_Flag CONC_ng_mL LLOQ_Flag_Raw ASSIGNED_DOSE_LEVEL'
    rows=read('raw_edc_extract.csv.gz',usecols=cols.split()).query('Period_Num==1 and Ev_Flag==0')
    bad=read('sample_adjudication.csv').query("PERIOD==1 and DECISION in ['EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY']")
    joined=rows.merge(bad,left_on=['Subj_Identifier','Nom_Hr'],right_on=['USUBJID','NOMTIME'],how='left',validate='m:1')
    donors={int(d):{} for d in plan['dose_levels']}
    for uid,group in joined[joined.DECISION.isna()].groupby('Subj_Identifier'):
        if uid not in ledger.index: continue
        a=ledger.loc[uid]
        d,=group.ASSIGNED_DOSE_LEVEL.unique()
        assert a.DOSE_START_H==0 and d in donors and a.ROUTE==plan['route'] and a.INFUSION_DURATION_H==plan['infusion_duration_h']
        if max(abs(d-a.PRESCRIBED_DOSE_MG),abs(d-a.ADMINISTERED_DOSE_MG))>plan['scenario']['dose_match_absolute_tolerance_mg']: continue
        auc=integral(list(group.itertuples()),plan['exposure_window_h'])
        if auc and auc>0: donors[d][uid]=auc
    return ids,dict(donors=donors,counts={d:len(v) for d,v in donors.items()},excluded_samples=int(joined.DECISION.notna().sum()))

def outcomes(panel,target,task,ids):
    df=pd.read_csv(source(panel/'outcomes.csv.gz'))
    assert list(df)==['panel','task','subject','auc_h_ng_ml','response','toxicity']
    assert df.task.eq(task).all() and df.panel.eq('OUT-'+task[-3:]).all()
    assert df.subject.is_unique and not df.isna().any().any() and ids.isdisjoint(df.subject)
    ids.update(df.subject)
    assert df[['response','toxicity']].isin([0,1]).all().all() and len(df)==60000
    scores=[]; variances=[]; covs=[]; levels={}
    for x,(auc,g) in enumerate(df.groupby('auc_h_ng_ml'),-2):
        assert len(g)==12000 and abs(auc-target*math.exp(x))<1e-7
        def mass(u,r,t):
            return expit((2*r-1)*(-.15+1.45*x+.55*u))*expit((2*t-1)*(-2.3+.85*x+.65*u))*math.exp(-u*u/2)/math.sqrt(2*math.pi)
        cells=[(0,0),(0,1),(1,0),(1,1)]
        probs=np.array([quad(mass,-12,12,args=c,epsabs=1e-13,epsrel=1e-13)[0] for c in cells])
        obs=np.bincount(2*g.response+g.toxicity,minlength=4)/len(g)
        p,q=probs[2:].sum(),probs[1::2].sum()
        s=np.array([(r-p)*(t-q) for r,t in cells])
        scores.append(obs@s)
        covs.append(probs@s)
        variances.append(probs@((s-probs@s)**2))
        levels[x]=dict(expected=probs.tolist(),observed=obs.tolist(),max_error=max(abs(obs-probs)))
    mu=np.mean(covs); se=np.sqrt(np.mean(variances)/60000)
    score=np.mean(scores)
    delta=max(l['max_error'] for l in levels.values())
    return dict(levels_00_01_10_11=levels,max_error=delta,score=score,mean=mu,se=se,bounds=[mu-4*se,mu+4*se],passed=bool(delta<=.025 and abs(score-mu)<=4*se))

def bridge(panel,donors,ids):
    meta=json.loads(source(panel/'crossover_source.json').read_text())
    assert meta==dict(task='d8_tierc_200',analyte='same_synthetic_parent',formulation='same_oral',assay='plasma_ng_ml',lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],integration='actual_linear_up_log_down',complete_windows=True,full_washout=True,adjudication='same_as_primary')
    df=pd.read_csv(source(panel/'crossover.csv'))
    assert ids.isdisjoint(df.subject) and df.subject.is_unique and not df.isna().any().any()
    assert df.groupby(['split','test_mg','sequence']).size().to_dict()=={(s,d,o):n for s,d,n in [('calibration',75,60),('calibration',125,60),('validation',150,80)] for o in ('RT','TR')}
    assert df.ref_mg.eq(100).all() and (df.ref_auc_h_ng_ml>0).all() and (df.test_auc_h_ng_ml>0).all()
    cal=df.split=='calibration'
    x=np.log(df.test_mg/100)
    y=np.log(df.test_auc_h_ng_ml/df.ref_auc_h_ng_ml)
    ss=x[cal]@x[cal]
    b=(x[cal]@y[cal])/ss
    e=y-b*x
    sd=np.sqrt((e[cal]@e[cal])/239)
    v=e[~cal]
    rmse=np.sqrt(np.mean(v**2))
    coverage=(abs(v)<=ndtri(.95)*sd).mean()
    ref=df.ref_auc_h_ng_ml[cal]
    lo,hi=ref.min(),ref.max()
    kept=[i for i,a in donors.items() if lo<=a<=hi]
    frac=len(kept)/len(donors)
    passed=b>0 and sd>0 and abs(v.mean())<=.05 and rmse<=.22 and .8<=coverage<=.98 and frac>=.9 and len(kept)>=100
    return dict(slope=b,sd=sd,slope_se=sd/np.sqrt(ss),validation_mean=v.mean(),rmse=rmse,coverage=coverage,limits=[lo,hi],fraction=frac,n=len(kept),kept=kept,excluded=sorted(set(donors)-set(kept)),passed=bool(passed))

source(repo/'docs/coverage/reviews/trials/protocol.md')
results={}
used=set()
for task in ['d8_tierc_199','d8_tierc_200']:
    base=repo/'tasks'/task
    source(base/'docs/analysis_plan.md')
    plan=json.loads(source(base/'docs/analysis_plan.json').read_text())
    historical_ids,res=historical(base,plan)
    assert used.isdisjoint(historical_ids)
    used.update(historical_ids)
    panel=inputs/task/'data/trial'
    res['outcome']=outcomes(panel,plan['scenario']['target_fixed_auc_h_ng_ml'],task,used)
    if task.endswith('200'): res['bridge']=bridge(panel,res['donors'][100],used)
    results[task]=res
    print(task,res['counts'],res['excluded_samples'],{k:v for k,v in res['outcome'].items() if not k.startswith('levels')},{k:v for k,v in res.get('bridge',{}).items() if k not in ['kept','excluded']})
results['sha256']=hashes
results['sha256']['independent.py']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
Path(sys.argv[3] if len(sys.argv)>3 else 'independent.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
