import json, math
import pandas as pd
import numpy as np
from scipy.stats import binomtest, norm

read = pd.read_csv
a = read('data/assignment.csv').merge(read('data/administration.csv'))
a = a.query('PERIOD == 1 and PRESCRIBED_DOSE_MG == 100')
d = read('data/raw_edc_extract.csv.gz',usecols='Subj_Identifier Period_Num Nom_Hr Act_Time_hr Ev_Flag Mdv_Flag CONC_ng_mL LLOQ_Flag_Raw'.split())
d = d.query('Period_Num == 1 and Ev_Flag == 0').rename(columns=dict(Subj_Identifier='USUBJID',Period_Num='PERIOD',Nom_Hr='NOMTIME'))
d = d.merge(read('data/sample_adjudication.csv'),how='left')
d = d[d.DECISION.isna()]
def integrate(g):
    t = g.Act_Time_hr
    c = pd.to_numeric(g.CONC_ng_mL,errors="coerce").where((g.LLOQ_Flag_Raw==0)&(g.Mdv_Flag==0))
    first = t[(t>0)&c.notna()].min()
    c = c.mask((g.LLOQ_Flag_Raw==1)&(t<first),0)
    s = c.groupby(t).mean().dropna()
    if s.empty or s.index[0]!=0 or s.index[-1]<24:
        return np.nan
    area = 0
    for (x,y),(u,v) in zip(s.items(),s.iloc[1:].items()):
        dt = min(24,u)-x
        if y>v>0:
            k = math.log(v/y)/(u-x)
            area += y*math.expm1(k*dt)/k
        else:
            area += dt*(y+(v-y)*dt/(2*(u-x)))
        if u>=24: break
    return area

eligible = a[(a.ADMINISTERED_DOSE_MG-100).abs()<=.01]
auc = pd.Series({i:integrate(g) for i,g in d.groupby('USUBJID') if i in set(eligible.USUBJID)})
auc = auc[auc>0]
n = len(auc)
hits = int((auc>=12000).sum())
ci = binomtest(hits,n).proportion_ci()
print(len(a),n,hits,ci)
p = read('data/trial/crossover.csv')
assert p.subject.is_unique and set(p.subject).isdisjoint(a.USUBJID)
assert (p.ref_mg==100).all() and (p[['test_auc_h_ng_ml','ref_auc_h_ng_ml']]>0).all().all()
assert p.groupby(['split','test_mg','sequence']).size().to_dict()=={(split,mg,seq):size for split,mg,size in [('calibration',75,60),('calibration',125,60),('validation',150,80)] for seq in ['RT','TR']}
assert json.load(open('data/trial/crossover_source.json'))==dict(task='d8_tierc_200',analyte='same_synthetic_parent',formulation='same_oral',assay='plasma_ng_ml',lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],integration='actual_linear_up_log_down',complete_windows=True,full_washout=True,adjudication='same_as_primary')
cal = p.split=='calibration'
x = np.log(p.test_mg/100)
y = np.log(p.test_auc_h_ng_ml/p.ref_auc_h_ng_ml)
b = (x[cal]@y[cal])/(x[cal]@x[cal])
err = y-b*x
sd = np.sqrt((err[cal]**2).sum()/(cal.sum()-1))
v = err[~cal]
r = p.ref_auc_h_ng_ml[cal]
pool = auc[auc.between(r.min(),r.max())]
bias,rmse,coverage = v.mean(),np.sqrt((v**2).mean()),(v.abs()<=norm.ppf(.95)*sd).mean()
print(b,sd,bias,rmse,coverage,len(pool),len(pool)/n)
ok = b>0 and sd>0 and abs(bias)<=.05 and rmse<=.22 and .8<=coverage<=.98 and len(pool)>=max(100,.9*n)
assert not ok and ci.low<.9 and len(a)==750
claims = [
    dict(source='scenario_dose_support.100',population='100mg',n=n,total=len(a),hits=hits,estimate=100*hits/n,lower=100*ci.low,upper=100*ci.high,unit='%',uncertainty='EXACT_95',scope='DIRECT'),
    dict(source='scenario_dose_support.150',population='150mg',n=0,total=0,hits=0,estimate=None,lower=None,upper=None,unit='%',uncertainty='NO_ELIGIBLE',scope='UNSUPPORTED'),
    dict(source='trial_exposure.150',population='150mg',n=0,total=n,hits=None,estimate=None,lower=None,upper=None,unit='ng*h/mL',uncertainty='FAILED_VALIDATION',scope='WITHHOLD')
]
memo = (f"Neither dose has sufficient direct support. Among evaluable period-one participants who received the assigned 100 mg, {hits} of {n} reached the 24-hour AUC target of 12,000 ng*h/mL. The exact 95% confidence interval for attainment was {100*ci.low:.1f}% to {100*ci.high:.1f}%, so its lower bound fell short of the required 90%. No participants were eligible at 150 mg. The crossover model failed validation, so we withheld the hypothetical 150 mg mean exposure projection. Adequate attainment at 150 mg remains possible. These exposure data establish neither efficacy nor ineffectiveness at either dose.")
assert len(memo.split())<=120
with open('memo.json','w') as out:
    json.dump(dict(memo=memo,claims=claims),out,indent=2,allow_nan=False)
