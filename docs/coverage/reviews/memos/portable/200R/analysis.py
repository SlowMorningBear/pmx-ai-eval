import json
from pathlib import Path
from math import exp, log, sqrt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm

plan = json.loads(Path("docs/analysis_plan.json").read_text())
s = plan["scenario"]
window = s["fixed_exposure_window_h"]
keys = ["USUBJID", "PERIOD"]
ledger = pd.read_csv("data/assignment.csv").merge(pd.read_csv("data/administration.csv"), on=keys, validate="1:1")
ledger = ledger[(ledger.PERIOD == s["period"]) & (ledger.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN")]
raw = pd.read_csv(plan["primary_data"], usecols=["Subj_Identifier","Period_Num","Nom_Hr","Act_Time_hr","Ev_Flag","Mdv_Flag","CONC_ng_mL","LLOQ_Flag_Raw"])
raw["CONC_ng_mL"] = pd.to_numeric(raw.CONC_ng_mL, errors="coerce")
obs = raw[raw.Ev_Flag == 0].rename(columns=dict(Subj_Identifier="USUBJID",Period_Num="PERIOD",Nom_Hr="NOMTIME"))
adj = pd.read_csv("data/sample_adjudication.csv")
trace = obs.merge(adj, how="left", on=keys+["NOMTIME"])
keep = trace[(trace.PERIOD == s["period"]) & ~trace.DECISION.isin(["EXCLUDE_SAMPLE","EXCLUDE_SAMPLE_ONLY"])]

def integrate(g):
    t = g.Act_Time_hr
    q = (g.Mdv_Flag == 0) & (g.LLOQ_Flag_Raw == 0) & g.CONC_ng_mL.notna()
    if not (q & (t >= window)).any():
        return None
    first = t[q & (t > 0)].min()
    c = g.CONC_ng_mL.where(q).mask((g.LLOQ_Flag_Raw == 1) & (t < first), 0)
    profile = c.groupby(t).mean().dropna().to_dict()
    # Each occasion is an isolated oral dose without carryover.
    profile.setdefault(0., 0.)
    a = 0.
    start, left = 0., profile[0.]
    for end, right in sorted(profile.items()):
        if end <= 0:
            continue
        dt = min(window, end) - start
        if 0 < right < left:
            k = log(right / left) / (end - start)
            a += left * np.expm1(k * dt) / k
        else:
            a += dt * (left + .5 * (right - left) * dt / (end - start))
        if end >= window:
            return a
        start, left = end, right

ledger["auc"] = ledger.USUBJID.map({i:integrate(g) for i,g in keep.groupby("USUBJID")})
claims = []
pools = {}
for dose in map(int,s["candidate_doses_mg"]):
    arm = ledger[ledger.PRESCRIBED_DOSE_MG == dose]
    pool = arm.loc[(arm.ADMINISTERED_DOSE_MG.sub(dose).abs() <= s["dose_match_absolute_tolerance_mg"]) & (arm.auc > 0),"auc"]
    pools[dose] = pool
    n = len(pool)
    hits = int((pool >= s["target_fixed_auc_h_ng_ml"]).sum())
    est = lo = hi = None
    if n:
        ci = binomtest(hits,n).proportion_ci(s["confidence_level"],method="exact")
        est, lo, hi = 100*hits/n, 100*ci.low, 100*ci.high
    claims.append(dict(source=f"scenario_dose_support.{dose}",population=f"{dose}mg",n=n,total=len(arm),
        hits=hits,estimate=est,lower=lo,upper=hi,unit="%",uncertainty="EXACT_95" if n else "NO_ELIGIBLE",
        scope="DIRECT" if n else "UNSUPPORTED"))

def project(donors):
    required = dict(task=plan["task_id"],analyte="same_synthetic_parent",formulation="same_oral",
        assay="plasma_ng_ml",lloq_ng_ml=0.5,auc_unit="h*ng/mL",window_h=[0,24],
        integration="actual_linear_up_log_down",complete_windows=True,full_washout=True,adjudication="same_as_primary")
    if json.loads(Path("data/trial/crossover_source.json").read_text()) != required:
        return 0,None
    panel = pd.read_csv("data/trial/crossover.csv")
    if panel.isna().any().any() or not panel.subject.is_unique or panel.subject.isin(ledger.USUBJID).any():
        return 0,None
    expected = {("validation" if d==150 else "calibration",d,seq):count
                for d,count in [(75,60),(125,60),(150,80)] for seq in ["RT","TR"]}
    if panel.groupby(["split","test_mg","sequence"]).size().to_dict()!=expected or not panel.ref_mg.eq(100).all():
        return 0,None
    vals = panel[["ref_auc_h_ng_ml","test_auc_h_ng_ml"]].to_numpy(float)
    if not (np.isfinite(vals) & (vals>0)).all():
        return 0,None
    cal = panel.split.eq("calibration").to_numpy()
    x = np.log(panel.test_mg.to_numpy()/100)
    y = np.log(vals[:,1]/vals[:,0])
    slope = (x[cal] @ y[cal]) / (x[cal] @ x[cal])
    err = y-slope*x
    sd = sqrt(sum(err[cal]**2)/(cal.sum()-1))
    v = err[~cal]
    coverage = np.mean(abs(v) <= norm.ppf(.95)*sd)
    if not (slope>0 and sd>0 and abs(v.mean())<=.05 and np.mean(v*v)<=.22**2 and .8<=coverage<=.98):
        return 0,None
    ref = vals[cal,0]
    overlap = donors[donors.between(ref.min(),ref.max())]
    if len(overlap)<max(100,.9*len(donors)):
        return 0,None
    return len(overlap), overlap.mean()*exp(slope*log(1.5)+sd**2/2)

try:
    used,mean = project(pools[100])
except (OSError,ValueError,KeyError,TypeError,AttributeError):
    used,mean = 0,None
claims.append(dict(source="trial_exposure.150",population="150mg",n=used,total=len(pools[100]),hits=None,
    estimate=mean,lower=None,upper=None,unit="ng*h/mL",uncertainty="CONDITIONAL_MEAN_ONLY" if used else "FAILED_VALIDATION",
    scope="HYPOTHETICAL" if used else "WITHHOLD"))
a = claims[0]
cut = 100*s["minimum_attainment"]
passed = a["n"] and a["lower"] >= cut
decision = "100 mg meets the exposure criterion." if passed else "Neither dose has sufficient direct exposure support."
finding = (f"Among evaluable period-one oral 100 mg recipients, {a['hits']}/{a['n']} reached the 24-hour AUC target. "
           f"The exact 95% confidence interval has a lower limit of {a['lower']:.2f}%, "
           f"{'meeting' if passed else 'below'} the {cut:g}% threshold.") if a["n"] else "No period-one 100 mg recipients were evaluable, so attainment is unknown."
bridge = (f"The validated crossover model permits only a hypothetical mean AUC of {mean:.2f} ng·h/mL at 150 mg, conditional on dosing and transport to overlapping donors."
          if used else "The crossover bridge failed qualification, so withhold the 150 mg projection.")
memo = " ".join([decision,finding,"No period-one 150 mg recipients were eligible. Direct attainment there remains unknown.",bridge,
                 "Clinical benefit remains possible. Exposure evidence alone establishes neither efficacy nor ineffectiveness."])
Path("memo.json").write_text(json.dumps(dict(memo=memo,claims=claims),indent=2,allow_nan=False)+"\n")
