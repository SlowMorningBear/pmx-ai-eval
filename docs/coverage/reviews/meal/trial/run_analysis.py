#!/usr/bin/env python3
"""Run from the study directory with Python 3.11 and SciPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import csv
import json
from collections import defaultdict, Counter
from datetime import datetime
from math import log, exp, sqrt, fsum, isfinite
from statistics import mean, median, stdev, geometric_mean
from scipy.stats import t, linregress

def read(name):
    with open("data/" + name + ".csv") as f:
        return list(csv.DictReader(f))

def index(rows, key):
    by = {key(row): row for row in rows}
    assert len(by) == len(rows)
    return by

def area(points, stop=None):
    points = sorted(points.items())
    if not points or points[0][0] != 0 or len(points) < 2:
        return None
    if stop is not None and points[-1][0] < stop:
        return None
    parts = []
    for (a,x),(b,y) in zip(points, points[1:]):
        if stop is not None and a >= stop:
            break
        dt = b-a if stop is None else min(b,stop)-a
        if x > y > 0:
            k = log(x/y)/(b-a)
            parts.append((x - (y if dt == b-a else x*exp(-k*dt)))/k)
        else:
            parts.append(dt*(x + (y-x)*dt/(b-a)/2))
    return fsum(parts)

def stats(values):
    if not values:
        return None, None
    m = mean(values)
    return m, fsum((v-m)**2 for v in values)

def contrast(first, second):
    a,b = len(first),len(second)
    if min(a,b)<2:
        return (None,)*7
    m,u = stats(first)
    n,v = stats(second)
    df = a+b-2
    var = (u+v)/df
    se = sqrt(var*(1/a+1/b))/2
    est = (m+n)/2
    margin = float(t.ppf(.95,df))*se
    return df,var,est,se,exp(est),exp(est-margin),exp(est+margin)

def ddi(evidence, plan):
    key = lambda r: (r["USUBJID"],int(r["PERIOD"]))
    skey = lambda r: (*key(r),float(r["NOMTIME"]))
    assigned = index(read("assignment"), key)
    doses = index(read("administration"), key)
    assert assigned.keys() == doses.keys()
    actions = index(read("sample_adjudication"), skey)
    exclusions = []
    discrepant = 0
    obs = defaultdict(list)
    for r in read("pkpd_clean"):
        if r["EVID"] != "0":
            continue
        discrepant += r["TRT"] != assigned[key(r)]["ASSIGNED_TREATMENT"]
        act = actions.get(skey(r))
        if act and act["DECISION"].startswith("EXCLUDE"):
            sub,p,h = skey(r)
            exclusions.append(dict(usubjid=sub,period=p,nominal_h=h,
                action_taken="EXCLUDE_SAMPLE",defect_type=act["REASON"],rationale=act["SOURCE"]))
        else:
            obs[key(r)].append(r)
    def count(cohort=None):
        return len({s for (s,p),r in assigned.items()
                    if cohort is None or r["ANALYSIS_COHORT"] == cohort})
    profiles = {}
    analysis_set = []
    peaks = defaultdict(list)
    order = {"R":plan["reference_treatment"], "T":plan["test_treatment"]}
    randomized = Counter()
    for k,r in sorted(assigned.items()):
        sub,p = k
        cohort,seq = r["ANALYSIS_COHORT"],r["SEQUENCE"]
        dose = float(doses[k]["ADMINISTERED_DOSE_MG"])
        values = defaultdict(list)
        post = []
        for z in sorted(obs[k],key=lambda row:float(row["TIME"])):
            h = float(z["TIME"])
            if z["BLOQ"]=="1":
                if not post:
                    values[h].append(0.)
            elif z["MDV"]=="0":
                c = float(z["DV"])
                if isfinite(c):
                    values[h].append(c)
                    if h>0:
                        post.append(c)
        points = {h:mean(cs) for h,cs in values.items()}
        peak = max(post,default=0)
        window = area(points,plan["exposure_window_h"])
        last = area(points)
        if p==1:
            if cohort=="RANDOMIZED":
                randomized[seq]+=1
            base = cohort!="EXPLORATORY_LEAD_IN" and dose>0
            has = base and (window or 0)>0
            analysis_set.append(dict(usubjid=sub,assigned_cohort=cohort,
                eligible_cmax=base and peak>0,eligible_window_auc=has))
            if base and peak>0:
                peaks[has].append(peak)
        if (cohort=="RANDOMIZED" and dose==float(doses[k]["PRESCRIBED_DOSE_MG"])>0
            and seq in ("RT","TR") and r["ASSIGNED_TREATMENT"]==order[seq[p-1]]
            and 0 in points and all(x and isfinite(x) and x>0 for x in [window,last,peak])):
            profiles[k] = dict(AUCLAST=last,CMAX=peak)
    evidence["window_analysis_set"] = analysis_set
    diag = dict(diagnostic="PERIOD1_WINDOW")
    for flag,label in [(True,"with_window"),(False,"without_window")]:
        xs = peaks[flag]
        diag["n_"+label] = len(xs)
        diag["cmax_"+label+"_ng_ml"] = geometric_mean(xs) if xs else None
    evidence["window_exposure_diagnostic"] = [diag]
    review = dict(n_assigned_subjects=count(),n_randomized_subjects=count("RANDOMIZED"),
        n_exploratory_subjects=count("EXPLORATORY_LEAD_IN"),
        n_documented_dose_modifications=sum(float(r["ADMINISTERED_DOSE_MG"])!=float(r["PRESCRIBED_DOSE_MG"]) for r in doses.values()),
        n_confirmed_samples_excluded=len(exclusions),n_assigned_treatment_discrepancies=discrepant,
        n_primary_evaluable_first_period_auc_window=sum(r["eligible_window_auc"] for r in analysis_set),
        n_primary_evaluable_first_period_cmax=sum(r["eligible_cmax"] for r in analysis_set))
    summaries, audits, metrics = [],[],{}
    for endpoint,prefix in [("AUCLAST","auc"),("CMAX","cmax")]:
        groups = {"RT":[],"TR":[]}
        for (s,p),a in profiles.items():
            if p!=1 or (s,2) not in profiles:
                continue
            seq = assigned[s,1]["SEQUENCE"]
            if assigned[s,2]["SEQUENCE"]!=seq:
                continue
            delta = log(profiles[s,2][endpoint])-log(a[endpoint])
            groups[seq].append(delta if seq=="RT" else -delta)
        for seq,ds in groups.items():
            m,ss = stats(ds)
            summaries.append(dict(scenario="OBSERVED",endpoint=endpoint,sequence=seq,
                n_randomized=randomized[seq],n_finite_pairs=len(ds),mean_log_test_reference=m,
                centered_sum_squares=ss))
        df,var,est,se,ratio,lo,hi = contrast(*groups.values())
        n = sum(map(len,groups.values()))
        decision = "EXPOSURE_RATIOS_ONLY" if df else "INSUFFICIENT_PAIRED_EVIDENCE"
        results = dict(gmr=ratio,ci90_lower=lo,ci90_upper=hi)
        audits.append(dict(scenario="OBSERVED",endpoint=endpoint,n_finite_pairs=n,
            residual_df=df,pooled_log_contrast_variance=var,log_treatment_effect=est,
            log_treatment_se=se,decision=decision,**results))
        metrics.update({prefix+"_"+k:v for k,v in results.items()})
        metrics.update(n_primary_pairs=n,decision=decision)
    evidence.update(crossover_sequence_summary=summaries,crossover_interval_audit=audits)
    return dict(metrics=metrics,operations_review=review,data_exclusion_log=exclusions)

def meal_pk(dose_id, samples, mg, cfg):
    points = {float(r["time_h"]):float(r["ng_ml"]) for r in samples
              if r["status"] in ("QUANTIFIED","PREDOSE_ZERO")}
    post = [h for h in points if h>0]
    peak = max((points[h] for h in post),default=None)
    tmax = min((h for h in post if points[h]==peak),default=None)
    last = area(points) if len(post)>=2 else None
    hours = cfg["tail_h"]
    out = dict(dose_id=dose_id,AUClast=last,Cmax=peak,Tmax=tmax,
        common_window=last is not None and cfg["window_h"] in post,
        rate=None,adj_r2=None,fraction=None,half_life=None,AUCinf=None,CL_F=None,Vz_F=None,
        tail="MISSING_TAIL")
    if last is None or not all(h in post and h>tmax for h in hours):
        return out
    ys = [log(points[h]) for h in hours]
    out["tail"]="POOR_FIT"
    if max(ys)==min(ys):
        return out
    fit = linregress(hours,ys)
    rate = -float(fit.slope)
    adj = 1-(1-float(fit.rvalue)**2)*1.5
    out.update(adj_r2=adj)
    if rate<=0 or adj<cfg["min_adj_r2"]:
        return out
    extra = points[hours[-1]]/rate
    total = last+extra
    fraction = extra/total
    out.update(rate=rate,half_life=log(2)/rate,fraction=fraction,tail="EXTRAPOLATION")
    if fraction<=cfg["max_fraction"]:
        clearance = 1000*mg/total
        out.update(tail="SUPPORTED",AUCinf=total,CL_F=clearance,Vz_F=clearance/rate)
    return out

def seconds(end,start):
    return (datetime.fromisoformat(end)-datetime.fromisoformat(start)).total_seconds()

def meal(evidence,cfg):
    assert not read("meal/adjudication")
    key = lambda r:(r["subject"],int(r["period"]))
    doses = index(read("meal/dose"),key)
    meals = index(read("meal/meal"),key)
    samples = defaultdict(list)
    for r in read("meal/samples"):
        samples[r["dose_id"]].append(r)
    periods,pk,pairs,summaries,effects = [],[],[],[],[]
    subjects = defaultdict(list)
    for (s,p),a in sorted(index(read("meal/assignment"),key).items()):
        d,m = doses[s,p],meals[s,p]
        did = a["dose_id"]
        assert d["dose_id"]==did==m["dose_id"]
        cond,seq = m["observed"],a["sequence"]
        fed = cond=="FED"
        dose,start,end = d["dose_utc"],m["start_utc"],m["end_utc"]
        lead = seconds(dose,start) if fed and start else None
        duration = seconds(end,start) if fed and start and end else None
        meal_ok = (m["meal_type"]=="HF950" and float(m["fraction"] or 0)==1 if fed
                   else m["meal_type"]=="NONE" and not (start or end or m["fraction"]))
        checks = [
            ("ASSIGNMENT",cond==a["assigned"]==cfg["sequence"][seq[p-1]]),
            ("DOSE",float(d["mg"])==cfg["mg"] and d["route"]=="ORAL" and d["formulation"]==cfg["formulation"]),
            ("WASHOUT",p==1 or seconds(dose,doses[s,1]["dose_utc"])>=cfg["min_washout_h"]*3600),
            ("WATER",float(m["dose_water_ml"])==cfg["water_ml"] and m["restricted_water_ok"]=="1"),
            ("NEXT_FOOD",seconds(m["next_food_utc"],dose)>=3600*cfg["min_postdose_fast_h"]),
            ("MEAL",meal_ok),
            ("FED_LEAD",not fed or lead is not None and cfg["lead_s"][0]<=lead<=cfg["lead_s"][1]),
            ("COMPLETION",not fed or duration is not None and 0<duration<=cfg["max_duration_s"] and duration<=lead),
            ("FAST",seconds(start if fed and start else dose,m["fast_start_utc"])>=3600*cfg["min_fast_h"])]
        reason = next((name for name,ok in checks if not ok),"ELIGIBLE")
        period = dict(subject=s,period=p,dose_id=did,assignment_id=a["assignment_id"],meal_id=m["meal_id"],
            sequence=seq,condition=cond,lead_s=lead,duration_s=duration,reason=reason,eligible=reason=="ELIGIBLE")
        result = meal_pk(did,samples[did],float(d["mg"]),cfg)
        periods.append(period)
        pk.append(result)
        subjects[s].append(period|result)
    endpoints = ["AUClast",*cfg["joint_endpoints"]]
    for cond in cfg["period_conditions"]:
        for ep in endpoints+["Tmax","half_life","CL_F","Vz_F"]:
            xs = [r[ep] for rows in subjects.values() for r in rows
                  if r["eligible"] and r["condition"]==cond and r[ep] is not None]
            avg = mean(xs) if xs and ep!="Tmax" else None
            sd = stdev(xs) if len(xs)>1 and avg is not None else None
            summaries.append(dict(condition=cond,endpoint=ep,n=len(xs),min=min(xs,default=None),
                max=max(xs,default=None),mean=avg,sd=sd,median=median(xs) if xs and ep=="Tmax" else None,
                cv_pct=100*sd/avg if avg and sd is not None else None))
    for ep in endpoints:
        groups = {"FC":[],"CF":[]}
        for s,rows in subjects.items():
            seq = rows[0]["sequence"]
            delta = None
            if len(rows)!=2 or not all(r["eligible"] for r in rows):
                reason = "PERIOD"
            elif not all(r["common_window"] for r in rows):
                reason = "WINDOW"
            elif any(r[ep] is None for r in rows):
                reason = "TAIL"
            else:
                reason = "INCLUDED"
                by_cond = {r["condition"]:r[ep] for r in rows}
                delta = log(by_cond["FED"])-log(by_cond["FASTED"])
                groups[seq].append(delta)
            pairs.append(dict(subject=s,sequence=seq,endpoint=ep,reason=reason,
                              included=reason=="INCLUDED",log_ratio=delta))
        df,_,est,se,ratio,lo,hi = contrast(*groups.values())
        counts = {k:len(v) for k,v in groups.items()}
        effects.append(dict(endpoint=ep,n=sum(counts.values()),**counts,df=df,estimate=est,se=se,
            ratio=ratio,lower=lo,upper=hi,contained=None if df is None else
            cfg["interval_limits"][0]<=lo<=hi<=cfg["interval_limits"][1]))
    flags = [r["contained"] for r in effects if r["endpoint"] in cfg["joint_endpoints"]]
    joint = "INSUFFICIENT" if None in flags else "CRITERION_MET" if all(flags) else "CRITERION_NOT_MET"
    evidence.update(meal_periods=periods,meal_pk=pk,meal_pairs=pairs,meal_summary=summaries,
        meal_effects=effects,meal_decision=[dict(direction=cfg["direction"],joint=joint,
        clinical="CLINICAL_RELEVANCE_UNRESOLVED")])

def main():
    with open("docs/analysis_plan.json") as f:
        plan = json.load(f)
    with open("docs/meal.json") as f:
        cfg = json.load(f)
    evidence = {}
    solution = ddi(evidence,plan)
    meal(evidence,cfg)
    solution.update(task_id=plan["task_id"],benchmark_evidence=evidence,
        execution_metadata=dict(script_path="run_analysis.py",seed=plan["seed"],software_stack="Python 3.11+ and SciPy"),
        assumptions_and_deviations=[
          "Separate isolated doses with no carryover. Use assigned treatment, measured elapsed time and all unresolved observations.",
          "The DDI requires coverage through 24 h but uses the full observed AUClast. Omit BLQ after first quantification.",
          "M113 uses observed meal condition and local eligibility for summaries, complete pairs for inference and no BLQ imputation."],
        regulatory_conclusion="The DDI estimates victim exposure with versus without inhibitor without a BE threshold. "
           "The separate FED/FASTED criterion for AUCinf and Cmax gives "+evidence["meal_decision"][0]["joint"]+
           ". Clinical relevance remains unresolved. Neither dosing instructions nor formulation bioequivalence are established.")
    for path,data in [("solution.json",solution),("script_metrics.json",solution["metrics"])]:
        with open(path,"w") as f:
            json.dump(data,f,indent=2,allow_nan=False)
            f.write("\n")

if __name__=="__main__":
    main()
