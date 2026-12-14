"""Observed pediatric exposure and separately conditional IV scenario analysis."""
import json

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.stats import t

from synthetic_factory.reference_exposure import standardize_records, summarize_exposure


def _ped_data(root, plan, study):
    data = root/"data"
    if study == "HIST":
        raw = standardize_records(pd.read_csv(root/plan["primary_data"], low_memory=False))
        keys = ["USUBJID", "PERIOD"]
        people = pd.read_csv(data/"assignment.csv").merge(pd.read_csv(data/"administration.csv"),
                                                         on=keys, validate="1:1")
        cov = raw.groupby(keys, as_index=False)[["WT","PED_COHORT"]].first()
        people = people.merge(cov, on=keys, how="left", validate="1:1")
        people = people[people.PERIOD == 1].rename(columns=dict(USUBJID="subject", WT="kg",
            PED_COHORT="stratum", PRESCRIBED_DOSE_MG="prescribed", ADMINISTERED_DOSE_MG="actual"))
        people["stratum"] = people.stratum.replace({"ADULT_REF":"ADULT"})
        obs = raw[(raw.EVID == 0) & (raw.PERIOD == 1)].merge(
            pd.read_csv(data/"sample_adjudication.csv"), on=keys+["NOMTIME"], how="left", validate="m:1")
        obs = obs[obs.DECISION != "EXCLUDE_SAMPLE"].rename(columns={"USUBJID":"subject"})
    else:
        folder = data/"pediatric"
        people = pd.read_csv(folder/"subjects.csv").merge(pd.read_csv(folder/"administration.csv"),
            on="subject", how="outer", validate="1:1")
        obs = pd.read_csv(folder/"samples.csv").merge(pd.read_csv(folder/"adjudication.csv"),
            on="specimen", how="left", validate="1:1")
        obs = obs[obs.action != "EXCLUDE"].rename(columns=dict(actual_h="TIME", ng_ml="DV", blq="BLOQ"))
        if not people.route.eq(plan["route"]).all() or not people.stratum.eq(
                pd.cut(people.age_y, [0,2,12,18,np.inf], labels=["INFANT","CHILD","ADOLESCENT","ADULT"],
                       right=False)).all():
            raise ValueError("Pediatric source mismatch")
    if (people[["subject","kg","actual","prescribed","stratum"]].isna().any().any()
            or not people.subject.is_unique or not set(obs.subject) <= set(people.subject)
            or not people.prescribed.eq((people.kg*100/70).clip(upper=100).round(3)).all()):
        raise ValueError("Inconsistent assigned pediatric regimen")
    return people, {k:g for k,g in obs.groupby("subject")}


def _ped_individual(study, row, sample, cfg):
    available = sample is not None and len(sample) > 0
    early = late = False
    auc = None
    if available:
        observed = sample.loc[sample.BLOQ.eq(0) & sample.DV.gt(0),"TIME"]
        early = bool(observed.between(*cfg["early"]).any())
        late = bool(observed.between(*cfg["late"]).any())
        if (study == "HIST" or sample.TIME.eq(0).any()) and observed.ge(24).any():
            value = summarize_exposure(sample, 24, False)["AUC_FIXED"]
            if np.isfinite(value) and value > 0:
                auc = float(value)
    if row.stratum == "ADULT" and row.prescribed != cfg["cap_mg"]:
        reason = "OTHER_ADULT"
    elif not available:
        reason = "NO_SAMPLES"
    elif row.actual != row.prescribed:
        reason = "DOSE_CHANGE"
    elif auc is None:
        reason = "INCOMPLETE_AUC"
    elif not early:
        reason = "NO_EARLY"
    elif not late:
        reason = "NO_LATE"
    else:
        reason = "USABLE"
    return dict(study=study, subject=row.subject, stratum=row.stratum, kg=row.kg, prescribed=row.prescribed,
                actual=row.actual, auc=auc, early=early, late=late, usable=reason == "USABLE", reason=reason)


def _ped_compare(child, adult, cfg, released):
    a, x = child
    b, y = adult
    ratio = per_mg = low = high = stress_low = stress_high = None
    if len(x) and len(y):
        ratio = a["gm_auc"]/b["gm_auc"]
        per_mg = a["gm_per_mg"]/b["gm_per_mg"]
        small, large = cfg["missing_multipliers"]
        stress_low = ratio*small**(1-a["coverage"])/large**(1-b["coverage"])
        stress_high = ratio*large**(1-a["coverage"])/small**(1-b["coverage"])
    if min(len(x),len(y)) >= 2:
        vx, vy = np.var(x,ddof=1)/len(x), np.var(y,ddof=1)/len(y)
        if vx+vy > 0:
            df = (vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1))
            factor = float(np.exp(t.ppf((1+cfg["confidence"])/2,df)*np.sqrt(vx+vy)))
            low, high = ratio/factor, ratio*factor
    supported = False
    if not released:
        status = "NO_DOSSIER"
    elif not b["supported"]:
        status = "ADULT_UNSUPPORTED"
    elif not a["supported"]:
        status = "STRATUM_UNSUPPORTED"
    elif low is None:
        status = "NO_INTERVAL"
    else:
        supported = True
        left, right = cfg["matching_limits"]
        status = "MATCH_SHOWN" if left <= low and high <= right else "MATCH_NOT_SHOWN"
    base = dict(study=a["study"], stratum=a["stratum"])
    return (dict(base, ratio=ratio, per_mg=per_mg, lower=low, upper=high,
                 stress_low=stress_low, stress_high=stress_high),
            dict(base, status=status, target_ratio=ratio if supported else None, advice="NO_CLINICAL_RECOMMENDATION"))


def _ped_scenarios(people, adult, released, model):
    for row in people[people.stratum == "INFANT"].itertuples(index=False):
        valid = all(model[k][0] <= getattr(row,k) <= model[k][1] for k in ("age_y","kg","pma_weeks"))
        status = ("NO_DOSSIER" if not released else "ADULT_UNSUPPORTED" if not adult["supported"]
                  else "OUTSIDE_DOMAIN" if not valid else "CONDITIONAL")
        for tm in model["tm50_weeks"]:
            mat = auc = ratio = None
            if status == "CONDITIONAL":
                mat = 1/(1+(tm/row.pma_weeks)**model["hill"])
                size = row.kg/70
                cl, q = model["CL70"]*size**.75*mat, model["Q70"]*size**.75
                vc, vp = model["Vc70"]*size, model["Vp70"]*size
                # State is central mg, peripheral mg, integrated concentration, infusion mg/h.
                system = np.array([[-(cl+q)/vc, q/vp, 0, 1], [q/vc,-q/vp,0,0],
                                   [1000/vc,0,0,0], [0,0,0,0]])
                end = expm(system) @ [0,0,0,row.prescribed]
                end[3] = 0
                auc = float((expm(23*system) @ end)[2])
                ratio = auc/adult["gm_auc"]
            yield dict(subject=row.subject, tm50=tm, status=status, maturation=mat, auc=auc, ratio=ratio)


def pediatric_evidence(root, plan):
    cfg = json.loads((root/"docs/pediatric.json").read_text())
    path = root/"data/pediatric/adult_source.json"
    doc = json.loads(path.read_text()) if path.is_file() else {}
    valid = doc.get("released") is True and all(doc.get(k)==v for k,v in cfg["expected_source"].items())
    subjects, flow, estimates, decisions = [], [], [], []
    out = dict(ped_subjects=subjects,ped_flow=flow,ped_contrast=estimates,ped_decision=decisions)
    for study in ("HIST","NEW"):
        people, samples = _ped_data(root,plan,study)
        rows = [_ped_individual(study,r,samples.get(r.subject),cfg) for r in people.itertuples(index=False)]
        subjects.extend(rows)
        groups = {}
        for label in sorted(set(people.stratum)):
            group = [r for r in rows if r["stratum"]==label and r["reason"]!="OTHER_ADULT"]
            used = [r for r in group if r["usable"]]
            n = len(used)
            frac = n/len(group) if group else 0.
            x = np.log([r["auc"] for r in used])
            mg = np.log([r["actual"] for r in used])
            stats = dict(study=study, stratum=label, assigned=len(group), n=n, coverage=frac,
                         gm_auc=float(np.exp(x.mean())) if n else None,
                         gm_per_mg=float(np.exp((x-mg).mean())) if n else None,
                         supported=n >= cfg["min_count"] and frac >= cfg["min_fraction"])
            flow.append(stats)
            groups[label] = stats, x
        for label, group in groups.items():
            if label != "ADULT":
                comparison, decision = _ped_compare(group, groups["ADULT"], cfg, study=="NEW" and valid)
                estimates.append(comparison)
                decisions.append(decision)
        if study=="NEW" and "iv_model" in cfg:
            out["ped_projection"] = list(_ped_scenarios(people,groups["ADULT"][0],valid,cfg["iv_model"]))
    return out
