"""Feasibility audit before specifying any new exposure target or similarity criterion."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from docs.coverage.reviews.memos.audit import profiles

CASES = ("d4_tierc_105", "d4_tierc_107")


def assess(task):
    plan = json.loads((task/"docs/analysis_plan.json").read_text())
    gold = json.loads((task/"grader/gold_solution/solution.json").read_text())
    people, obs = profiles(task)
    fields = ["PED_COHORT", "BodyWt_kg", "PMA_WKS", "Age_Yrs", "Sex_Code"]
    raw = pd.read_csv(task/plan["primary_data"]).rename(columns={"Subj_Identifier": "USUBJID"})
    g = raw.groupby("USUBJID")
    assert (g[fields].nunique() == 1).all().all()
    assert people.index.is_unique and set(people.index) == set(g.groups)
    people = people.join(g[fields].first())
    dose = people.PRESCRIBED_DOSE_MG
    assert dose.eq((people.BodyWt_kg*100/70).clip(upper=100).round(3)).all()
    adult = people.PED_COHORT.eq("ADULT_REF")
    assert adult.equals(people.Age_Yrs.ge(18))
    norm = people.auc / people.ADMINISTERED_DOSE_MG
    result = gold["metrics"]
    assert int(norm[adult].count()) == result["n_adult_evaluable"]
    assert int(norm[~adult].count()) == result["n_pediatric_evaluable"]
    ratio = np.exp(np.log(norm[~adult]).mean()-np.log(norm[adult]).mean())
    assert abs(ratio-result["pediatric_to_adult_auc_window_per_mg_ratio"]) < 1e-6
    early = (.25, 4.) if plan["route"] == "ORAL" else (.75, 2.)
    positive = obs[(obs.LLOQ_Flag_Raw == 0) & (pd.to_numeric(obs.CONC_ng_mL, errors="coerce") > 0)]
    for label, bounds in [("early", early), ("late", (8., 24.))]:
        covered = positive[positive.Act_Time_hr.between(*bounds)].USUBJID
        people[label] = people.index.isin(covered)
    people["matched"] = people.ADMINISTERED_DOSE_MG.eq(dose)
    people["usable"] = people.auc.notna() & people.matched & people.early & people.late
    people["stratum"] = people.PED_COHORT.mask(adult & dose.ne(100), "ADULT_OTHER")
    strata = {}
    for label, cohort in people.groupby("stratum"):
        z = np.log(cohort.auc[cohort.usable])
        n = len(z)
        strata[label] = dict(assigned=len(cohort), female=int(cohort.Sex_Code.eq("F").sum()),
                             evaluable_window=int(cohort.auc.notna().sum()), matched=int(cohort.matched.sum()),
                             early=int(cohort.early.sum()), late=int(cohort.late.sum()), usable=n,
                             fraction=n/len(cohort), gm_auc=float(np.exp(z.mean())) if n else None,
                             gm_ci90_fold=float(np.exp(t.ppf(.95,n-1)*z.std()/np.sqrt(n))) if n>1 else None,
                             age=[cohort.Age_Yrs.min(), cohort.Age_Yrs.max()],
                             weight=[cohort.BodyWt_kg.min(), cohort.BodyWt_kg.max()])
    return dict(route=plan["route"], observations=int((raw.Ev_Flag == 0).sum()),
                adjudicated=int((raw.Ev_Flag == 0).sum()-len(obs)), n_assigned=len(people),
                primary_ratio_per_mg=ratio, early=early, late=[8., 24.], strata=strata)


if __name__ == "__main__":
    print(json.dumps({name: assess(Path("tasks")/name) for name in CASES}, indent=2, allow_nan=False))
