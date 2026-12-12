"""Independent source and exposure audit of the published isolated occasions."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import exprel

HERE = Path(__file__).resolve().parent
TASK = HERE.parents[3]/"tasks/d2_tierc_054"


def integrate(profile):
    y = pd.to_numeric(profile.CONC_ng_mL.where(profile.LLOQ_Flag_Raw == 0))
    time = profile.Act_Time_hr
    first = time[(time > 0) & (y > 0)].min()
    assert first > 0
    y = y.mask((profile.LLOQ_Flag_Raw == 1) & (time < first), 0)
    points = y.dropna().groupby(time).mean()
    assert points.index.min() == 0
    if points[points > 0].index.max() < 24:
        return None
    total = 0.
    samples = list(points.items())
    for (start, left), (end, right) in zip(samples, samples[1:]):
        span = min(end, 24)-start
        fraction = span/(end-start)
        if 0 < right < left:
            total += span*left*exprel(fraction*np.log(right/left))
        else:
            total += span*(left+.5*fraction*(right-left))
        if end >= 24:
            return total


def audit():
    data = TASK/"data"
    keys = ["USUBJID", "PERIOD"]
    doses = pd.read_csv(data/"administration.csv")
    assigned = pd.read_csv(data/"assignment.csv")
    ledger = assigned.merge(doses, on=keys, validate="1:1", how="outer")
    raw = pd.read_csv(data/"raw_edc_extract.csv.gz", low_memory=False).rename(
        columns={"Subj_Identifier": "USUBJID", "Period_Num": "PERIOD", "Nom_Hr": "NOMTIME"})
    assert ledger.ANALYSIS_COHORT.eq("PK_COHORT").all() and ledger.PRESCRIBED_DOSE_MG.eq(100).all()
    assert (ledger.DOSE_START_H == (ledger.PERIOD-1)*336).all()
    events = raw[raw.Ev_Flag == 1][keys]
    missing = ledger.merge(events, on=keys, how="outer", indicator=True, validate="1:1")
    assert not missing._merge.eq("right_only").any()
    missing = missing[missing._merge == "left_only"]
    obs = raw[raw.Ev_Flag == 0].merge(assigned[keys+["ASSIGNED_TREATMENT"]], on=keys, validate="m:1")
    assert len(obs)+len(events) == len(raw)
    excluded = pd.read_csv(data/"sample_adjudication.csv")
    obs = obs.merge(excluded, on=keys+["NOMTIME"], how="left", validate="m:1")
    drops = obs.DECISION.eq("EXCLUDE_SAMPLE")
    assert drops.sum() == len(excluded)
    first = obs[(obs.PERIOD == 1) & ~drops]
    amount = doses[doses.PERIOD == 1].set_index("USUBJID").ADMINISTERED_DOSE_MG
    auc, covariates = {}, []
    for subject, group in first.groupby("USUBJID"):
        value = integrate(group)
        if value is not None:
            auc[subject] = value
            covariates.append([group.BodyWt_kg.iloc[0], group.CrCL_mL_min.iloc[0]])
    wt, renal = np.log(np.array(covariates)/[70, 90]).T
    x = np.column_stack([np.ones(len(wt)), wt, renal])
    dose = amount.loc[list(auc)].to_numpy()
    y = np.log(np.array(list(auc.values()))/dose)
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    summary = dict(rows=len(raw), assignments=len(ledger), subjects=ledger.USUBJID.nunique(),
                   dose_events=len(events), absent_edc_events=len(missing),
                   subjects_with_absent_events=missing.USUBJID.nunique(),
                   observations=len(obs), discrepancies=int((obs.Trt_Arm_Raw != obs.ASSIGNED_TREATMENT).sum()),
                   modifications=int((ledger.ADMINISTERED_DOSE_MG != 100).sum()), exclusions=int(drops.sum()),
                   predose_positive=int(((first.NOMTIME == 0) & (pd.to_numeric(
                       first.CONC_ng_mL, errors="coerce") > 0)).sum()),
                   density=first.groupby("PK_DENSITY").USUBJID.nunique().to_dict(),
                   coverage=len(auc), matched=int((dose == 100).sum()), geometric_mean=np.exp(y.mean()),
                   matched_mean=np.exp(y[dose == 100].mean()), log_weight=beta[1], log_renal=beta[2],
                   rmse=np.sqrt(np.mean((x@beta-y)**2)))
    return summary, auc


def verify():
    report, auc = audit()
    blind = json.loads((HERE/"blind/screen.json").read_bytes())
    gold = json.loads((TASK/"grader/gold_solution/solution.json").read_bytes())
    evidence = gold["benchmark_evidence"]
    alternate = {k: v[0] for k, v in blind["by_usubjid"].items() if v[0] is not None}
    mask = {r["usubjid"]: r["eligible_window_auc"] for r in evidence["window_analysis_set"]}
    assert mask.keys() == blind["by_usubjid"].keys()
    assert auc.keys() == alternate.keys() == {k for k, flag in mask.items() if flag}
    report["max_abs_auc_difference"] = max(abs(value-alternate[k]) for k, value in auc.items())
    assert report["max_abs_auc_difference"] < 1e-7
    for name, value in blind["metrics"].items():
        expected = gold["metrics"][name]
        if isinstance(value, str):
            assert expected == value
        else:
            assert abs(value-expected) < .00000051
    sensitivity = evidence["dose_match_sensitivity"][0]
    assert report["matched"] == sensitivity["n_dose_matched"]
    assert abs(report["matched_mean"]-sensitivity["dose_matched_gmean_auc_per_mg"]) < .00000051
    for name, value in blind["covariate_screen_fit"][0].items():
        expected = evidence["covariate_screen_fit"][0][name]
        assert value == expected or abs(value-expected) < 1e-10
    operations = gold["operations_review"]
    for key, metric in (("modifications", "n_documented_dose_modifications"),
                        ("exclusions", "n_confirmed_samples_excluded"),
                        ("coverage", "n_primary_evaluable_first_period_auc_window"),
                        ("discrepancies", "n_assigned_treatment_discrepancies")):
        assert report[key] == operations[metric]
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
