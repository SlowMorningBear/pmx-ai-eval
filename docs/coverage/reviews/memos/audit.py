"""Independent decision evidence for four fixed pilot packets. No task writes."""
import json
import math
import shutil
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import beta, norm

HERE = Path(__file__).resolve().parent
TASKS = HERE.parents[3] / "tasks"
CASES = ("d4_tierc_110", "d8_tierc_200")
# Reuse the independent 054 audit integrator, outside the scoring code.
integrate = import_module("docs.coverage.reviews.054.support").integrate


def profiles(task):
    data = task / "data"
    keys = ["USUBJID", "PERIOD"]
    ledger = pd.read_csv(data / "assignment.csv").merge(
        pd.read_csv(data / "administration.csv"), on=keys, validate="1:1", how="outer")
    ledger = ledger[(ledger.PERIOD == 1) & (ledger.ANALYSIS_COHORT == "PK_COHORT")]
    assert ledger.ADMINISTERED_DOSE_MG.gt(0).all() and ledger.DOSE_START_H.eq(0).all()
    raw = pd.read_csv(next(data.glob("raw_edc_extract.csv*")), low_memory=False).rename(columns={
        "Subj_Identifier": "USUBJID", "Period_Num": "PERIOD", "Nom_Hr": "NOMTIME"})
    obs = raw[raw.Ev_Flag == 0].merge(ledger[keys], on=keys, validate="m:1")
    obs = obs.merge(pd.read_csv(data / "sample_adjudication.csv"),
                    on=keys+["NOMTIME"], how="left", validate="m:1")
    obs = obs[obs.DECISION != "EXCLUDE_SAMPLE"]
    groups = obs.groupby("USUBJID")
    frame = ledger.set_index("USUBJID")
    frame["auc"] = pd.Series({sid: integrate(g) for sid, g in groups})
    if "ORGAN_GROUP" in obs:
        assert groups.ORGAN_GROUP.nunique().eq(1).all()
        frame["renal"] = groups.ORGAN_GROUP.first()
    return frame, obs


def renal(frame):
    results = {}
    for name, g in frame.groupby("renal"):
        x = (g.auc / g.ADMINISTERED_DOSE_MG).dropna()
        results[name] = dict(assigned=len(g), n=len(x), gm=float(np.exp(np.log(x).mean())))
    ref = results["NORMAL"]
    for name, row in results.items():
        if name != "NORMAL":
            ratio = row["gm"] / ref["gm"]
            # Each imputed value shifts the group mean on the log scale by +/- log(2)/N.
            factor = 2**(2-row["n"]/row["assigned"]-ref["n"]/ref["assigned"])
            row.update(ratio=ratio, low=ratio/factor, high=ratio*factor)
    return results


def oral(frame, task):
    results = {}
    for mg in (100, 150):
        g = frame[frame.PRESCRIBED_DOSE_MG == mg]
        matched = (g.ADMINISTERED_DOSE_MG-mg).abs() <= .01
        x = g.auc[matched].dropna()
        n, k = len(x), int((x >= 12000).sum())
        row = dict(assigned=len(g), n=n, hits=k, pct=None, low=None, high=None)
        if n:
            row.update(pct=100*k/n, low=100*beta.ppf(.025, k, n-k+1) if k else 0.,
                       high=100*beta.ppf(.975, k+1, n-k) if k < n else 100.)
        results[str(mg)] = row
        if mg == 100:
            donors = x
    panel = pd.read_csv(task / "data/trial/crossover.csv")
    cal = panel.split == "calibration"
    assert panel.subject.is_unique and panel.ref_mg.eq(100).all()
    assert panel.groupby(["split", "test_mg"]).size().to_dict() == {
        ("calibration", 75): 120, ("calibration", 125): 120, ("validation", 150): 160}
    logdose = np.log(panel.test_mg/100)
    logratio = np.log(panel.test_auc_h_ng_ml/panel.ref_auc_h_ng_ml)
    slope = (logdose[cal] @ logratio[cal]) / (logdose[cal] @ logdose[cal])
    errors = logratio - slope*logdose
    sd = np.linalg.norm(errors[cal])/math.sqrt(cal.sum()-1)
    valid = errors[~cal]
    coverage = (valid.abs() <= norm.ppf(.95)*sd).mean()
    bounds = panel.ref_auc_h_ng_ml[cal].agg(["min", "max"])
    overlap = donors[donors.between(*bounds)]
    passed = bool(slope > 0 and sd > 0 and abs(valid.mean()) <= .05 and
                  np.mean(valid**2) <= .22**2 and .80 <= coverage <= .98 and
                  len(overlap) >= max(100, .90*len(donors)))
    results["bridge"] = dict(passed=passed, bias=valid.mean(), n=len(overlap) if passed else 0,
                             mean=overlap.mean()*math.exp(math.log(1.5)*slope+.5*sd**2) if passed else None)
    return results


def check(task, revised):
    frame, _ = profiles(task)
    is_renal = task.name == CASES[0]
    result = renal(frame) if is_renal else oral(frame, task)
    if revised:
        from synthetic_factory.expanded_workflow import evaluate_expanded_task
        answer = evaluate_expanded_task(task)
    else:
        answer = json.loads((task / "grader/gold_solution/solution.json").read_text())
    e, m = answer["benchmark_evidence"], answer["metrics"]
    assert frame.auc.notna().to_dict() == {r["usubjid"]: r["eligible_window_auc"]
                                         for r in e["window_analysis_set"]}
    if is_renal:
        assert m["dose_decision"] == "NO_CLINICAL_TARGET_PRESPECIFIED"
        for r in e["special_population_exposure"]:
            row = result[r["stratum"]]
            assert (row["n"], row["assigned"]) == (r["evaluable_subjects"], r["assigned_subjects"])
            assert abs(row["gm"] - r["gmean_auc_window_per_mg"]) < 5.1e-7
        for r in e["renal_missingness_bounds"]:
            name = r["stratum"]
            row = result[name]
            assert abs(row["ratio"]-m[name.lower()+"_to_normal_auc_window_per_mg_ratio"]) < 5.1e-7
            np.testing.assert_allclose([row["low"], row["high"]], [r["ratio_lower"], r["ratio_upper"]], rtol=1e-9)
    else:
        assert m["attainment_decision"] == "NO_SUPPORTED_DOSE" and m["selected_scenario_dose"] is None
        for i, r in enumerate(e["scenario_dose_support"], 1):
            row = result[str(int(r["dose_level"]))]
            assert (row["assigned"], row["n"], row["hits"]) == (
                r["assigned_subjects"], r["eligible_subjects"], r["observed_attainers"])
            for key, field in zip(("pct", "low", "high"), ("observed_attainment_pct",
                                  "cohort_exact_ci95_lower_pct", "cohort_exact_ci95_upper_pct")):
                actual = m[f"candidate_{i}_{field}"]
                assert actual is None if row[key] is None else math.isclose(actual, row[key])
        b = result["bridge"]
        assert b["passed"] == e["trial_support"][0]["bridge_support"]
        proj = next(r for r in e["trial_exposure"] if r["mg"] == 150)
        assert b["n"] == proj["count"]
        assert proj["mean_auc"] is None if not b["passed"] else math.isclose(b["mean"], proj["mean_auc"])
    return result


def original_contract(payload):
    """Recreate the byte-locked v1 contract without the later catalog review."""
    doc = json.loads(payload)
    if doc.get("decision_review") != "claims_v2":
        return payload
    del doc["decision_review"]
    for name in ("decision_claims", "decision_scope"):
        del doc["sections"][name]
    return (json.dumps(doc, indent=2) + "\n").encode()


def stage(task, state):
    """Export only public study inputs. Revised packets are built in fresh folders."""
    from synthetic_factory.trial_controls import revise_trial
    label = state[:3]
    source = TASKS / next(case for case in CASES if case.endswith(label))
    task.mkdir(parents=True)
    for folder in ("docs", "data"):
        shutil.copytree(source / folder, task / folder)
    contract = task / "docs/evaluation_contract.json"
    contract.write_bytes(original_contract(contract.read_bytes()))
    if not state.endswith("R"):
        return
    if label == "110":
        frame, obs = profiles(task)
        sid = min(frame.index[(frame.renal == "SEVERE") & frame.auc.notna()])
        dropped = obs[(obs.USUBJID == sid) & (obs.Act_Time_hr >= 24)]
        path = task / "data/sample_adjudication.csv"
        added = dropped[["USUBJID", "PERIOD", "NOMTIME"]].drop_duplicates().assign(
            DECISION="EXCLUDE_SAMPLE", SOURCE="PILOT", REASON="Specimen identity withdrawn.")
        added.to_csv(path, mode="a", index=False, header=False)
        return dict(subject=sid, nominal_h=added.NOMTIME.tolist())
    else:
        revise_trial(task / "data/trial", "inflate_validation")


def audit():
    results = {}
    for case in CASES:
        source = TASKS / case
        label = case[-3:]
        results[label] = check(source, False)
        with TemporaryDirectory() as tmp:
            task = Path(tmp) / case
            change = stage(task, label+"R")
            if change:
                results["withdrawn"] = change
            results[label+"R"] = check(task, True)
    assert results["110R"]["SEVERE"]["n"] == results["110"]["SEVERE"]["n"]-1
    assert results["200"]["bridge"]["passed"] and not results["200R"]["bridge"]["passed"]
    return results


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
