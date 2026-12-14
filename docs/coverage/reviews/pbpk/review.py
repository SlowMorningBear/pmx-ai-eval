"""Compare both corrected forecasts and archived initial answers with independent ensembles."""
from pathlib import Path
import json
import pandas as pd

from synthetic_factory.release_pbpk import evaluate_pbpk_substudy
from harness.scorers.evidence import _score_rows

HERE = Path(__file__).resolve().parent


def compare(case):
    folder = Path("tasks") / f"d7_tierc_{case}"
    plan = json.loads((folder/"docs/model_plan.json").read_text())
    source = {k:pd.read_csv(folder/"data/model"/k, float_precision="round_trip") for k in plan["source_files"]}
    gold = json.loads((folder/"grader/gold_solution/solution.json").read_text())["benchmark_evidence"]
    independent = json.loads((HERE/"independent"/f"ensemble_{case}.json").read_text())
    if case==179:
        table = source["pbpk_physiology.csv"]
        mask = table.scenario_id.eq("HOLDOUT_02") & table.parameter.eq("liver_partition")
        field, value = "value", 1.9
    else:
        table = source["pbpk_events.csv"]
        mask = table.source_id.eq("HOLDOUT_02-MEAL02")
        field, value = "actual_time_h", 16.25
    assert mask.sum()==1 and table.loc[mask,field].isna().all()
    table.loc[mask,field] = value
    new = json.loads(json.dumps(evaluate_pbpk_substudy(plan,source),allow_nan=False))
    assert [r for r in gold["model_scope"] if r["scenario_id"]=="HOLDOUT_02"][0]["status"]=="PREDICTION_UNSUPPORTED"
    for r in gold["model_prediction"]:
        if r["scenario_id"]=="HOLDOUT_02":
            assert all(r[k] is None for k in r.keys()-{"scenario_id","time_h"})
    results = {}
    for name in ("model_fit","model_prediction","model_events"):
        if name not in plan["model_sections"]:
            continue
        group = dict(plan["model_sections"][name],id=name,rows=new[name])
        for candidate in (independent[name],gold[name]):
            if candidate is gold[name] and name!="model_fit":
                candidate = [row for row in candidate if row["scenario_id"]=="HOLDOUT_01"]
                group = dict(group,rows=[r for r in new[name] if r["scenario_id"]=="HOLDOUT_01"])
            fraction, detail = _score_rows(group,candidate)
            assert fraction==1, (case, name, detail)
        errors = {}
        def key(row):
            return tuple(row[field] for field in group["keys"])
        targets = {key(r):r for r in new[name]}
        for r in independent[name]:
            assert r.keys()==targets[key(r)].keys()
            for k in r.keys()-set(group["keys"]):
                if r[k] is None:
                    assert targets[key(r)][k] is None
                    continue
                errors[k] = max(errors.get(k,0),abs(r[k]-targets[key(r)][k]))
        results[name]=dict(rows=len(new[name]), max_absolute_errors=dict(sorted(errors.items())))
    for rows in (independent["model_prediction"], new["model_prediction"]):
        assert max(abs(r["mass_residual_mg"]) for r in rows)<1e-5
    return results


if __name__=="__main__":
    print(json.dumps({str(i):compare(i) for i in (179,180)}, indent=2))
