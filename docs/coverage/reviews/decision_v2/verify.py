"""Check all six state-specific decision rows against the public-only reconstruction."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
TASKS = ("d4_tierc_110", "d8_tierc_200")


def states(root):
    for task in TASKS:
        bundle = root/task
        yield task[-3:]+"_baseline", ROOT/"tasks"/task
        for variant in sorted((bundle/"evaluator").iterdir()):
            yield task[-3:]+"_"+variant.name, variant


def compare(state, path, sealed):
    data = sealed[state]
    solution = json.loads((path/"grader/gold_solution/solution.json").read_text())
    tables = solution["benchmark_evidence"]
    scope, = tables["decision_scope"]
    rows = {r["population"]: r for r in tables["decision_claims"]}
    assert len(rows) == len(tables["decision_claims"])
    if state.startswith("110"):
        assert rows.keys()=={"MILD", "MODERATE", "SEVERE"}
        for group, row in rows.items():
            r, ref = data[group], data["NORMAL"]
            assert row["source"] == "renal_missingness_bounds."+group
            assert (row["n"],row["total"],row["reference_n"],row["reference_total"]) == (
                r["observed"], r["dosed"], ref["observed"], ref["dosed"])
            assert (row["unit"],row["uncertainty"]) == ("ratio","MISSINGNESS_RANGE")
            for a,b in [("estimate","ratio"),("lower","lower"),("upper","upper"),("equality_factor","f")]:
                assert abs(row[a]-r[b]) < 1e-9
        direction = "EQUALITY_WITHIN_BOUNDS" if data["SEVERE"]["f"]<=2 else "ABOVE_REFERENCE_THROUGHOUT"
        assert scope == dict(source="renal_missingness_bounds.SEVERE", direction=direction,
                             inference="OBSERVED_ONLY", dose_advice="NO_CLINICAL_TARGET")
    else:
        assert rows.keys()=={"100mg","150mg"}
        for dose,row in rows.items():
            mg = dose[:-2]
            r = data["direct"+mg]
            assert (row["source"],row["unit"])==("scenario_dose_support."+mg,"%")
            assert (row["n"],row["total"],row["hits"])==(r["eligible"],r["assigned"],r["hits"])
            assert row["uncertainty"] == ("EXACT_95" if r["eligible"] else "NO_ELIGIBLE")
            assert (row["minimum_hits"],row["additional_hits"])==(r["minimum_hits"],r["additional_hits"])
            for k,v in zip(("estimate","lower","upper"), [r["observed_pct"],*(r["exact_pct"] or [None,None])]):
                assert row[k] is None if v is None else abs(row[k]-v) < 1e-9
        mean = scope.pop("mean_auc")
        assert mean is None if data["mean150"] is None else abs(mean-data["mean150"])<1e-8
        assert scope == dict(source="trial_exposure.150",population="150mg", unit="ng*h/mL",
                             projection="CONDITIONAL_MEAN_ONLY" if data["bridge_support"] else "WITHHOLD",
                             donors=data["donors150"], inference="NO_EFFICACY_VERDICT",
                             direct_supported=False, selection_supported=data["selection_supported"])
        assert tables["trial_support"][0]["outcome_support"]==data["outcome_support"]
    assert len(solution["regulatory_conclusion"].split())<=120


if __name__=="__main__":
    sealed=json.loads((HERE/"sealed.json").read_text())
    paths=dict(states(Path(sys.argv[1])))
    assert paths.keys()==sealed.keys() and len(paths)==6
    for name,path in paths.items():
        compare(name,path,sealed)
        print(name,"OK")
