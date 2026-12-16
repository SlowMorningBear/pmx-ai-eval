"""Controlled baseline errors repeated by the executable. Isolate ledger and scope credit."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import shutil
from harness.scorers.regulatory_grader import grade_workspace
from docs.coverage.reviews.decision_v2.verify import HERE, ROOT, TASKS

CHANGES = {
    "110": {
        "ignore_missing_normals": """
r = next(x for x in tables['decision_claims'] if x['population']=='SEVERE')
r['equality_factor'] = r['estimate']**(r['total']/(r['total']-r['n']))
""",
        "claim_causality": "tables['decision_scope'][0]['inference']='CAUSAL_EFFECT'",
    },
    "200": {
        "use_point_estimate": """
r = next(x for x in tables['decision_claims'] if x['population']=='100mg')
r['minimum_hits']=math.ceil(.90*r['n'])
r['additional_hits']=r['minimum_hits']-r['hits']
""",
        "claim_efficacy": "tables['decision_scope'][0]['inference']='EFFECTIVE'",
    },
}


def controls():
    results = {}
    for task in TASKS:
        for label,edit in CHANGES[task[-3:]].items():
            with TemporaryDirectory() as tmp:
                folder = Path(tmp)
                original = HERE / task[-3:]
                program = (original/"run_analysis.py").read_text()
                # Fixed evaluator-authored statements are applied after the actual analysis.
                patch = ("\nimport json, math\nfrom pathlib import Path\n"
                         "delivery = Path(__file__).with_name('solution.json')\n"
                         "out=json.loads(delivery.read_text())\ntables=out['benchmark_evidence']\n"
                         +edit+"\ndelivery.write_text(json.dumps(out,allow_nan=False))\n")
                (folder/"run_analysis.py").write_text(program+patch)
                shutil.copy2(original/"solution.json",folder)
                # Prepare the identical delivered edit without executing any candidate program here.
                data=json.loads((folder/"solution.json").read_text())
                tables=data["benchmark_evidence"]
                if label=="ignore_missing_normals":
                    row=next(x for x in tables["decision_claims"] if x["population"]=="SEVERE")
                    row["equality_factor"]=row["estimate"]**5
                elif label=="use_point_estimate":
                    row=next(x for x in tables["decision_claims"] if x["population"]=="100mg")
                    row.update(minimum_hits=569,additional_hits=159)
                else:
                    tables["decision_scope"][0]["inference"]="CAUSAL_EFFECT" if task.endswith("110") else "EFFECTIVE"
                (folder/"solution.json").write_text(json.dumps(data))
                report=grade_workspace(ROOT/"tasks"/task,folder,execute_script=True,rubric_version=3)
                failed={k:v["credit"] for k,v in report["details"]["evidence_checks"].items() if v["status"]!="PASS"}
                assert not report["hard_gates_triggered"] and report["final_score"]<100
                assert list(failed)==["decision_scope" if label.startswith("claim_") else "decision_claims"]
                results[label]=dict(score=report["final_score"], credit=failed)
    return results


if __name__=="__main__":
    print(json.dumps(controls(),indent=2))
