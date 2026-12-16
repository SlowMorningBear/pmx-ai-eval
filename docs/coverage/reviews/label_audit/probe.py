"""One wrong, admissible primary signal in every case offering an alternative."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from harness.bank_coverage import PRIMARY
from harness.scorers.regulatory_grader import grade_workspace
from harness.scorers.contracts import canonical_metric


def inspect_case(task):
    def read(path):
        return json.loads((task/path).read_text())
    truth=read("grader/ground_truth.json")
    name=task.name
    domain=truth["domain"]
    key=PRIMARY[domain][2]
    actual=truth["expected_metrics"][key]
    field=read("solution_schema.json")["properties"]["metrics"]["properties"][key]
    row=dict(task=name,domain=domain,signal=key,correct=actual)
    if not isinstance(actual,str):
        assert domain in ("D1","D3")
        return dict(row,kind="count")
    options=list(dict.fromkeys(canonical_metric(key,v) for v in field["enum"] if v is not None))
    assert actual in options
    row.update(choices=len(options))
    if len(options)==1:
        assert len(field["enum"])==1
        return dict(row,kind="fixed")
    wrong=options[(options.index(actual)+1)%len(options)]
    if domain=="D5":
        wrong=("BE_CRITERIA_NOT_ESTABLISHED" if actual=="MEETS_PRESPECIFIED_BE_CRITERIA"
               else "MEETS_PRESPECIFIED_BE_CRITERIA")
    assert wrong!=actual and wrong in field["enum"]
    gold=task/"grader/gold_solution"
    answer=read("grader/gold_solution/solution.json")
    answer["metrics"][key]=wrong
    patch=f"""
import json
from pathlib import Path
for filename in ("solution.json","script_metrics.json"):
    path=Path(__file__).with_name(filename)
    payload=json.loads(path.read_text())
    target=payload["metrics"] if filename=="solution.json" else payload
    target[{key!r}]={wrong!r}
    path.write_text(json.dumps(payload,allow_nan=False))
"""
    with TemporaryDirectory() as path:
        folder=Path(path)
        script=(gold/"run_analysis.py").read_text()+patch
        (folder/"run_analysis.py").write_text(script)
        payload=json.dumps(answer,allow_nan=False)
        (folder/"solution.json").write_text(payload)
        report=grade_workspace(task,folder,True,rubric_version=3)
    details=report["details"]
    assert details["replay_status"]=="completed" and details["metric_checks"][key]["status"]=="FAIL"
    failed={k:v["credit"] for k,v in details["evidence_checks"].items() if v["status"]!="PASS"}
    return dict(row,kind="perturbed",wrong=wrong,score=report["final_score"],groups=failed,
                gates=report["hard_gates_triggered"],failures=report["failure_classes"],
                script_sha256=sha256(script.encode()).hexdigest(),solution_sha256=sha256(payload.encode()).hexdigest())


if __name__=="__main__":
    tasks=sorted(p.parent for p in Path("tasks").glob("*/task.yaml"))
    assert len(tasks)==200
    with ProcessPoolExecutor(max_workers=2) as pool:
        for record in pool.map(inspect_case,tasks):
            print(json.dumps(record),flush=True)
