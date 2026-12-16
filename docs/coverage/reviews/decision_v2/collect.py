"""Execute reviewed archived entries only. Capture revised conclusions from actual transfer runs."""
from pathlib import Path
import json
import sys
from unittest.mock import patch
from harness import catalog_transfer
from harness.scorers import regulatory_grader
from harness.decision_review import prepare, read

HERE = Path(__file__).resolve().parent


def collect(root, task):
    bundle = root / task
    sub = HERE / task[-3:]
    docs = {}
    original = regulatory_grader._replay_analysis

    def capture(folder, *args, **kwargs):
        solution, metrics = original(folder,*args,**kwargs)
        state = "baseline" if folder.name == task else folder.name
        docs[state] = solution
        return solution, metrics

    with patch.object(regulatory_grader,"_replay_analysis",capture):
        result = catalog_transfer.grade(catalog_transfer.ROOT,bundle,sub)
    summary = {k:v for k,v in result.items() if k not in ("baseline","variants")}
    for state, report in {"baseline":result["baseline"], **result["variants"]}.items():
        detail=report["details"]
        row = dict(score=report["final_score"],gates=report["hard_gates_triggered"],
                   failures=report["failure_classes"],replay=detail.get("replay_status"),
                   issues={k:v for k,v in detail.get("evidence_checks",{}).items() if v["status"]!="PASS"})
        if state in docs:
            folder = bundle/"evaluator"/state
            if state=="baseline":
                folder=catalog_transfer.ROOT/"tasks"/task
                assert read(sub/"solution.json")["regulatory_conclusion"]==docs[state]["regulatory_conclusion"]
            _,row["receipt"]=prepare(folder,docs[state])
            row["memo"]=docs[state]["regulatory_conclusion"]
            packet,_ = prepare(folder,docs[state])
            if "simulated_counts_per_20000" in packet:
                row["simulated_counts_per_20000"]=packet["simulated_counts_per_20000"]
        summary[state]=row
    for key in ("baseline",*catalog_transfer.CHANGES[task]):
        if key in summary:
            print(key,summary[key]["score"],summary[key]["gates"],list(summary[key]["issues"]))
    return summary


if __name__=="__main__":
    path,task,destination=sys.argv[1:]
    Path(destination).write_text(json.dumps(collect(Path(path),task),indent=2)+"\n")
