"""Reconcile actual grader behavior with group-weight predictions, retaining all tasks."""
from collections import Counter
import json
from pathlib import Path
import sys

from predict import TASKS, predict


def verify(path):
    expected = {d.name:predict(d) for d in TASKS.glob("d*_*")}
    records=[json.loads(r) for r in path.read_text().splitlines()]
    assert len(records)==len(expected)==len(set(r["task"] for r in records))==200
    for r in records:
        assert expected[r["task"]]==dict(kind=r["kind"],score=r.get("score")),r["task"]
        if r["kind"]=="perturbed":
            assert r["wrong"]!=r["correct"] and r["score"]<100
            truth = json.loads((TASKS/r["task"]/"grader/ground_truth.json").read_text())
            group, = [g for g in truth["evidence_rubric"]["groups"] if r["signal"] in g.get("metrics",[])]
            assert not r["gates"] and set(r["groups"])=={group["id"]}
            assert set(r["failures"])=={"EVIDENCE_DISAGREEMENT","REGULATORY_METHOD_VIOLATION"}
    print(dict(Counter(x["kind"] for x in records)))
    for d in ("D5","D7","D8","all"):
        scores=[x["score"] for x in records if x["kind"]=="perturbed" and d in (x["domain"],"all")]
        print(d,len(scores),min(scores),max(scores),sum(v>=95 for v in scores),sum(v>=99 for v in scores))


if __name__=="__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("results.jsonl"))
