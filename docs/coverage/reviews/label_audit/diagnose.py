"""Regrade the fixed perturbations and compare the new diagnostics with the frozen receipts."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
from unittest.mock import patch
import probe
from harness.primary_signals import summarize

def collect(record):
    name=record["task"]
    report=[]
    original=probe.grade_workspace
    def capture(*a,**kw):
        result=original(*a,**kw)
        report.append(result)
        return result
    with patch.object(probe,"grade_workspace",capture):
        new=probe.inspect_case(Path("tasks")/name)
    assert new==record,name
    result,=report
    return result

if __name__=="__main__":
    path=Path(__file__).with_name("results.jsonl")
    records=[json.loads(s) for s in path.read_text().splitlines()]
    with ProcessPoolExecutor(max_workers=2) as pool:
        reports=list(pool.map(collect,[r for r in records if r["kind"]=="perturbed"]))
    summary=summarize(Path.cwd(),reports)
    assert summary["choices"]["mismatched"]==64 and len(summary["mismatches_at_least_95"])==61
    print(json.dumps(summary,indent=2))
