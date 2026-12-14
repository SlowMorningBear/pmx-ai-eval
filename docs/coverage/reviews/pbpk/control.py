"""Run a mass consistency negative control on archived PBPK solution rows."""
import json
from copy import deepcopy
from pathlib import Path

from harness.scorers.evidence import _score_rows


def probe(task):
    grader = task/"grader"
    truth = json.loads((grader/"ground_truth.json").read_text())
    gold = json.loads((grader/"gold_solution/solution.json").read_text())
    rows = gold["benchmark_evidence"]["model_prediction"]
    group, = [dict(r,rows=rows) for r in truth["evidence_rubric"]["groups"] if r["id"]=="model_prediction"]
    submitted = deepcopy(rows)
    errors = []
    for r in submitted:
        if r["scenario_id"]=="HOLDOUT_01":
            r["muscle_mg"] *= 1.02
            amount = sum(r[k+"_mg"] for k in ("gut","blood","liver","muscle","metabolized","fecal"))
            errors.append(abs(amount+r.get("bile_mg",0)-r["dose_to_date_mg"]))
    credit, detail = _score_rows(group,submitted)
    return dict(task=task.name, max_mass_gap_mg=max(errors), credit=credit, status=detail["status"])


if __name__=="__main__":
    print(json.dumps([probe(Path("tasks")/f"d7_tierc_{i}") for i in [179,180]], indent=2))
