"""Reproduce paired workflow qualifications using only the reviewed submissions."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil

from harness.catalog_transfer import ROOT, RENAL, TRIAL, grade, prepare

HERE = Path(__file__).resolve().parent


def summary(result):
    out = dict(task=result["task_id"], status=result["status"],
               script=result.get("script_sha256"), helpers=result.get("supporting_code_sha256", {}),
               fingerprint=result["baseline_sha256"],
               qualification=result["decision_evidence_qualification"])
    for state, report in {"baseline": result["baseline"], **result["variants"]}.items():
        detail = report["details"]
        out[state] = dict(score=report["final_score"], gates=report["hard_gates_triggered"],
                          failures=report["failure_classes"], replay=detail.get("replay_status"),
                          groups={k: v["status"] for k,v in detail.get("evidence_checks", {}).items()})
    return out


def count_only(source, destination):
    """An authored mistake made after the pilot. Preserve actual estimates and bounds."""
    shutil.copytree(source, destination)
    path = destination / "run_analysis.py"
    text = path.read_text()
    condition = "if lo>1 else"
    if text.count(condition) != 1:
        raise ValueError("Unexpected source")
    path.write_text(text.replace(condition, "if (miss <= 2 if g=='SEVERE' else lo>1) else"))


def run(task):
    with TemporaryDirectory() as tmp:
        bundle = Path(tmp) / "bundle"
        prepare(ROOT, task, bundle)
        programs = {"reference": ROOT / "tasks" / task / "grader/gold_solution",
                    "candidate": HERE / ("attempt"+task[-3:])}
        if task == RENAL:
            programs["count_only"] = Path(tmp) / "counterexample"
            count_only(programs["candidate"], programs["count_only"])
        return {key: summary(grade(ROOT, bundle, folder)) for key, folder in programs.items()}


if __name__ == "__main__":
    print(json.dumps({task: run(task) for task in (RENAL, TRIAL)}, indent=2))
