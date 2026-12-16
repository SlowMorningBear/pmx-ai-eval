"""One schema-valid delivered-only error per case. Always run the unchanged reference."""
import json
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from harness.scorers.regulatory_grader import grade_workspace


def alter(solution):
    if solution["data_exclusion_log"]:
        solution["data_exclusion_log"].pop()
        return "omit_action"
    tail = solution.get("pk_tail_review")
    if not tail:
        solution["operations_review"]["n_primary_evaluable_first_period_auc_window"] -= 1
        return "wrong_denominator"
    if tail["findings"] and int(solution["task_id"][-3:]) % 2:
        tail["findings"].pop()
        return "omit_signal"
    tail["sensitivity"]["n_profiles"] += 1
    return "wrong_profile_count"


def check(task):
    gold = task / "grader/gold_solution"
    original = (gold/"solution.json").read_bytes()
    solution = json.loads(original)
    error = alter(solution)
    payload = json.dumps(solution, sort_keys=True, allow_nan=False).encode()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"solution.json").write_bytes(payload)
        script = Path(shutil.copy2(gold/"run_analysis.py", folder))
        sha = lambda data: hashlib.sha256(data).hexdigest()
        hashes = [sha(data) for data in (original, script.read_bytes(), payload)]
        report = grade_workspace(task, folder, execute_script=True, rubric_version=3)
        if report["details"].get("replay_status") != "completed":
            raise RuntimeError((task.name, report["details"].get("error")))
        return dict(task=task.name, error=error, sha256=hashes, score=report["final_score"],
                    gates=report["hard_gates_triggered"], failures=report["failure_classes"])


if __name__ == "__main__":
    tasks = sorted(p.parent for p in Path("tasks").glob("*/task.yaml"))
    assert len(tasks)==200
    with ProcessPoolExecutor(max_workers=2) as pool:
        for result in pool.map(check, tasks):
            print(json.dumps(result),flush=True)
