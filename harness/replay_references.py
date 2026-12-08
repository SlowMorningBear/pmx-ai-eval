"""Release check that runs the actual standalone reference for each selected task."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from harness.scorers.regulatory_grader import grade_reference_workspace


def replay_reference(task: Path) -> dict:
    """Replay one reference with public inputs and score its newly written artifacts."""
    gold = task / "grader/gold_solution"
    truth = json.loads((task / "grader/ground_truth.json").read_text(encoding="utf-8"))
    version = int(truth.get("evidence_rubric", {}).get("version", 2))
    with TemporaryDirectory(prefix="pmx-gold-") as staging:
        workspace = Path(staging)
        shutil.copy2(gold / "solution.json", workspace)
        shutil.copy2(gold / "run_analysis.py", workspace)
        return grade_reference_workspace(task, workspace, rubric_version=version)


def _check_task(task: Path, require_rubric_3: bool = False) -> dict:
    try:
        report = replay_reference(task)
    except (OSError, ValueError, KeyError) as error:
        return {"task_id": task.name, "passed": False, "error": str(error)}
    passed = (
        report["details"].get("replay_status") == "completed"
        and report["final_score"] == 100
        and (not require_rubric_3 or report.get("rubric_version") == 3)
        and not report["hard_gates_triggered"]
        and not report["failure_classes"]
    )
    return {"task_id": task.name, "passed": passed, "report": report}


def _report_failure(result):
    report = result.get("report", {})
    details = report.get("details", {})
    reasons = [result.get("error"), details.get("error"), details.get("script_stderr")]
    reasons.extend(report.get("hard_gates_triggered", []))
    reasons.extend(
        name for name, check in details.get("evidence_checks", {}).items() if check["status"] != "PASS"
    )
    task_id = result["task_id"]
    summary = "; ".join(str(reason) for reason in reasons if reason)
    message = f"{task_id}: score={report.get('final_score')}, rubric={report.get('rubric_version')}"
    if summary:
        message += f" ({summary})"
    if os.environ.get("GITHUB_ACTIONS") == "true":
        escaped = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
        print(f"::error title=Reference replay failed::{escaped}", file=sys.stderr)
    else:
        print(message, file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--task", action="append", help="Replay this task. Repeat to select multiple tasks.")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--selection", type=Path, action="append", help="Read task_ids from a selection JSON. Repeat to combine selections.")
    parser.add_argument("--pilots-only", action="store_true", help="Replay tasks with a rubric 3 contract.")
    parser.add_argument("--include-modeled", action="store_true", help="Include all modeled substudies from the catalog.")
    parser.add_argument("--require-rubric-3", action="store_true", help="Fail if any reference uses legacy grading.")
    args = parser.parse_args()
    root = args.repo_root
    catalog = json.loads((root / "catalog.json").read_text(encoding="utf-8"))
    all_ids = {task["task_id"] for task in catalog["tasks"]}
    if args.task and args.selection:
        parser.error("Use --task or --selection.")
    requested = args.task
    for selection in args.selection or ():
        names = json.loads(selection.read_text(encoding="utf-8")).get("task_ids")
        if not isinstance(names, list) or not names or any(not isinstance(name, str) for name in names):
            parser.error("Selection must contain a nonempty task_ids list.")
        requested = (requested or []) + names
    task_ids = set(requested) if requested else all_ids
    if args.include_modeled:
        task_ids |= {task["task_id"] for task in catalog["tasks"] if task.get("modeled_substudy")}
    unknown = task_ids - all_ids
    if unknown or args.jobs < 1:
        parser.error(f"Invalid selection or jobs. Unknown task IDs: {', '.join(sorted(unknown))}")
    tasks = [root / "tasks" / task_id for task_id in sorted(task_ids)]
    if args.pilots_only:
        tasks = [task for task in tasks if "evidence_rubric" in json.loads(
            (task / "grader/ground_truth.json").read_text(encoding="utf-8"))]
    if not tasks:
        parser.error("No reference tasks matched the selection.")
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        results = list(executor.map(_check_task, tasks, [args.require_rubric_3] * len(tasks)))
    failures = [item["task_id"] for item in results if not item["passed"]]
    payload = {"selected": len(results), "passed": len(results) - len(failures),
               "failures": failures, "results": results}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Replayed and passed {payload['passed']}/{len(results)} references. Report: {args.out}")
    for item in results:
        if not item["passed"]:
            _report_failure(item)
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
