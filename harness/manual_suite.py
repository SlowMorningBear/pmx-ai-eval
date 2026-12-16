"""Prepare and score a pinned batch of public workspaces for an external agent."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

from harness.cli import init_task_workspace
from harness.leaderboard import aggregate_leaderboard
from harness.primary_signals import summarize
from harness.regression import MANIFEST, suite_fingerprint, write_suite_manifest
from harness.scorers.regulatory_grader import grade_workspace


ROOT = Path(__file__).resolve().parent.parent


def _task_ids(payload):
    names = payload.get("task_ids")
    if names is None and isinstance(payload.get("tasks"), list):
        names = [entry["task_id"] for entry in payload["tasks"]]
    if (not isinstance(names, list) or not names
            or any(not isinstance(name, str) or not re.fullmatch(r"[a-z0-9_]+", name) for name in names)
            or len(set(names)) != len(names)):
        raise ValueError("Selection must provide distinct task_ids.")
    return sorted(names)


def prepare(repo, out, selection, agent, revision):
    plan = json.loads(selection.read_text(encoding="utf-8"))
    names = _task_ids(plan)
    rubric = plan.get("rubric_version", 3 if "tasks" in plan else 2)
    if rubric not in (2, 3):
        raise ValueError("Choose rubric_version 2 or 3 in the selection.")
    for name in names:
        path = repo / "tasks" / name / "grader/ground_truth.json"
        if not path.is_file():
            raise ValueError(f"Unknown task {name}.")
        if rubric == 3 and "evidence_rubric" not in json.loads(path.read_text(encoding="utf-8")):
            raise ValueError(f"{name} does not have a rubric 3 contract.")
    out.mkdir(parents=True, exist_ok=False)
    for name in names:
        init_task_workspace(name, out / name, repo_root=repo)
    return write_suite_manifest(repo, out, names, agent, revision=revision, rubric_version=rubric)


def grade(repo, out, *, on_report=None):
    manifest = json.loads((out / MANIFEST).read_text(encoding="utf-8"))
    names = _task_ids(manifest)
    if manifest.get("format") != 1 or manifest["benchmark_sha256"] != suite_fingerprint(repo, names):
        raise ValueError("The benchmark has changed. Use the snapshot that exported these workspaces.")
    rubric = manifest.get("rubric_version", 2)
    reports = []
    for name in names:
        report = grade_workspace(repo / "tasks" / name, out / name, execute_script=True, rubric_version=rubric)
        reports.append(report)
        if on_report is not None:
            on_report(len(reports), len(names), report)
    summary = aggregate_leaderboard(reports)
    summary["rubric_version"] = rubric
    if rubric == 3:
        summary["primary_signals"] = summarize(repo, reports)
    completed = [report for report in reports if report["details"].get("replay_status") == "completed"]
    missing = {report["task_id"] for report in reports
               if "MISSING_SOLUTION_JSON" in report["hard_gates_triggered"]}
    summary["replay_completed"] = len(completed)
    summary["replay_incomplete_task_ids"] = [
        report["task_id"] for report in reports if report["details"].get("replay_status") != "completed"
    ]
    summary["submission_outcomes"] = {
        "submitted": len(reports) - len(missing),
        "missing_submission_task_ids": sorted(missing),
        "submitted_without_completed_replay_task_ids": [
            name for name in summary["replay_incomplete_task_ids"] if name not in missing
        ],
        "mean_score_on_completed_replays": (
            round(sum(report["final_score"] for report in completed) / len(completed), 2)
            if completed else None
        ),
    }
    (out / "eval_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    plan = actions.add_parser("prepare", help="Export public cases and write the run manifest.")
    plan.add_argument("--out", type=Path, required=True)
    plan.add_argument("--selection", type=Path, required=True,
                      help="Task-selection JSON or catalog.json for the entire corpus.")
    plan.add_argument("--agent", required=True)
    plan.add_argument("--revision", required=True)
    run = actions.add_parser("grade", help="Replay submissions and generate comparable reports.")
    run.add_argument("--out", type=Path, required=True)
    run.add_argument("--execute-script", action="store_true", required=True,
                     help="Execute reviewed submissions in the evaluator runtime.")
    args = parser.parse_args()
    try:
        payload = (prepare(ROOT, args.out, args.selection, args.agent, args.revision)
                   if args.action == "prepare" else grade(ROOT, args.out))
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
