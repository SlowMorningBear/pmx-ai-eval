"""Command-line interface for pmx-ai-eval (`pmx-eval`)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List
import yaml

from harness.adapters.base import get_adapter
from harness.leaderboard import aggregate_leaderboard
from harness.regression import write_suite_manifest
from harness.scorers.regulatory_grader import copy_public_inputs, grade_workspace


def _repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def _iter_task_metas(repo_root: Path, domains: List[str] | None = None, tiers: List[str] | None = None, split: str | None = None,
                     difficulty: str | None = None):
    tasks_dir = repo_root / "tasks"
    for tdir in sorted(tasks_dir.iterdir()):
        meta_path = tdir / "task.yaml"
        if not meta_path.exists():
            continue
        meta = yaml.safe_load(meta_path.read_text(encoding="utf-8"))
        if domains and meta["domain"] not in domains:
            continue
        if tiers and meta["tier"] not in tiers:
            continue
        if split and meta.get("split") != split:
            continue
        if difficulty and meta.get("design_difficulty") != difficulty:
            continue
        yield meta


def cmd_list(args: argparse.Namespace) -> None:
    domains = args.domain.split(",") if args.domain else None
    tiers = args.tier.split(",") if args.tier else None
    print(f"{'TASK_ID':<22} {'DOMAIN':<7} {'TIER':<8} {'SPLIT':<16} {'DIFFICULTY':<13} TITLE")
    print("-" * 104)
    count = 0
    for meta in _iter_task_metas(_repo_root(), domains=domains, tiers=tiers, split=args.split, difficulty=args.difficulty):
        difficulty = meta.get("design_difficulty", "-")
        print(f"{meta['task_id']:<22} {meta['domain']:<7} {meta['tier']:<8} {meta.get('split','-'):<16} {difficulty:<13} {meta['title']}")
        count += 1
    print(f"\nTotal matching tasks: {count}")


def init_task_workspace(task_id: str, out_dir: Path, repo_root: Path | None = None) -> Path:
    """Export an isolated agent workspace WITHOUT hidden grader/ or ground_truth.json."""
    root = repo_root or _repo_root()
    task_dir = root / "tasks" / task_id
    if not task_dir.exists():
        raise FileNotFoundError(f"Task not found: {task_id}")
    out_dir.mkdir(parents=True, exist_ok=True)
    if any(out_dir.iterdir()):
        raise FileExistsError(f"Choose a fresh workspace directory: {out_dir}")
    copy_public_inputs(task_dir, out_dir)
    return out_dir


def cmd_init_workspace(args: argparse.Namespace) -> None:
    ws = init_task_workspace(args.task_id, Path(args.out))
    print(f"Initialized isolated workspace for '{args.task_id}' at: {ws}")
    print("Note: Hidden grader/ and ground_truth.json were intentionally excluded.")


def cmd_grade(args: argparse.Namespace) -> None:
    task_dir = _repo_root() / "tasks" / args.task_id
    report = grade_workspace(task_dir=task_dir, workspace_dir=Path(args.workspace),
                             execute_script=args.execute_script, rubric_version=args.rubric)
    print(json.dumps(report, indent=2))


def cmd_run(args: argparse.Namespace) -> None:
    root = _repo_root()
    _check_rubric(root, [args.task], args.rubric)
    ws = init_task_workspace(args.task, Path(args.out), repo_root=root)
    adapter = get_adapter(args.agent, custom_entrypoint=args.entrypoint)
    telemetry = adapter.run(workspace_dir=ws, prompt_path=ws / "prompt.md")
    (ws / "agent_telemetry.json").write_text(json.dumps(telemetry, indent=2), encoding="utf-8")
    if args.agent != "copilot-ide":
        task_dir = _repo_root() / "tasks" / args.task
        report = grade_workspace(task_dir=task_dir, workspace_dir=ws, execute_script=True,
                                 rubric_version=args.rubric)
        print(json.dumps(report, indent=2))
    else:
        print(telemetry["message"])


def _check_rubric(root, task_ids, version):
    if version == 3:
        for task_id in task_ids:
            truth = root / "tasks" / task_id / "grader/ground_truth.json"
            if not truth.is_file() or "evidence_rubric" not in json.loads(truth.read_text(encoding="utf-8")):
                raise ValueError(f"{task_id} does not have a rubric 3 contract.")


def cmd_run_suite(args: argparse.Namespace) -> None:
    root = _repo_root()
    domains = args.domain.split(",") if args.domain else None
    tiers = args.tier.split(",") if args.tier else None
    metas = list(_iter_task_metas(root, domains=domains, tiers=tiers, split=None if args.task else args.split, difficulty=args.difficulty))
    if args.task:
        selection = set(args.task)
        metas = [meta for meta in metas if meta["task_id"] in selection]
        missing = selection - {meta["task_id"] for meta in metas}
        if missing:
            raise ValueError(f"Selected tasks not found: {', '.join(sorted(missing))}")
    if args.limit:
        metas = metas[: args.limit]
    _check_rubric(root, [meta["task_id"] for meta in metas], args.rubric)
    adapter = get_adapter(args.agent, custom_entrypoint=args.entrypoint)
    out_root = Path(args.out)
    out_root.mkdir(parents=True, exist_ok=True)
    reports = []
    for meta in metas:
        tid = meta["task_id"]
        ws = init_task_workspace(tid, out_root / tid, repo_root=root)
        telemetry = adapter.run(workspace_dir=ws, prompt_path=ws / "prompt.md")
        (ws / "agent_telemetry.json").write_text(json.dumps(telemetry, indent=2), encoding="utf-8")
        if args.agent != "copilot-ide":
            rep = grade_workspace(task_dir=root / "tasks" / tid, workspace_dir=ws, execute_script=True,
                                  rubric_version=args.rubric)
            reports.append(rep)
    if reports:
        summary = aggregate_leaderboard(reports)
        summary["rubric_version"] = args.rubric
        write_suite_manifest(root, out_root, [m["task_id"] for m in metas],
                             args.agent, args.entrypoint, args.agent_revision, rubric_version=args.rubric)
        (out_root / "eval_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(json.dumps(summary, indent=2))
    else:
        print(f"Prepared {len(metas)} IDE workspaces under {out_root}.")


def main() -> None:
    parser = argparse.ArgumentParser(prog="pmx-eval", description="pmx-ai-eval Agent-Agnostic Evaluation Harness")
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("list", help="List available benchmark tasks with optional filters.")
    p_list.add_argument("--domain", default=None, help="Comma-separated domains (e.g. D1,D2)")
    p_list.add_argument("--tier", default=None, help="Comma-separated tiers (e.g. Classic,A,B,C)")
    p_list.add_argument("--split", default=None, choices=["dev", "heldout_rolling"])
    p_list.add_argument("--difficulty", choices=("foundational", "standard", "advanced", "challenge"))
    p_list.set_defaults(func=cmd_list)

    p_init = sub.add_parser("init-workspace", help="Export an isolated workspace for IDE or manual agent runs.")
    p_init.add_argument("task_id", help="Task identifier")
    p_init.add_argument("--out", required=True, help="Output workspace directory")
    p_init.set_defaults(func=cmd_init_workspace)

    p_grade = sub.add_parser("grade", help="Grade a completed agent workspace deterministically.")
    p_grade.add_argument("task_id", help="Task identifier")
    p_grade.add_argument("--workspace", required=True, help="Path to agent workspace containing solution.json")
    p_grade.add_argument(
        "--execute-script", action="store_true",
        help="Replay a trusted Python or R script with fresh inputs and grade its new outputs.",
    )
    p_grade.add_argument("--rubric", type=int, choices=(2, 3), default=2,
                         help="Scoring contract. Version 3 requires replay.")
    p_grade.set_defaults(func=cmd_grade)

    p_run = sub.add_parser("run", help="Initialize workspace, run an AI Agent adapter, and grade outputs.")
    p_run.add_argument("--task", required=True, help="Task identifier")
    p_run.add_argument("--agent", required=True, choices=["claude-code", "kilocode", "copilot-ide", "custom-sdk"])
    p_run.add_argument("--out", required=True, help="Workspace output directory")
    p_run.add_argument("--entrypoint", default=None, help="Python hook 'module:func' when --agent custom-sdk")
    p_run.add_argument("--rubric", type=int, choices=(2, 3), default=2)
    p_run.set_defaults(func=cmd_run)

    p_suite = sub.add_parser("run-suite", help="Batch-evaluate an AI Agent across a filtered suite and emit eval_summary.json.")
    p_suite.add_argument("--agent", required=True, choices=["claude-code", "kilocode", "copilot-ide", "custom-sdk"])
    p_suite.add_argument("--out", required=True, help="Suite output directory")
    p_suite.add_argument("--domain", default=None, help="Comma-separated domains (e.g. D1,D2)")
    p_suite.add_argument("--tier", default=None, help="Comma-separated tiers (e.g. B,C)")
    p_suite.add_argument("--split", default="dev", choices=["dev", "heldout_rolling"])
    p_suite.add_argument("--limit", type=int, default=None, help="Optional max tasks to run")
    p_suite.add_argument("--entrypoint", default=None, help="Python hook 'module:func' when --agent custom-sdk")
    p_suite.add_argument("--agent-revision", default=None, help="Agent or configuration identifier for paired comparisons")
    p_suite.add_argument("--task", action="append", help="Select a task explicitly, across split labels. Repeat for more tasks.")
    p_suite.add_argument("--difficulty", choices=("foundational", "standard", "advanced", "challenge"))
    p_suite.add_argument("--rubric", type=int, choices=(2, 3), default=2)
    p_suite.set_defaults(func=cmd_run_suite)

    args = parser.parse_args()
    try:
        args.func(args)
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
