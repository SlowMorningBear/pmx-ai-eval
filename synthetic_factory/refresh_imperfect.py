"""Regenerate the released Tier B/C task bundles and rerun their Python references."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import inspect
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from harness.scorers.regulatory_grader import grade_workspace
from synthetic_factory import tail_review
from synthetic_factory.build_catalog import build_full_160_catalog

BEGIN = "# BEGIN generated PK tail review\n"
END = "# END generated PK tail review\n\n"


def _add_tail_reference(source: str, lloq: float) -> str:
    before, marker, remainder = source.partition(BEGIN)
    if marker:
        _, end, after = remainder.partition(END)
        if not end:
            raise ValueError("Incomplete generated PK tail review in reference")
        source = before + after
    generated = (
        BEGIN + f"TAIL_REVIEW_LLOQ = {lloq!r}\n\n"
        + "\n\n".join(inspect.getsource(f).rstrip() for f in (
            tail_review._quantifiable_pk, tail_review._tail_auc, tail_review.review_pk_tails,
        )) + "\n" + END
    )
    anchor = "def run() -> None:"
    if source.count(anchor) != 1:
        raise ValueError("Reference analysis needs one run function")
    source = source.replace(anchor, generated + anchor, 1)
    field = '        "pk_tail_review": review_pk_tails(d_std, TAIL_REVIEW_LLOQ),\n'
    if field not in source:
        if source.count('        "metrics": metrics,\n') != 1:
            raise ValueError("Reference analysis needs one solution metrics field")
        source = source.replace('        "metrics": metrics,\n', '        "metrics": metrics,\n' + field, 1)
    return source


def _refresh_reference(original: Path, task: Path) -> float:
    gt = json.loads((task / "grader" / "ground_truth.json").read_text(encoding="utf-8"))
    old_script = original / "grader" / "gold_solution" / "run_analysis.py"
    script = _add_tail_reference(old_script.read_text(encoding="utf-8"), 25.0 if gt["domain"] == "D7" else .5)
    gold_dir = task / "grader" / "gold_solution"
    gold_dir.mkdir()
    with tempfile.TemporaryDirectory(prefix="pmx-gold-") as scratch:
        workspace = Path(scratch)
        for folder in ("data", "docs", "starter_model"):
            if (task / folder).is_dir():
                shutil.copytree(task / folder, workspace / folder)
        for file in ("task.yaml", "prompt.md", "solution_schema.json"):
            shutil.copy2(task / file, workspace / file)
        (workspace / "run_analysis.py").write_text(script, encoding="utf-8")
        run = subprocess.run(
            [sys.executable, "run_analysis.py"], cwd=workspace,
            text=True, capture_output=True, timeout=120,
        )
        if run.returncode:
            raise RuntimeError(f"{task.name}: {run.stderr}")
        solution = json.loads((workspace / "solution.json").read_text(encoding="utf-8"))
        if solution.get("pk_tail_review") != gt["expected_pk_tail_review"]:
            raise ValueError(f"{task.name}: gold review does not match released data")
        report = grade_workspace(task, workspace)
        review_check = report["details"]["pk_tail_review"]
        if review_check["points"] != 12.0:
            raise ValueError(f"{task.name}: reference mishandles retained observations: {review_check}")
        for name in ("run_analysis.py", "solution.json", "script_metrics.json"):
            shutil.copy2(workspace / name, gold_dir / name)
    return float(report["final_score"])


def refresh_imperfect_bundles(repo_root: Path, *, jobs: int = 2) -> dict[str, float]:
    """Prepare and verify all changed bundles before replacing published files."""
    repo_root = repo_root.resolve()
    catalog_path = repo_root / "catalog.json"
    original_catalog = catalog_path.read_bytes()
    loaded = json.loads(original_catalog)
    previous = {entry["task_id"]: entry for entry in loaded["tasks"]}
    tasks = repo_root / "tasks"
    # Build on the same filesystem as the destination so replacements are atomic.
    with tempfile.TemporaryDirectory(prefix=".pmx-refresh-", dir=repo_root.parent) as scratch:
        stage = Path(scratch)
        catalog = build_full_160_catalog(stage, base_seed=loaded["base_seed"], existing_catalog=previous)
        changed = [entry["task_id"] for entry in catalog if entry["tier"] in {"B", "C"}]
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            scores = dict(zip(changed, pool.map(
                _refresh_reference,
                (tasks / name for name in changed),
                (stage / "tasks" / name for name in changed),
            )))
        if catalog_path.read_bytes() != original_catalog:
            raise RuntimeError("Catalog changed during refresh; regenerate against the current release")
        for name in changed:
            task = stage / "tasks" / name
            for file in sorted(task.rglob("*")):
                if file.is_file():
                    destination = tasks / name / file.relative_to(task)
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    file.replace(destination)
        (stage / "catalog.json").replace(catalog_path)
    return scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--jobs", type=int, default=2, help="Number of reference scripts to execute concurrently")
    args = parser.parse_args()
    scores = refresh_imperfect_bundles(args.repo_root, jobs=args.jobs)
    print(f"Refreshed {len(scores)} Tier B/C bundles. All references receive 12/12 for retained PK review.")
    print(f"Total reference score range: {min(scores.values()):g}–{max(scores.values()):g}.")
    for task, value in scores.items():
        if value != 100.0:
            print(f"{task}: {value:g}")


if __name__ == "__main__":
    main()
