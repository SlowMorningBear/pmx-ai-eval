"""Recompute an unedited comparator before attributing effects to source edits."""
import json
import math

from synthetic_factory.expanded_workflow import evaluate_expanded_task


def check_archive(old, current, path="solution"):
    """Allow platform roundoff only between the archive and a fresh baseline."""
    if isinstance(old, dict) and isinstance(current, dict) and old.keys() == current.keys():
        for key in old:
            check_archive(old[key], current[key], f"{path}.{key}")
    elif isinstance(old, list) and isinstance(current, list) and len(old) == len(current):
        for i, (left, right) in enumerate(zip(old, current)):
            check_archive(left, right, f"{path}[{i}]")
    elif isinstance(old, float) and isinstance(current, float):
        if math.isfinite(current) and math.isclose(old, current, rel_tol=1e-10, abs_tol=1e-12):
            return
        raise ValueError(f"Numerical baseline drift at {path}: {old} vs {current}")
    elif type(old) is not type(current) or old != current:
        raise ValueError(f"Archived baseline mismatch at {path}")


def transfer_baseline(task):
    archived = json.loads((task / "grader/gold_solution/solution.json").read_text())
    current = evaluate_expanded_task(task)
    check_archive(archived, current, task.name)
    return current
