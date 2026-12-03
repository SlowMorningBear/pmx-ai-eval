"""Compare repeated, task-paired agent runs against one benchmark snapshot."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

MANIFEST = "run_manifest.json"
SCORES = ("final_score", "d1", "d2", "d3", "d4")
DIMENSIONS = {
    "d1": "D1_execution_reproducibility_20",
    "d2": "D2_parameter_accuracy_35",
    "d3": "D3_data_qc_method_30",
    "d4": "D4_compliance_anti_hallucination_15",
}


def write_suite_manifest(repo_root, workspace, task_ids, agent, entrypoint=None, revision=None):
    """Record the exact grader and task inputs outside individual agent workspaces."""
    names = sorted(set(task_ids))
    sources = list((repo_root / "harness/scorers").glob("*.py"))
    sources.append(repo_root / "harness/diagnostics.py")
    for name in names:
        task = repo_root / "tasks" / name
        sources.extend(task / filename for filename in ("prompt.md", "task.yaml", "solution_schema.json",
                                                        "grader/ground_truth.json"))
        for folder in ("data", "docs", "starter_model"):
            sources.extend(path for path in (task / folder).rglob("*") if path.is_file())
    digest = hashlib.sha256()
    for path in sorted(sources):
        digest.update(path.relative_to(repo_root).as_posix().encode() + b"\0")
        with path.open("rb") as stream:
            content = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                content.update(chunk)
        digest.update(content.digest())
    payload = {
        "format": 1, "benchmark_sha256": digest.hexdigest(), "task_ids": names,
        "agent": agent, "entrypoint": entrypoint, "agent_revision": revision,
    }
    (workspace / MANIFEST).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def _load(folder):
    manifest = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
    ids = manifest["task_ids"]
    if manifest["format"] != 1 or not ids or ids != sorted(set(ids)):
        raise ValueError(f"Invalid run manifest in {folder}")
    reports = {}
    for name in ids:
        if not isinstance(name, str) or Path(name).name != name or name in {".", ".."}:
            raise ValueError(f"Invalid task ID in {folder}")
        report = json.loads((folder / name / "diagnostics.json").read_text(encoding="utf-8"))
        if report["task_id"] != name:
            raise ValueError(f"Task report does not match {name} in {folder}")
        scores = {"final_score": report["final_score"],
                  **{key: report["dimension_scores"][name] for key, name in DIMENSIONS.items()}}
        if any(type(value) not in (int, float) or not math.isfinite(value) for value in scores.values()):
            raise ValueError(f"Invalid score for {name} in {folder}")
        gates = report["hard_gates_triggered"]
        reports[name] = scores, set(gates)
    return manifest, reports


def compare_suites(pairs):
    """Report paired deltas and gate transitions, with no cross-version pooling."""
    if not pairs:
        raise ValueError("At least one paired run is required")
    reference, deltas = None, {}
    transitions = []
    run_pairs = []
    for repeat, (baseline_folder, candidate_folder) in enumerate(pairs, 1):
        baseline, before = _load(Path(baseline_folder))
        candidate, after = _load(Path(candidate_folder))
        identity = (baseline["benchmark_sha256"], baseline["task_ids"])
        if reference is None:
            reference = identity
            deltas = {name: [] for name in baseline["task_ids"]}
        if identity != reference or identity != (candidate["benchmark_sha256"], candidate["task_ids"]):
            raise ValueError("Paired runs must use the same task IDs, inputs, and grader")
        run_pairs.append({side: {key: source.get(key) for key in ("agent", "entrypoint", "agent_revision")}
                          for side, source in (("baseline", baseline), ("candidate", candidate))})
        for name in deltas:
            prev, prev_gates = before[name]
            next_, next_gates = after[name]
            deltas[name].append({key: next_[key] - prev[key] for key in SCORES})
            if prev_gates != next_gates:
                transitions.append({"repeat": repeat, "task_id": name,
                                    "introduced": sorted(next_gates - prev_gates),
                                    "resolved": sorted(prev_gates - next_gates)})
    per_task = {name: {key: round(mean(d[key] for d in runs), 6) for key in SCORES}
                for name, runs in deltas.items()}
    return {
        "benchmark_sha256": reference[0], "repeat_pairs": len(pairs), "task_count": len(per_task),
        "run_pairs": run_pairs,
        "mean_paired_delta": {key: round(mean(item[key] for item in per_task.values()), 6) for key in SCORES},
        "per_task_delta": per_task,
        "tasks_with_lower_mean_score": sorted(name for name in per_task if per_task[name]["final_score"] < 0),
        "hard_gate_changes": transitions,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair", nargs=2, metavar=("BASELINE", "CANDIDATE"), action="append", required=True)
    args = parser.parse_args()
    print(json.dumps(compare_suites(args.pair), indent=2))


if __name__ == "__main__":
    main()
