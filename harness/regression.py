"""Compare repeated, task-paired agent runs against one benchmark snapshot."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

from harness.scorers.evidence import WEIGHTS

MANIFEST = "run_manifest.json"
SCORES = ("final_score", "d1", "d2", "d3", "d4")
DIMENSIONS = {
    "d1": "D1_execution_reproducibility_20",
    "d2": "D2_parameter_accuracy_35",
    "d3": "D3_data_qc_method_30",
    "d4": "D4_compliance_anti_hallucination_15",
}


def suite_fingerprint(repo_root, task_ids):
    """Hash the score contract and public inputs for a fixed task selection."""
    sources = list((repo_root / "harness/scorers").glob("*.py"))
    sources.append(repo_root / "harness/diagnostics.py")
    for name in sorted(set(task_ids)):
        task = repo_root / "tasks" / name
        sources.extend(task / filename for filename in ("prompt.md", "task.yaml", "solution_schema.json",
                                                        "grader/ground_truth.json"))
        truth = json.loads((task / "grader/ground_truth.json").read_text(encoding="utf-8"))
        if any(group.get("reference_rows") for group in truth.get("evidence_rubric", {}).get("groups", [])):
            sources.append(task / "grader/gold_solution/solution.json")
        for folder in ("data", "docs", "starter_model"):
            sources.extend(path for path in (task / folder).rglob("*") if path.is_file())
    digest = hashlib.sha256()
    for path in sorted(sources, key=lambda p: p.relative_to(repo_root).parts):
        digest.update(path.relative_to(repo_root).as_posix().encode() + b"\0")
        with path.open("rb") as stream:
            content = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                content.update(chunk)
        digest.update(content.digest())
    return digest.hexdigest()


def write_suite_manifest(repo_root, workspace, task_ids, agent, entrypoint=None, revision=None, *, rubric_version=2):
    """Record the exact grader and task inputs outside individual agent workspaces."""
    names = sorted(set(task_ids))
    payload = {
        "format": 1, "benchmark_sha256": suite_fingerprint(repo_root, names), "task_ids": names,
        "agent": agent, "entrypoint": entrypoint, "agent_revision": revision,
        "rubric_version": rubric_version,
    }
    (workspace / MANIFEST).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def _load(folder):
    manifest = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
    ids = manifest["task_ids"]
    if manifest["format"] != 1 or not ids or ids != sorted(set(ids)):
        raise ValueError(f"Invalid run manifest in {folder}")
    version = manifest.get("rubric_version", 2)
    if version not in (2, 3):
        raise ValueError(f"Invalid rubric version in {folder}")
    dimensions = {name: name for name in WEIGHTS} if version == 3 else DIMENSIONS
    reports = {}
    for name in ids:
        if not isinstance(name, str) or Path(name).name != name or name in {".", ".."}:
            raise ValueError(f"Invalid task ID in {folder}")
        report = json.loads((folder / name / "diagnostics.json").read_text(encoding="utf-8"))
        if report["task_id"] != name:
            raise ValueError(f"Task report does not match {name} in {folder}")
        if report.get("rubric_version", 2) != version:
            raise ValueError(f"Report for {name} does not match the manifest rubric version.")
        scores = {"final_score": report["final_score"],
                  **{key: report["dimension_scores"][label] for key, label in dimensions.items()}}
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
        identity = (baseline["benchmark_sha256"], baseline["task_ids"], baseline.get("rubric_version", 2))
        if reference is None:
            reference = identity
            deltas = {name: [] for name in baseline["task_ids"]}
        candidate_identity = (candidate["benchmark_sha256"], candidate["task_ids"], candidate.get("rubric_version", 2))
        if identity != reference or identity != candidate_identity:
            raise ValueError("Paired runs must use the same task IDs, inputs, and grader")
        run_pairs.append({side: {key: source.get(key) for key in ("agent", "entrypoint", "agent_revision")}
                          for side, source in (("baseline", baseline), ("candidate", candidate))})
        for name in deltas:
            prev, prev_gates = before[name]
            next_, next_gates = after[name]
            deltas[name].append({key: next_[key] - prev[key] for key in prev})
            if prev_gates != next_gates:
                transitions.append({"repeat": repeat, "task_id": name,
                                    "introduced": sorted(next_gates - prev_gates),
                                    "resolved": sorted(prev_gates - next_gates)})
    score_fields = ("final_score", *WEIGHTS) if reference[2] == 3 else SCORES
    per_task = {name: {key: round(mean(d[key] for d in runs), 6) for key in score_fields}
                for name, runs in deltas.items()}
    return {
        "benchmark_sha256": reference[0], "rubric_version": reference[2],
        "repeat_pairs": len(pairs), "task_count": len(per_task),
        "run_pairs": run_pairs,
        "mean_paired_delta": {key: round(mean(item[key] for item in per_task.values()), 6) for key in score_fields},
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
