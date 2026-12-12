"""Lock comparable suite manifests, then report assigned-task means and paired evidence."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean

from harness.bank_inventory import BANDS, ROOT
from harness.regression import MANIFEST, suite_fingerprint
from harness.scorers.evidence import WEIGHTS
from harness.scorers.regulatory_grader import grade_workspace

SLOTS = ("low", "middle", "high")
BANDS_ORDER = ("easy", "standard", "hard")
COUNTS = {"smoke": (2, 2, 2), "pilot": (10, 10, 10), "primary": (40, 64, 96),
          "repeat": (6, 6, 6)}
OUTAGES = {"provider_unavailable", "launch_failed", "interrupted", "infrastructure"}
FINISHED = {"finished", "timed_out", "agent_error", "no_model_response"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def snapshot(root, names, phase):
    catalog = read(root / "catalog.json")["tasks"]
    roster = {r["task_id"]: r for r in catalog}
    require(names == sorted(set(names)) and set(names) <= roster.keys(), "Invalid or duplicate tasks")
    bands = {name: BANDS[roster[name]["design_difficulty"]] for name in names}
    counts = Counter(bands.values())
    require(tuple(counts[b] for b in BANDS_ORDER) == COUNTS[phase], "Wrong reporting band quotas")
    if phase == "primary":
        require(set(names) == roster.keys(), "Primary comparison requires the full catalog")
    if phase == "pilot":
        domains = {roster[name]["domain"] for name in names}
        families = {roster[n].get("modeled_substudy", "").split("_")[0]
                    for n in names if bands[n] == "hard"}
        require(len(domains) == 8 and {"poppk", "pbpk", "qsp"} <= families,
                "Pilot needs all eight domains and three hard model families")
    return {"phase": phase, "task_bands": bands, "benchmark_sha256": suite_fingerprint(root, names),
            "catalog_sha256": file_hash(root / "catalog.json")}


def lock_runs(root, runs, phase, run_id, primary=None):
    """Pin paths by content so the reviewer can relocate a complete run directory."""
    locked = {}
    identities = set()
    names = None
    for slot in SLOTS:
        path = runs / slot / MANIFEST
        if phase == "smoke" and not path.exists():
            continue
        manifest = read(path)
        require(manifest["format"] == 1 and manifest["rubric_version"] == 3, "Expected rubric 3")
        identity = (manifest["agent"], manifest["agent_revision"])
        require(all(isinstance(x, str) and x.strip() for x in identity)
                and identity not in identities, "Missing or repeated agent identity")
        identities.add(identity)
        if names is None:
            names = manifest["task_ids"]
            study = snapshot(root, names, phase)
        require(manifest["task_ids"] == names
                and manifest["benchmark_sha256"] == study["benchmark_sha256"], "Incompatible suites")
        locked[slot] = {"agent": identity[0], "revision": identity[1], "sha256": file_hash(path)}
    require(locked and run_id.strip(), "Provide a run ID and at least one package")
    lock = {**study, "run_id": run_id, "packages": locked, "rubric_version": 3}
    if phase != "smoke":
        config = read(runs / "registration.json")
        for slot in SLOTS:
            settings = config["packages"][slot]
            required = ("harness_version", "model", "backend", "effort", "tools", "budget", "access")
            require(all(isinstance(settings[key], str) and settings[key].strip() for key in required),
                    "Specify package versions and budgets")
            for key in ("agent", "revision"):
                require(settings[key] == locked[slot][key], f"{slot}: wrong registered identity")
            native = read(runs / slot / MANIFEST)
            if "pi" in native:
                require(settings["model"] == native["pi"]["model"] and
                        settings["effort"] == native["pi"]["thinking"], "Pi settings differ")
        lock["registration"] = config
        if phase == "primary":
            lock["repeat_snapshot"] = snapshot(root, config["repeat_task_ids"], "repeat")
        if phase == "repeat":
            require(primary and primary["phase"] == "primary" and primary["run_id"] != run_id
                    and primary["registration"] == config and primary["repeat_snapshot"] == study,
                    "Repeat must match the primary registration, packages and preselected cases")
            lock["primary_run_id"] = primary["run_id"]
    return lock


def attempts(folder, names, lock, slot):
    manifest = read(folder / MANIFEST)
    if "pi" in manifest:
        data = {}
        for name in names:
            path = folder / "pi_logs" / name / "attempt.json"
            if path.exists():
                event = read(path)
                if event.get("observed_models"):
                    expected = [[manifest["pi"]["provider"], manifest["pi"]["model"]]]
                    require(event["observed_models"] == expected, "Pi served a different model")
                data[name] = {**event, "task_id": name, "receipt_sha256": file_hash(path)}
        return data
    path = folder / "attempts.json"
    if not path.exists():
        return {}
    log = read(path)
    require(log["run_id"] == lock["run_id"] and log["phase"] == lock["phase"]
            and log["manifest_sha256"] == lock["packages"][slot]["sha256"], "Wrong attempt ledger")
    data = {}
    for event in log["attempts"]:
        name = event["task_id"]
        require(name in names and name not in data, "Duplicate or foreign attempt")
        if event["status"] in OUTAGES:
            require(event.get("reason"), "Document the infrastructure event")
        if "previous" in event:
            previous = event["previous"]
            require(previous["status"] in OUTAGES and previous.get("reason")
                    and "previous" not in previous, "Only one documented infrastructure retry is allowed")
        data[name] = event
    return data


def check_report(path, name):
    report = read(path)
    details = report["details"]
    require(report["task_id"] == name and report["rubric_version"] == 3
            and details["grading_mode"] == "replay" and "replay_source" not in details,
            f"{name}: expected an original agent replay")
    value = report["final_score"]
    require(type(value) in (float, int) and math.isfinite(value) and 0 <= value <= 100,
            f"{name}: invalid score")
    dimensions = report["dimension_scores"]
    require(dimensions.keys() == WEIGHTS.keys() and all(
        type(v) in (int, float) and 0 <= v <= WEIGHTS[k] for k, v in dimensions.items()
    ), f"{name}: invalid rubric dimensions")
    gates = report["hard_gates_triggered"]
    completed = details.get("replay_status") == "completed"
    submitted = "MISSING_SOLUTION_JSON" not in gates
    require(isinstance(gates, list) and (submitted or not completed), f"{name}: inconsistent gates")
    require(completed or (value == 0 and gates), f"{name}: undocumented failure")
    predicted = min(40 if gates else 100, sum(dimensions.values()))
    # The report rounds each component and the total separately to two decimals.
    require(abs(value - predicted) <= 0.030001, f"{name}: score disagrees with components")
    return {"score": value, "submitted": submitted, "replayed": completed,
            "gates": gates, "failures": report["failure_classes"], "components": dimensions,
            "diagnostics_sha256": file_hash(path)}


def submission_hashes(workspace):
    artifacts = {}
    for path in sorted(workspace.rglob("*")):
        if path.name in ("solution.json", "script_metrics.json") or path.suffix.lower() in (".py", ".r"):
            require(not path.is_symlink(), "Symlink in submitted code or output")
            if path.is_file():
                artifacts[path.relative_to(workspace).as_posix()] = file_hash(path)
    return artifacts


def receipt(lock, slot, name, event, workspace):
    return {"run_id": lock["run_id"], "phase": lock["phase"], "slot": slot,
            "manifest_sha256": lock["packages"][slot]["sha256"], "attempt": event,
            "task_id": name, "artifacts": submission_hashes(workspace),
            "diagnostics_sha256": file_hash(workspace / "diagnostics.json")}


def grade(root, runs, lock, primary=None):
    """Recompute in the native grader and seal each result outside the case directory."""
    verify_lock(root, runs, lock, primary)
    for slot in lock["packages"]:
        folder = runs / slot
        for name, event in attempts(folder, lock["task_bands"], lock, slot).items():
            if event["status"] not in FINISHED:
                continue
            workspace = folder / name
            target = folder / "receipts" / (name + ".json")
            if target.exists():
                require(read(target) == receipt(lock, slot, name, event, workspace),
                        f"{name}: sealed run changed")
                continue
            before = submission_hashes(workspace)
            grade_workspace(root / "tasks" / name, workspace, execute_script=True, rubric_version=3)
            record = receipt(lock, slot, name, event, workspace)
            require(before == record["artifacts"], f"{name}: submission changed during replay")
            target.parent.mkdir(exist_ok=True)
            encoded = json.dumps(record, indent=2, allow_nan=False)
            with target.open("x", encoding="utf-8") as stream:
                stream.write(encoded)


def outcome(folder, name, event, lock, slot):
    status = event["status"]
    require(status in FINISHED | OUTAGES | {"pending", "running"}, f"{name}: unknown attempt status")
    result = {"task_id": name, "attempt": event, "score": None}
    sealed = folder / "receipts" / (name + ".json")
    if status not in FINISHED:
        require(not sealed.exists(), f"{name}: sealed attempt cannot be withdrawn")
        return result
    path = folder / name / "diagnostics.json"
    if not sealed.is_file():
        result["awaiting_grading"] = True
        return result
    record = read(sealed)
    require(record == receipt(lock, slot, name, event, folder / name), f"{name}: stale grade receipt")
    result.update(check_report(path, name))
    require(result["submitted"] == ("solution.json" in record["artifacts"]), "Submission mismatch")
    result["artifacts"] = record["artifacts"]
    return result


def summarize(records):
    scores = [x["score"] for x in records if x["score"] is not None]
    replayed = [x["score"] for x in records if x.get("replayed")]
    return {"assigned": len(records), "graded": len(scores),
            "attempted": sum(x["attempt"]["status"] != "pending" for x in records),
            "submitted_among_graded": sum(bool(x.get("submitted")) for x in records),
            "replayed": len(replayed), "mean_replayed": round(mean(replayed), 2) if replayed else None,
            "mean_assigned": round(mean(scores), 2) if len(scores) == len(records) else None,
            "unresolved": [x["task_id"] for x in records if x["score"] is None]}


def verify_lock(root, runs, lock, primary):
    current = lock_runs(root, runs, lock["phase"], lock["run_id"], primary)
    require(current == lock, "Run manifests or benchmark changed after lock")


def aggregate(root, runs, lock, primary=None):
    verify_lock(root, runs, lock, primary)
    bands = lock["task_bands"]
    ledger = {}
    matrix = {}
    contrasts = {}
    for slot in SLOTS:
        folder = runs / slot
        events = attempts(folder, bands, lock, slot) if slot in lock["packages"] else {}
        records = {name: outcome(folder, name, events.get(name, {"status": "pending"}), lock, slot)
                   for name in bands}
        ledger[slot] = records
        matrix[slot] = {band: summarize([records[n] for n in bands if bands[n] == band])
                        for band in BANDS_ORDER}
    for lower, upper in zip(SLOTS, SLOTS[1:]):
        pairs = {}
        for band in BANDS_ORDER:
            names = [n for n in bands if bands[n] == band]
            matched = [n for n in names if ledger[lower][n].get("replayed")
                       and ledger[upper][n].get("replayed")]

            def difference(ids):
                if not ids or any(ledger[s][n]["score"] is None for s in (lower, upper) for n in ids):
                    return None
                return round(mean(ledger[upper][n]["score"] - ledger[lower][n]["score"] for n in ids), 2)

            pairs[band] = {"assigned_difference": difference(names), "both_replayed": len(matched),
                           "both_replayed_difference": difference(matched)}
        contrasts[f"{upper}_minus_{lower}"] = pairs
    complete = all(cell["mean_assigned"] is not None for row in matrix.values() for cell in row.values())
    return {"lock": lock, "complete": complete, "headline_eligible": complete and lock["phase"] == "primary",
            "matrix": matrix, "paired_differences": contrasts, "ledger": ledger}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("lock", "grade", "report"))
    parser.add_argument("--runs", required=True, type=Path)
    parser.add_argument("--lock", required=True, type=Path)
    parser.add_argument("--phase", choices=COUNTS)
    parser.add_argument("--run-id")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--primary-lock", type=Path)
    parser.add_argument("--execute-script", action="store_true")
    args = parser.parse_args()
    try:
        primary = read(args.primary_lock) if args.primary_lock else None
        if args.action == "grade":
            if not args.execute_script:
                parser.error("grade requires --execute-script to authorize clean replay")
            grade(ROOT, args.runs, read(args.lock), primary)
            return
        if args.action == "lock":
            if not args.phase or not args.run_id or args.out:
                parser.error("lock needs --run-id and --phase, without --out")
            result = lock_runs(ROOT, args.runs, args.phase, args.run_id, primary)
            path = args.lock
        else:
            if not args.out or args.phase or args.run_id:
                parser.error("report needs --out and reads phase and run ID from --lock")
            result = aggregate(ROOT, args.runs, read(args.lock), primary)
            path = args.out
        with path.open("x", encoding="utf-8") as stream:
            stream.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(path)
    except (OSError, KeyError, ValueError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
