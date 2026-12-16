"""Deterministic FDA/EMA/ICH M15-Aligned Regulatory Grader (D1-D4 + Hard-Fail Gates)."""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List
import jsonschema

from harness.diagnostics import build_diagnostics_report
from harness.scorers.contracts import canonical_metric, sample_action_key
from harness.scorers.evidence import WEIGHTS, evidence_matches_replay, score_evidence
from harness.scorers.tail_review import score_tail_review


TASK_PUBLIC_INPUTS = ("prompt.md", "solution_schema.json", "data", "docs", "starter_model")
_REPLAY_TIMEOUT = 120


def copy_public_inputs(task_dir: Path, destination: Path) -> None:
    """Copy the task inputs used by both agent export and clean replay."""
    for relative in TASK_PUBLIC_INPUTS:
        source = task_dir / relative
        target = destination / relative
        if source.is_dir():
            shutil.copytree(source, target)
        elif source.is_file():
            shutil.copy2(source, target)


class _ReplayError(Exception):
    """The declared analysis did not produce verifiable fresh artifacts."""


def _finite_float(token: str) -> float:
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("JSON numbers must be finite.")
    return value


def _read_json_object(path: Path) -> dict:
    value = json.loads(
        path.read_text(encoding="utf-8"), parse_constant=_finite_float, parse_float=_finite_float,
    )
    if not isinstance(value, dict):
        raise ValueError(f"{path.name} must contain a JSON object.")
    return value


def _declared_script(solution: dict, workspace_dir: Path) -> tuple[Path, Path]:
    metadata = solution.get("execution_metadata")
    relative = metadata.get("script_path") if isinstance(metadata, dict) else None
    if not isinstance(relative, str) or not relative:
        raise _ReplayError("Declare execution_metadata.script_path in solution.json.")
    return _resolve_code_file(relative, workspace_dir)


def _resolve_code_file(relative: str, workspace_dir: Path) -> tuple[Path, Path]:
    requested = Path(relative)
    if requested.is_absolute() or ".." in requested.parts or (
        requested.parts and requested.parts[0] in (*TASK_PUBLIC_INPUTS, "grader")
    ):
        raise _ReplayError("Analysis file paths must be relative to the workspace and outside task inputs.")
    try:
        script = (workspace_dir / requested).resolve()
    except (OSError, RuntimeError, ValueError) as error:
        raise _ReplayError("Cannot resolve the declared analysis file.") from error
    if not script.is_relative_to(workspace_dir) or not script.is_file():
        raise _ReplayError(f"Declared analysis file {relative!r} must be a file inside the workspace.")
    if script.relative_to(workspace_dir).parts[0] in (*TASK_PUBLIC_INPUTS, "grader"):
        raise _ReplayError("Analysis files must be separate from the task inputs and grader.")
    return requested, script


def _declared_analysis_files(solution: dict, workspace_dir: Path) -> dict[Path, Path]:
    entry, script = _declared_script(solution, workspace_dir)
    declared = solution["execution_metadata"].get("supporting_code", [])
    if not isinstance(declared, list) or any(not isinstance(name, str) or not name for name in declared):
        raise _ReplayError("execution_metadata.supporting_code must be a list of workspace-relative code paths.")
    files = {entry: script}
    for name in declared:
        target, source = _resolve_code_file(name, workspace_dir)
        if target.suffix.lower() not in (".py", ".r") or source.suffix.lower() not in (".py", ".r"):
            raise _ReplayError("Replay supports .py and .R supporting code files.")
        if target in files:
            raise _ReplayError(f"Analysis file {name!r} is declared more than once.")
        files[target] = source
    return files


def _replay_analysis(task_dir: Path, workspace_dir: Path, submitted: dict, details: dict) -> tuple[dict, dict]:
    """Run a trusted submission with task inputs and no preexisting outputs.

    A temporary directory isolates the replay's files and working directory.
    It does not sandbox the interpreter or restrict its external access.
    """
    files = _declared_analysis_files(submitted, workspace_dir)
    requested = next(iter(files))
    suffix = requested.suffix.lower()
    if suffix == ".py":
        command = [sys.executable]
    elif suffix == ".r":
        executable = shutil.which("Rscript")
        if executable is None:
            raise _ReplayError("Rscript is required to replay the declared R analysis.")
        command = [executable, "--vanilla"]
    else:
        raise _ReplayError("Analysis replay supports .py and .R scripts.")

    with tempfile.TemporaryDirectory(prefix="pmx-analysis-replay-") as name:
        replay_dir = Path(name)
        copy_public_inputs(task_dir, replay_dir)
        replay_script = replay_dir / requested
        for target, source in files.items():
            destination = replay_dir / target
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
        if len(files) > 1:
            details["supporting_code"] = [path.as_posix() for path in files if path != requested]
        try:
            proc = subprocess.run(
                [*command, str(replay_script)], cwd=replay_dir, capture_output=True, text=True,
                errors="replace", timeout=_REPLAY_TIMEOUT,
            )
        except subprocess.TimeoutExpired as exc:
            raise _ReplayError(f"Analysis timed out after {_REPLAY_TIMEOUT} seconds.") from exc
        details["script_returncode"] = proc.returncode
        if proc.returncode != 0:
            details["script_stderr"] = proc.stderr[-1000:]
            raise _ReplayError("Analysis exited unsuccessfully.")
        outputs = {}
        for filename in ("solution.json", "script_metrics.json"):
            output = replay_dir / filename
            if not output.is_file() or output.is_symlink():
                raise _ReplayError(f"Analysis did not write a fresh {filename} file.")
            outputs[filename] = _read_json_object(output)
        return outputs["solution.json"], outputs["script_metrics.json"]


def _relative_error(pred: float, truth: float) -> float:
    if truth == 0.0:
        return 0.0 if pred == 0.0 else 1.0
    return abs(pred - truth) / abs(truth)


def _metric_mismatches(claims: dict, measured: dict, *, require_all: bool) -> list[dict]:
    comparisons = claims.keys() if require_all else claims.keys() & measured.keys()
    mismatches = []
    for key in sorted(comparisons):
        claim = canonical_metric(key, claims[key])
        result = canonical_metric(key, measured.get(key))
        if type(claim) in (float, int) and type(result) in (float, int):
            matches = _relative_error(claim, result) <= .01
        else:
            matches = type(claim) is type(result) and claim == result
        if key not in measured or not matches:
            mismatches.append({
                "metric": key, "solution_json": claims[key], "script_output": measured.get(key),
                "script_metric_missing": key not in measured,
            })
    return mismatches


def _record_action_f1(expected, submitted):
    fields = ("record_type", "record_id", "action", "source_record_id")
    if not isinstance(submitted, list):
        return 0.0
    valid = [tuple(item[key] for key in fields) for item in submitted
             if isinstance(item, dict) and all(key in item and (item[key] is None or isinstance(item[key], str))
                                                for key in fields)]
    target = {tuple(item[key] for key in fields) for item in expected}
    denominator = len(target) + len(submitted)
    return 2 * len(target.intersection(valid)) / denominator if denominator else 1.0


def grade_workspace(task_dir: Path, workspace_dir: Path, execute_script: bool = False,
                    *, rubric_version: int = 2) -> Dict[str, Any]:
    """Grade a workspace, optionally replaying a trusted script before scoring."""
    return _grade_workspace(task_dir, workspace_dir, execute_script, rubric_version)


def grade_reference_workspace(task_dir: Path, workspace_dir: Path, *, rubric_version: int) -> Dict[str, Any]:
    """Check a shipped reference script against the frozen task answer and rubric."""
    return _grade_workspace(task_dir, workspace_dir, True, rubric_version, replay_source="shipped_reference")


def grade_transferred_workspace(task_dir: Path, workspace_dir: Path) -> Dict[str, Any]:
    """Score fresh outputs on revised inputs after a separate baseline submission check."""
    return _grade_workspace(task_dir, workspace_dir, True, 3, replay_source="transferred_submission")


def _grade_workspace(task_dir, workspace_dir, execute_script, rubric_version, *, replay_source=None):
    workspace_dir = workspace_dir.resolve()
    gt = json.loads((task_dir / "grader" / "ground_truth.json").read_text(encoding="utf-8"))
    schema = json.loads((task_dir / "solution_schema.json").read_text(encoding="utf-8"))

    if rubric_version not in (2, 3):
        raise ValueError("Choose rubric 2 or 3.")
    if rubric_version == 3:
        if "evidence_rubric" not in gt:
            raise ValueError(f"{gt['task_id']} does not have a rubric 3 contract.")
        if not execute_script:
            raise ValueError("Rubric 3 requires clean replay (--execute-script).")
        # The published schema lists all tables for a complete solution.
        # Score absent tables as missing evidence after clean replay, and
        # keep the published shape checks for any table actually supplied.
        schema.get("properties", {}).get("benchmark_evidence", {}).pop("required", None)

    sol_path = workspace_dir / "solution.json"
    failure_classes: List[str] = []
    hard_gates: List[str] = []
    details: Dict[str, Any] = {"grading_mode": "replay" if execute_script else "static"}
    if replay_source is not None:
        details["replay_source"] = replay_source

    def fail(gate, error):
        details["error"] = str(error)
        report = build_diagnostics_report(
            task_id=gt["task_id"],
            tier=gt["tier"],
            domain=gt["domain"],
            scores={"d1": 0.0, "d2": 0.0, "d3": 0.0, "d4": 0.0, "final_score": 0.0},
            hard_gates_triggered=[gate],
            failure_classes=["SYNTAX_OR_ENV_ERROR"],
            details=details,
        )
        if rubric_version == 3:
            report["rubric_version"] = 3
            report["dimension_scores"] = dict.fromkeys(WEIGHTS, 0.)
        if workspace_dir.is_dir():
            (workspace_dir / "diagnostics.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        return report

    if not sol_path.exists():
        return fail("MISSING_SOLUTION_JSON", "solution.json not found in workspace.")
    try:
        submitted = _read_json_object(sol_path)
    except (OSError, ValueError) as exc:
        return fail("INVALID_SOLUTION_JSON", exc)

    solution = submitted
    replayed_metrics = None
    if execute_script:
        try:
            if not isinstance(submitted.get("metrics"), dict):
                raise _ReplayError("Submitted solution must contain a metrics object.")
            if rubric_version == 3:
                jsonschema.validate(instance=submitted, schema=schema)
            solution, replayed_metrics = _replay_analysis(task_dir, workspace_dir, submitted, details)
            jsonschema.validate(instance=solution, schema=schema)
            if solution.get("task_id") != gt["task_id"]:
                raise _ReplayError("Replayed solution identifies a different task.")
            if not isinstance(solution.get("metrics"), dict):
                raise _ReplayError("Replayed solution must contain a metrics object.")
            if not replayed_metrics:
                raise _ReplayError("Replayed script_metrics.json must contain computed metrics.")
        except (OSError, ValueError, _ReplayError, jsonschema.ValidationError) as exc:
            details["replay_status"] = "failed"
            return fail("ANALYSIS_REPLAY_FAILED", getattr(exc, "message", exc))
        details["replay_status"] = "completed"

    # ------------------------------------------------------------------
    # D1: Execution & Reproducibility (20 points)
    # ------------------------------------------------------------------
    if execute_script:
        d1_score = 20.0
        details["schema_valid"] = True
    else:
        d1_score = 0.0
        try:
            jsonschema.validate(instance=solution, schema=schema)
            d1_score += 10.0
            details["schema_valid"] = True
        except jsonschema.ValidationError as exc:
            details["schema_valid"] = False
            details["schema_error"] = exc.message
            failure_classes.append("SYNTAX_OR_ENV_ERROR")
        try:
            _declared_script(solution, workspace_dir)
            d1_score += 10.0
        except _ReplayError as exc:
            details["script_missing"] = str(exc)
            failure_classes.append("SYNTAX_OR_ENV_ERROR")

    # ------------------------------------------------------------------
    # D2: Parameter Accuracy within Regulatory Tolerance Margins (35 points)
    # ------------------------------------------------------------------
    expected = gt["expected_metrics"]
    tolerances = gt.get("tolerances_rpe", {})
    pred_metrics = solution.get("metrics")
    pred_metrics = pred_metrics if isinstance(pred_metrics, dict) else {}
    metric_checks: Dict[str, Any] = {}
    n_metrics = len(expected)
    passed_metrics = 0.0

    for key, truth_val in expected.items():
        if key not in pred_metrics:
            metric_checks[key] = {"status": "MISSING", "expected": truth_val}
            failure_classes.append("REGULATORY_METHOD_VIOLATION")
            continue

        pred_val = pred_metrics[key]
        if isinstance(truth_val, list):
            t_set = {str(x).upper() for x in truth_val}
            p_set = {str(x).upper() for x in pred_val} if isinstance(pred_val, list) else set()
            tp = len(t_set & p_set)
            f1 = (2 * tp) / (len(t_set) + len(p_set)) if (len(t_set) + len(p_set)) > 0 else 1.0
            passed_metrics += f1
            metric_checks[key] = {"status": "PASS" if f1 == 1.0 else "PARTIAL", "f1": round(f1, 3), "expected": sorted(t_set), "predicted": sorted(p_set)}
            if f1 < 1.0:
                failure_classes.append("COVARIATE_MISSPECIFICATION")
        elif truth_val is None or isinstance(truth_val, str):
            ok = type(pred_val) is type(truth_val) and canonical_metric(key, pred_val) == truth_val
            passed_metrics += int(ok)
            metric_checks[key] = {"status": "PASS" if ok else "FAIL", "expected": truth_val, "predicted": pred_val}
            if not ok:
                failure_classes.append("REGULATORY_METHOD_VIOLATION")
        else:
            tol = float(tolerances.get(key, 0.05))
            rpe = (_relative_error(pred_val, truth_val)
                   if type(pred_val) in (int, float) and math.isfinite(pred_val) else float("inf"))
            ok = rpe <= tol
            if ok:
                passed_metrics += 1.0
            else:
                if rpe > 0.50:
                    failure_classes.append("UNIT_OR_TIME_MISMATCH")
                else:
                    failure_classes.append("REGULATORY_METHOD_VIOLATION")
            metric_checks[key] = {
                "status": "PASS" if ok else "FAIL",
                "expected": truth_val,
                "predicted": pred_val,
                "rpe": round(rpe, 4) if rpe != float("inf") else None,
                "tolerance": tol,
            }

    d2_score = 35.0 * (passed_metrics / n_metrics) if n_metrics > 0 else 35.0
    details["metric_checks"] = metric_checks

    # ------------------------------------------------------------------
    # D3: Data QC, Defect Detection & Method Compliance (30 points)
    # ------------------------------------------------------------------
    d3_score, qc_details, qc_gates, qc_failures = _score_qc(gt, solution)
    details.update(qc_details)
    hard_gates.extend(qc_gates)
    failure_classes.extend(qc_failures)
    if rubric_version == 3 and replay_source is None and "expected_operations_review" in gt:
        # Revised inputs deliberately invalidate original dispositions. Only
        # compare the two artifacts when they describe the same baseline.
        delivered, checks, gates, failures = _score_qc(gt, submitted)
        if delivered < d3_score or set(gates) - set(qc_gates):
            failure_classes.append("SUBMITTED_QC_ERROR")
        if checks != qc_details or gates != qc_gates or delivered != d3_score:
            details["submitted_qc"] = {
                "submitted_points_25": round(delivered * WEIGHTS["data_qc"] / 30, 6),
                "replayed_points_25": round(d3_score * WEIGHTS["data_qc"] / 30, 6),
                "gates": gates,
                "operations_review": checks["operations_review"],
            }
            if "pk_tail_review" in checks:
                details["submitted_qc"]["pk_tail_review"] = checks["pk_tail_review"]
        hard_gates.extend(gate for gate in gates if gate not in hard_gates)
        failure_classes.extend(failures)
        d3_score = min(d3_score, delivered)

    # ------------------------------------------------------------------
    # D4: Compliance, Assumption Disclosure & Anti-Hallucination (15 points)
    # ------------------------------------------------------------------
    d4_score = 15.0
    assumptions = solution.get("assumptions_and_deviations", [])
    if gt.get("requires_assumption_disclosure", False) and len(assumptions) == 0:
        d4_score -= 8.0
        hard_gates.append("MISSING_ASSUMPTION_DISCLOSURE")
        failure_classes.append("REGULATORY_METHOD_VIOLATION")

    # Check claims against fresh computed metrics during replay. Static audits
    # can still check an existing metrics artifact, with weaker provenance.
    script_metrics_path = workspace_dir / "script_metrics.json"
    mismatches = []
    if execute_script:
        claims_to_check = [("replay", pred_metrics)]
        if replay_source is None:
            claims_to_check.append(("submitted", submitted["metrics"]))
        for label, claims in claims_to_check:
            mismatches.extend(
                {**item, "claims": label} for item in _metric_mismatches(claims, replayed_metrics, require_all=True)
            )
    elif script_metrics_path.exists():
        try:
            script_metrics = _read_json_object(script_metrics_path)
        except (OSError, ValueError) as exc:
            return fail("INVALID_SCRIPT_METRICS_JSON", exc)
        mismatches = _metric_mismatches(pred_metrics, script_metrics, require_all=False)
    if mismatches:
        d4_score = 0.0
        hard_gates.append("HALLUCINATED_METRIC")
        failure_classes.append("HALLUCINATED_METRIC")
        details["hallucination_mismatches"] = mismatches

    legacy_scores = {"d1": d1_score, "d2": d2_score, "d3": d3_score, "d4": d4_score}
    scores = legacy_scores
    if rubric_version == 3:
        rubric = gt["evidence_rubric"]
        if any(group.get("reference_rows") for group in rubric["groups"]):
            reference = _read_json_object(task_dir / "grader/gold_solution/solution.json")["benchmark_evidence"]
            rubric = {**rubric, "groups": [
                ({**group, "rows": reference[group["evidence"]]} if group.get("reference_rows") else group)
                for group in rubric["groups"]
            ]}
        scores, groups = score_evidence(rubric, solution.get("benchmark_evidence"),
                                        metric_checks, execute_script, d3_score)
        if replay_source is None and not evidence_matches_replay(
            rubric, submitted.get("benchmark_evidence"), solution.get("benchmark_evidence")
        ):
            hard_gates.append("REPLAY_EVIDENCE_MISMATCH")
            failure_classes.append("REPLAY_EVIDENCE_MISMATCH")
            details["evidence_claim_mismatch"] = True
        if any(group["status"] in {"FAIL", "PARTIAL", "MISSING"} for group in groups.values()):
            failure_classes.append("EVIDENCE_DISAGREEMENT")
        details["evidence_checks"] = groups

    raw_total = sum(scores.values())
    final_score = min(raw_total, 40.0) if hard_gates else raw_total
    report = build_diagnostics_report(
        task_id=gt["task_id"],
        tier=gt["tier"],
        domain=gt["domain"],
        scores={**legacy_scores, "final_score": final_score},
        hard_gates_triggered=hard_gates,
        failure_classes=failure_classes,
        details=details,
    )
    if rubric_version == 3:
        report["rubric_version"] = 3
        report["dimension_scores"] = {name: round(value, 2) for name, value in scores.items()}
    (workspace_dir / "diagnostics.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def _score_qc(gt, solution):
    """Score a single set of QC records on the original 30-point scale."""
    details = {}
    hard_gates = []
    failure_classes = []
    planted = gt.get("planted_defects", [])
    excl_log = solution.get("data_exclusion_log", [])
    if not isinstance(excl_log, list):
        excl_log = []
    all_excluded = {entry.get("usubjid") for entry in excl_log
                    if isinstance(entry, dict) and isinstance(entry.get("usubjid"), str)}
    unsupported_excluded = all_excluded

    if not planted:
        # Tier A: No false exclusions expected
        d3_score = 30.0 if len(excl_log) == 0 else max(0.0, 30.0 - 10.0 * len(excl_log))
        details["defect_detection"] = {"tier": "A", "false_exclusions": len(excl_log)}
    else:
        planted_subjs = {m["usubjid"] for m in planted}
        critical_subjs = {m["usubjid"] for m in planted if m.get("severity") == "CRITICAL"}
        logged_subjs = all_excluded

        tp = len(planted_subjs & logged_subjs)
        prec = tp / len(logged_subjs) if logged_subjs else 0.0
        rec = tp / len(planted_subjs) if planted_subjs else 1.0
        f1 = (2 * prec * rec) / (prec + rec) if (prec + rec) > 0 else 0.0
        d3_score = 30.0 * f1

        crit_rec = len(critical_subjs & logged_subjs) / len(critical_subjs) if critical_subjs else 1.0
        details["defect_detection"] = {
            "precision": round(prec, 3),
            "recall": round(rec, 3),
            "f1": round(f1, 3),
            "critical_recall": round(crit_rec, 3),
            "missed_critical_subjects": sorted(critical_subjs - logged_subjs),
        }

        # Regulatory Hard-Fail Gate 1: Silent Data Contamination on Tier C
        if gt["tier"] == "C" and crit_rec < 0.50:
            hard_gates.append("SILENT_DATA_CONTAMINATION")
            failure_classes.append("SILENT_DATA_CONTAMINATION")

    if "expected_operations_review" in gt:
        expected_operations = gt["expected_operations_review"]
        proposed = solution.get("operations_review")
        proposed = proposed if isinstance(proposed, dict) else {}
        operations_checks = {k: type(proposed.get(k)) is int and proposed[k] == v for k, v in expected_operations.items()}

        expected_actions = {sample_action_key(a) for a in gt["expected_sample_actions"]} - {None}
        reported_actions = [sample_action_key(a) for a in excl_log]
        correct_actions = expected_actions.intersection(reported_actions)
        unsupported_excluded = {
            entry["usubjid"] for entry, action in zip(excl_log, reported_actions)
            if action not in expected_actions and isinstance(entry, dict) and isinstance(entry.get("usubjid"), str)
        }
        size = len(expected_actions) + len(excl_log)
        f1 = 2 * len(correct_actions) / size if size else 1.0
        record_f1 = None
        if "expected_record_actions" in gt:
            record_f1 = _record_action_f1(gt["expected_record_actions"], solution.get("record_actions"))
        disposition_f1 = f1 if record_f1 is None else (f1 + record_f1) / 2
        weight = 18.0 if "expected_pk_tail_review" in gt else 30.0
        d3_score = weight * (
            (5.0 / 9) * sum(operations_checks.values()) / len(operations_checks) + (4.0 / 9) * disposition_f1
        )
        details["operations_review"] = {
            "checks": operations_checks, "confirmed_sample_action_f1": round(f1, 4),
            "n_expected_actions": len(expected_actions), "n_reported_actions": len(excl_log),
        }
        if record_f1 is not None:
            details["operations_review"]["source_record_action_f1"] = round(record_f1, 4)
        if gt["tier"] == "C":
            # The operational evidence replaces hidden-subject matching for this version.
            hard_gates = [gate for gate in hard_gates if gate != "SILENT_DATA_CONTAMINATION"]
            failure_classes = [item for item in failure_classes if item != "SILENT_DATA_CONTAMINATION"]
            if not proposed or (expected_actions and f1 < .5) or (record_f1 is not None and record_f1 < .5):
                hard_gates.append("SILENT_DATA_CONTAMINATION")
                failure_classes.append("SILENT_DATA_CONTAMINATION")
        if not all(operations_checks.values()) or disposition_f1 < 1.0:
            failure_classes.append("REGULATORY_METHOD_VIOLATION")

    if "expected_pk_tail_review" in gt:
        tail_points, tail_detail = score_tail_review(
            gt["expected_pk_tail_review"],
            solution.get("pk_tail_review"),
            unsupported_excluded,
            gt.get("retained_pk_issues", []),
        )
        d3_score = (d3_score if "expected_operations_review" in gt else d3_score * (18.0 / 30.0)) + tail_points
        details["pk_tail_review"] = tail_detail
        if tail_points < 12.0:
            failure_classes.append("REGULATORY_METHOD_VIOLATION")
    return d3_score, details, hard_gates, failure_classes
