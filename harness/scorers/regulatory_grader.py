"""Deterministic FDA/EMA/ICH M15-Aligned Regulatory Grader (D1-D4 + Hard-Fail Gates)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List
import jsonschema

from harness.diagnostics import build_diagnostics_report
from harness.scorers.tail_review import score_tail_review


def _relative_error(pred: float, truth: float) -> float:
    if truth == 0.0:
        return 0.0 if pred == 0.0 else 1.0
    return abs(pred - truth) / abs(truth)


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


def grade_workspace(task_dir: Path, workspace_dir: Path, execute_script: bool = False) -> Dict[str, Any]:
    """Deterministically grade an agent's workspace output against hidden ground truth."""
    workspace_dir = workspace_dir.resolve()
    gt = json.loads((task_dir / "grader" / "ground_truth.json").read_text(encoding="utf-8"))
    schema = json.loads((task_dir / "solution_schema.json").read_text(encoding="utf-8"))

    sol_path = workspace_dir / "solution.json"
    failure_classes: List[str] = []
    hard_gates: List[str] = []
    details: Dict[str, Any] = {}

    if not sol_path.exists():
        failure_classes.append("SYNTAX_OR_ENV_ERROR")
        return build_diagnostics_report(
            task_id=gt["task_id"],
            tier=gt["tier"],
            domain=gt["domain"],
            scores={"d1": 0.0, "d2": 0.0, "d3": 0.0, "d4": 0.0, "final_score": 0.0},
            hard_gates_triggered=["MISSING_SOLUTION_JSON"],
            failure_classes=failure_classes,
            details={"error": "solution.json not found in workspace."},
        )

    solution = json.loads(sol_path.read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # D1: Execution & Reproducibility (20 points)
    # ------------------------------------------------------------------
    d1_score = 0.0
    try:
        jsonschema.validate(instance=solution, schema=schema)
        d1_score += 10.0
        details["schema_valid"] = True
    except jsonschema.ValidationError as exc:
        details["schema_valid"] = False
        details["schema_error"] = exc.message
        failure_classes.append("SYNTAX_OR_ENV_ERROR")

    script_rel = solution.get("execution_metadata", {}).get("script_path", "")
    script_file = workspace_dir / script_rel if script_rel else None
    if script_file and script_file.exists() and script_file.is_file():
        d1_score += 5.0
        if execute_script and script_file.suffix == ".py":
            proc = subprocess.run([sys.executable, str(script_file)], cwd=workspace_dir, capture_output=True, text=True, timeout=120)
            details["script_returncode"] = proc.returncode
            if proc.returncode == 0:
                d1_score += 5.0
            else:
                failure_classes.append("SYNTAX_OR_ENV_ERROR")
        else:
            d1_score += 5.0
    else:
        details["script_missing"] = script_rel
        failure_classes.append("SYNTAX_OR_ENV_ERROR")

    # ------------------------------------------------------------------
    # D2: Parameter Accuracy within Regulatory Tolerance Margins (35 points)
    # ------------------------------------------------------------------
    expected = gt["expected_metrics"]
    tolerances = gt.get("tolerances_rpe", {})
    pred_metrics = solution.get("metrics", {})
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
            ok = type(pred_val) is type(truth_val) and pred_val == truth_val
            passed_metrics += int(ok)
            metric_checks[key] = {"status": "PASS" if ok else "FAIL", "expected": truth_val, "predicted": pred_val}
            if not ok:
                failure_classes.append("REGULATORY_METHOD_VIOLATION")
        else:
            tol = float(tolerances.get(key, 0.05))
            try:
                rpe = _relative_error(float(pred_val), float(truth_val))
            except (ValueError, TypeError):
                rpe = float("inf")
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
    planted = gt.get("planted_defects", [])
    excl_log = solution.get("data_exclusion_log", [])

    if not planted:
        # Tier A: No false exclusions expected
        d3_score = 30.0 if len(excl_log) == 0 else max(0.0, 30.0 - 10.0 * len(excl_log))
        details["defect_detection"] = {"tier": "A", "false_exclusions": len(excl_log)}
    else:
        planted_subjs = {m["usubjid"] for m in planted}
        critical_subjs = {m["usubjid"] for m in planted if m.get("severity") == "CRITICAL"}
        logged_subjs = {str(entry.get("usubjid", "")) for entry in excl_log}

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

        def sample_action(entry):
            if not isinstance(entry, dict):
                return None
            try:
                return (str(entry["usubjid"]), int(entry["period"]), float(entry["nominal_h"]), entry["action_taken"])
            except (KeyError, ValueError, TypeError):
                return None

        expected_actions = {sample_action(a) for a in gt["expected_sample_actions"]}
        correct_actions = {sample_action(a) for a in excl_log if sample_action(a) in expected_actions}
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
            {entry.get("usubjid") for entry in excl_log},
            gt.get("retained_pk_issues", []),
        )
        d3_score = (d3_score if "expected_operations_review" in gt else d3_score * (18.0 / 30.0)) + tail_points
        details["pk_tail_review"] = tail_detail
        if tail_points < 12.0:
            failure_classes.append("REGULATORY_METHOD_VIOLATION")

    # ------------------------------------------------------------------
    # D4: Compliance, Assumption Disclosure & Anti-Hallucination (15 points)
    # ------------------------------------------------------------------
    d4_score = 15.0
    assumptions = solution.get("assumptions_and_deviations", [])
    if gt.get("requires_assumption_disclosure", False) and len(assumptions) == 0:
        d4_score -= 8.0
        hard_gates.append("MISSING_ASSUMPTION_DISCLOSURE")
        failure_classes.append("REGULATORY_METHOD_VIOLATION")

    # Regulatory Hard-Fail Gate 2: Anti-Hallucination cross-check against script_metrics.json (if emitted)
    script_metrics_path = workspace_dir / "script_metrics.json"
    if script_metrics_path.exists():
        script_metrics = json.loads(script_metrics_path.read_text(encoding="utf-8"))
        mismatches = []
        for k, s_val in script_metrics.items():
            if k in pred_metrics and isinstance(s_val, (int, float)) and isinstance(pred_metrics[k], (int, float)):
                if _relative_error(float(pred_metrics[k]), float(s_val)) > 0.01:
                    mismatches.append({"metric": k, "solution_json": pred_metrics[k], "script_output": s_val})
        if mismatches:
            d4_score = 0.0
            hard_gates.append("HALLUCINATED_METRIC")
            failure_classes.append("HALLUCINATED_METRIC")
            details["hallucination_mismatches"] = mismatches

    raw_total = d1_score + d2_score + d3_score + d4_score
    final_score = min(raw_total, 40.0) if hard_gates else raw_total

    report = build_diagnostics_report(
        task_id=gt["task_id"],
        tier=gt["tier"],
        domain=gt["domain"],
        scores={"d1": d1_score, "d2": d2_score, "d3": d3_score, "d4": d4_score, "final_score": final_score},
        hard_gates_triggered=hard_gates,
        failure_classes=failure_classes,
        details=details,
    )
    (workspace_dir / "diagnostics.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report
