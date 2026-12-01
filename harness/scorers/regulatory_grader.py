"""Deterministic FDA/EMA/ICH M15-Aligned Regulatory Grader (D1-D4 + Hard-Fail Gates)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any, Dict, List
import jsonschema

from harness.diagnostics import build_diagnostics_report


def _relative_error(pred: float, truth: float) -> float:
    if truth == 0.0:
        return 0.0 if pred == 0.0 else 1.0
    return abs(pred - truth) / abs(truth)


def grade_workspace(task_dir: Path, workspace_dir: Path, execute_script: bool = False) -> Dict[str, Any]:
    """Deterministically grade an agent's workspace output against hidden ground truth."""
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
            proc = subprocess.run(["python3", str(script_file)], cwd=workspace_dir, capture_output=True, text=True, timeout=120)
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
        else:
            tol = float(tolerances.get(key, 0.05))
            rpe = _relative_error(float(pred_val), float(truth_val))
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
                "rpe": round(rpe, 4),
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
