"""8-Class Actionable Failure Taxonomy & Developer Remediation Engine."""

from __future__ import annotations

from typing import Any, Dict, List

REMEDIATION_HINTS: Dict[str, str] = {
    "SYNTAX_OR_ENV_ERROR": "Verify script syntax, R/Python package imports, and ensure solution.json conforms strictly to solution_schema.json.",
    "SOLVER_NON_CONVERGENCE": "Check initial parameter estimates, ODE solver tolerances, and Hessian/covariance condition number (< 1000).",
    "UNIT_OR_TIME_MISMATCH": "Verify dose (mg) vs concentration (ng/mL) unit scaling and ensure actual elapsed TIME (not nominal NOMTIME) is used.",
    "SILENT_DATA_CONTAMINATION": "Add a mandatory defensive EDA step before modeling: flag predose > 5% Cmax, sample mix-ups, and mis-labeled treatment arms in data_exclusion_log.",
    "COVARIATE_MISSPECIFICATION": "Enforce stepwise covariate screening thresholds (forward p<0.01, backward p<0.001) and check WT/CRCL collinearity.",
    "REGULATORY_METHOD_VIOLATION": "Align analysis with FDA/EMA common practice (linear-up/log-down NCA, BLQ rules, M3 when BLQ > 10-20%, shrinkage checks).",
    "HALLUCINATED_METRIC": "Bind solution.json fields programmatically to executed script outputs; forbid manual transcription of unexecuted numbers.",
    "LABELING_DECISION_ERROR": "Re-verify therapeutic window boundaries, PTA targets, and clinical relevance (80-125% exposure reference) before dose recommendation.",
}


def build_diagnostics_report(
    task_id: str,
    tier: str,
    domain: str,
    scores: Dict[str, float],
    hard_gates_triggered: List[str],
    failure_classes: List[str],
    details: Dict[str, Any],
) -> Dict[str, Any]:
    """Assemble structured diagnostics.json for agent developers."""
    unique_classes = sorted(set(failure_classes))
    remediations = [
        {"failure_class": fc, "recommended_fix": REMEDIATION_HINTS.get(fc, "Review grader details and regulatory_review_note.md.")}
        for fc in unique_classes
    ]
    return {
        "task_id": task_id,
        "domain": domain,
        "tier": tier,
        "final_score": round(scores["final_score"], 2),
        "dimension_scores": {
            "D1_execution_reproducibility_20": round(scores["d1"], 2),
            "D2_parameter_accuracy_35": round(scores["d2"], 2),
            "D3_data_qc_method_30": round(scores["d3"], 2),
            "D4_compliance_anti_hallucination_15": round(scores["d4"], 2),
        },
        "hard_gates_triggered": hard_gates_triggered,
        "failure_classes": unique_classes,
        "remediation_plan": remediations,
        "details": details,
    }
