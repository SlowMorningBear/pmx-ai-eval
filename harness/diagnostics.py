"""8-Class Actionable Failure Taxonomy & Developer Remediation Engine."""

from __future__ import annotations

from typing import Any, Dict, List

REMEDIATION_HINTS: Dict[str, str] = {
    "SYNTAX_OR_ENV_ERROR": "Verify script syntax, R/Python package imports, and ensure solution.json conforms strictly to solution_schema.json.",
    "SOLVER_NON_CONVERGENCE": "Check initial parameter estimates, ODE solver tolerances, and Hessian/covariance condition number (< 1000).",
    "UNIT_OR_TIME_MISMATCH": "Verify dose (mg) vs concentration (ng/mL) unit scaling and ensure actual elapsed TIME (not nominal NOMTIME) is used.",
    "SILENT_DATA_CONTAMINATION": "Reconcile the source ledgers and log each required sample disposition. Apply exclusions at the scope prescribed by the task.",
    "COVARIATE_MISSPECIFICATION": "Check the task-specific covariate definitions, transformations, and analysis population.",
    "REGULATORY_METHOD_VIOLATION": "Check the documented estimand, endpoint-specific population, integration window, and BLQ handling.",
    "HALLUCINATED_METRIC": "Bind solution.json fields programmatically to executed script outputs; forbid manual transcription of unexecuted numbers.",
    "EVIDENCE_DISAGREEMENT": "Review the keyed evidence groups, affected analysis population, and independent checks in the score report.",
    "SUBMITTED_QC_ERROR": "Compare the delivered and regenerated QC records. Check cohort counts, exclusions and tail findings before submitting solution.json.",
    "REPLAY_EVIDENCE_MISMATCH": "Generate the same evidence from the submitted script and the exported public inputs.",
    "LABELING_DECISION_ERROR": "Check the task's decision rule, its uncertainty interval, and the limits of the evidence for the requested conclusion.",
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
