"""Public scoring specifications for 174."""


def diagnostic_sections():
    def table(keys, dimension, weight, instructions, text, counts="", values="", **rules):
        props = {k: {"type": "string"} for k in text.split()}
        props.update({k: {"type": "integer", "minimum": 0} for k in counts.split()})
        props.update({k: {"type": ["number", "null"]} for k in values.split()})
        tol = {k: .0002 if k == "condition" else .00001 for k in values.split()}
        return dict(keys=keys.split(), dimension=dimension, properties=props, weight=weight,
                    instructions=instructions, relative_tolerance=tol, absolute_tolerance=tol, **rules)

    return {
        "diag_support": table("panel partition", "analysis_population", 2,
            "Use docs/diagnostic_plan.md for all five tables. Count complete panels by partition.",
            "panel partition", "subjects samples blq late reduced", exact=True),
        "diag_fit": table("panel model", "calculation", 4,
            "Score two-start fits with joint censoring, covariance and validation. Requires correct support.",
            "panel model status", "converged",
            "theta omega sigma_early sigma_late v_f cl_f loglik aic condition se_theta shrinkage validation_nll",
            depends_on="diag_support"),
        "diag_choice": table("panel", "diagnostics", 2,
            "Apply the calibration AIC rule before validation.", "panel selected",
            values="delta_aic validation_gain"),
        "diag_residual": table("panel model sample_id", "diagnostics", 2,
            "Report all calibration samples for qualified fits. Preserve BLQ with null residual.",
            "panel model sample_id", values="actual_h pred residual"),
        "diag_vpc": table("panel model nominal_h", "diagnostics", 3,
            "Prediction-corrected calibration checks for qualified fits. Use the prescribed random numbers.",
            "panel model", "n blq supported",
            "nominal_h target blq_lo blq_hi q10 q10_lo q10_hi q50 q50_lo q50_hi q90 q90_lo q90_hi"),
    }
