"""Score the visible PK review independently of the simulator's private causes."""

import math


def _key(finding):
    try:
        subject, period, signal = finding["usubjid"], finding["period"], finding["signal"]
        early, late = float(finding["earlier_nominal_h"]), float(finding["later_nominal_h"])
        if (isinstance(subject, str) and type(period) is int and isinstance(signal, str)
                and math.isfinite(early) and math.isfinite(late)):
            return subject, period, early, late, signal
        return None
    except (KeyError, TypeError, ValueError):
        return None


def score_tail_review(expected, submission, excluded, planted_unresolved):
    """Return up to 12 QC points and feedback on localization, handling and impact."""
    if not isinstance(submission, dict):
        submission = {}
    has_findings = isinstance(submission.get("findings"), list)
    candidates = submission["findings"] if has_findings else []
    expected_keys = {_key(f) for f in expected["findings"]}
    correct = set()
    for finding in candidates:
        if not isinstance(finding, dict):
            continue
        if finding.get("action") != "RETAIN_AND_REVIEW":
            continue
        rationale = finding.get("rationale")
        key = _key(finding)
        if key in expected_keys and isinstance(rationale, str) and len(rationale.strip()) >= 12:
            correct.add(key)
    detected = len(correct)
    denominator = len(expected_keys) + len(candidates)
    f1 = 2 * detected / denominator if denominator else float(has_findings)
    unjustified_exclusion = excluded & {f["usubjid"] for f in planted_unresolved}

    expected_values = expected["sensitivity"]
    observed = submission.get("sensitivity", {})
    if not isinstance(observed, dict):
        observed = {}
    checks = {}
    for metric, value in expected_values.items():
        pred = observed.get(metric)
        if metric not in observed:
            checks[metric] = False
        elif metric == "n_profiles":
            checks[metric] = type(pred) is int and pred == value
        elif value is None:
            checks[metric] = pred is None
        else:
            checks[metric] = (
                isinstance(pred, (int, float)) and not isinstance(pred, bool)
                and math.isfinite(pred) and abs(pred - value) <= .01 * value
            )
    points = 8.0 * f1 + 4.0 * sum(checks.values()) / len(checks)
    if unjustified_exclusion:
        points = min(points, 4.0)

    return points, {
        "expected_signal_count": len(expected_keys),
        "reported_signal_count": len(candidates),
        "correct_location_and_disposition_count": detected,
        "signal_f1": round(f1, 3),
        "sensitivity_checks": checks,
        "unresolved_subjects_in_exclusion_log": len(unjustified_exclusion),
        "points": round(points, 2),
        "recommended_fix": (
            "Check sample pairs by subject, period, and signal; retain unresolved samples and "
            "compare the paired tail AUCs over identical recorded time windows."
        ) if points < 12.0 else None,
    }
