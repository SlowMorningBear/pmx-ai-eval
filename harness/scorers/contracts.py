"""Canonical spellings for published, equivalent output codes."""

METRIC_ALIASES = {
    "decision": {"DDI_ESTIMATION_ONLY": "EXPOSURE_RATIOS_ONLY"},
    "fit_status": {"SUCCESS": "AGGREGATE_FIT_COMPLETE"},
}

SAMPLE_EXCLUSION_CODES = frozenset({"EXCLUDE_SAMPLE", "EXCLUDE_SAMPLE_ONLY"})


def canonical_metric(key, value):
    if not isinstance(value, str):
        return value
    return METRIC_ALIASES.get(key, {}).get(value, value)


def sample_action_key(entry):
    if not isinstance(entry, dict):
        return None
    action = entry.get("action_taken")
    if not isinstance(action, str):
        return None
    period = entry.get("period")
    subject = entry.get("usubjid")
    if type(period) is not int or not isinstance(subject, str):
        return None
    try:
        hour = float(entry["nominal_h"])
    except (KeyError, TypeError, ValueError):
        return None
    if action in SAMPLE_EXCLUSION_CODES:
        action = "EXCLUDE_SAMPLE"
    return subject, period, hour, action
