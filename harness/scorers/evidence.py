"""Score prespecified evidence from a replayed analysis using a versioned rubric."""

from __future__ import annotations

from collections import Counter
from math import fsum, isclose, ulp

from harness.scorers.trial import check_stochastic_table


WEIGHTS = {
    "execution": 15,
    "data_qc": 25,
    "analysis_population": 20,
    "calculation": 25,
    "diagnostics": 15,
}
GROUP_DIMENSIONS = ("analysis_population", "calculation", "diagnostics")


def _key(row, fields):
    if not isinstance(row, dict):
        return None
    values = tuple(row.get(field) for field in fields)
    return values if all(type(value) in (str, int, float) for value in values) else None


def _matches(actual, expected, relative, absolute):
    if type(expected) in (int, float) and type(actual) in (int, float):
        return isclose(actual, expected, rel_tol=0, abs_tol=abs(expected) * relative + absolute)
    return type(actual) is type(expected) and actual == expected


def _pbpk_mass_ok(actual, reference, tolerance):
    """Compare submitted amounts with the verified cumulative dose at this event time."""
    dose = reference["dose_to_date_mg"]
    if dose is None:
        return all(actual.get(k) is None for k in reference if k not in ("scenario_id", "time_h"))
    states = ["gut_mg", "blood_mg", "liver_mg", "muscle_mg", "metabolized_mg", "fecal_mg"]
    if "bile_mg" in reference:
        states.append("bile_mg")
    if any(type(actual.get(k)) not in (int, float)
           for k in [*states, "mass_residual_mg", "dose_to_date_mg"]):
        return False
    if actual["dose_to_date_mg"] != dose or any(not -tolerance <= actual[k] <= dose+tolerance for k in states):
        return False
    # Include the negative dose in the compensated sum. Allow only floating-point
    # roundoff on the two computed quantities at the inclusive boundary.
    gap = fsum([*(actual[k] for k in states), -dose])
    reported = actual["mass_residual_mg"]
    limit = tolerance + 4 * ulp(float(dose))
    return abs(reported) <= tolerance and abs(gap) <= limit and abs(gap - reported) <= limit


def _score_rows(group, submitted):
    key_fields = group["keys"]
    targets = {_key(row, key_fields): row for row in group["rows"]}
    if None in targets or len(targets) != len(group["rows"]):
        raise ValueError(f"Invalid reference keys for evidence group {group['id']}.")
    if not isinstance(submitted, list):
        return 0., {"status": "MISSING", "expected_rows": len(targets)}

    counts = Counter(_key(row, key_fields) for row in submitted)
    unique = {}
    for row in submitted:
        key = _key(row, key_fields)
        if key is not None and counts[key] == 1:
            unique[key] = row
    balance_failures = 0
    matches = 0
    examples = []
    fields = Counter()
    relative = group.get("relative_tolerance", {})
    absolute = group.get("absolute_tolerance", {})
    partial_nulls = set(group.get("allow_partial_for_null_fields", ()))
    invalid_keys = unique.keys() != targets.keys() or len(unique) != len(submitted)
    strict_disagreement = invalid_keys
    for key in sorted(targets, key=str):
        actual = unique.get(key)
        if actual is None:
            if len(examples) < 5:
                examples.append({"key": key, "reason": "MISSING_OR_DUPLICATE"})
            continue
        reference = targets[key]
        failures = [field for field, value in reference.items()
                    if field not in actual or not _matches(actual[field], value, relative.get(field, 0.), absolute.get(field, 0.))]
        if "pbpk_balance_mg" in group and not _pbpk_mass_ok(actual, reference, group["pbpk_balance_mg"]):
            balance_failures += 1
            failures.append("pbpk_mass_balance")
        fields.update(failures)
        if failures:
            strict_disagreement |= any(field not in partial_nulls or reference[field] is not None
                                       for field in failures)
            if len(examples) < 5:
                examples.append({"key": key, "fields": failures})
        else:
            matches += 1
    total = len(targets) + len(submitted)
    fraction = 2 * matches / total if total else 1.
    if "pbpk_balance_mg" in group and invalid_keys:
        fields["pbpk_prediction_keys"] += 1
    if balance_failures or ("pbpk_balance_mg" in group and invalid_keys):
        fraction = 0.
    return (0. if group.get("exact") and strict_disagreement else fraction), {
        "status": "PASS" if fraction == 1. else "PARTIAL" if fraction else "FAIL",
        "expected_rows": len(targets),
        "submitted_rows": len(submitted),
        "matched_rows": matches,
        "extra_or_invalid_rows": sum(count for key, count in counts.items() if key not in targets),
        "duplicate_rows": sum(count - 1 for key, count in counts.items() if key is not None),
        "field_mismatch_counts": dict(fields),
        "examples": examples,
    }


def score_evidence(rubric, evidence, metric_checks, replayed, qc_points):
    """Score one task. Dependent checks are reported separately when scope fails."""
    if rubric.get("version") != 3:
        raise ValueError("Invalid evidence rubric version.")
    groups = rubric["groups"]
    declared = {}
    for group in groups:
        name, dimension = group["id"], group["dimension"]
        if name in declared or dimension not in GROUP_DIMENSIONS or group["weight"] <= 0:
            raise ValueError(f"Invalid evidence group {name}.")
        if ("evidence" in group) == ("metrics" in group):
            raise ValueError(f"Evidence group {name} needs exactly one scoring source.")
        dependencies = group.get("depends_on")
        if dependencies is not None and declared.get(dependencies) != "analysis_population":
            raise ValueError(f"Evidence group {name} needs an earlier population dependency.")
        if "metrics" in group and not group["metrics"]:
            raise ValueError(f"Evidence group {name} has no metrics.")
        declared[name] = dimension
    independent = {group["dimension"] for group in groups if "depends_on" not in group}
    if independent != set(GROUP_DIMENSIONS):
        raise ValueError("Each evidence dimension needs an independent check.")

    results = {}
    weights = Counter()
    earned = Counter()
    evidence = evidence if isinstance(evidence, dict) else {}
    for group in groups:
        name, dimension, weight = group["id"], group["dimension"], group["weight"]
        dependency = group.get("depends_on")
        if "evidence" in group:
            fraction, detail = _score_rows(group, evidence.get(group["evidence"]))
            if group.get("trial_comparison") and detail["status"] != "MISSING":
                try:
                    passed = check_stochastic_table(group, evidence)
                except (KeyError, TypeError, ValueError, OverflowError):
                    passed = False
                if passed:
                    fraction = 1.
                    detail.update(status="PASS", matched_rows=len(group["rows"]),
                                  field_mismatch_counts={}, examples=[])
                else:
                    fraction = 0.
                    detail["status"] = "FAIL"
                detail["trial_comparison"] = "PASS" if passed else "FAIL"
            if "required_metrics" in group:
                metric_status = {key: metric_checks[key]["status"] for key in group["required_metrics"]}
                detail["metric_status"] = metric_status
                if not all(status == "PASS" for status in metric_status.values()):
                    fraction = 0.
                    detail["status"] = "FAIL"
        else:
            checks = {key: metric_checks[key] for key in group["metrics"]}
            fraction = sum(check.get("f1", float(check["status"] == "PASS"))
                           for check in checks.values()) / len(checks)
            detail = {"status": "PASS" if fraction == 1. else "PARTIAL" if fraction else "FAIL",
                      "metric_status": {key: check["status"] for key, check in checks.items()}}

        weights[dimension] += weight
        if dependency is not None and results[dependency]["status"] != "PASS":
            detail["unconditional_status"] = detail["status"]
            detail["status"] = "POPULATION_DEPENDENCY_FAILED"
            detail["depends_on"] = dependency
            fraction = 0.
        earned[dimension] += weight * fraction
        results[name] = {"dimension": dimension, "weight": weight, "credit": round(fraction, 6), **detail}

    scores = {"execution": WEIGHTS["execution"] if replayed else 0.,
              "data_qc": WEIGHTS["data_qc"] * qc_points / 30.}
    for dimension in GROUP_DIMENSIONS:
        scores[dimension] = WEIGHTS[dimension] * earned[dimension] / weights[dimension]
    return scores, results


def evidence_matches_replay(rubric, submitted, replayed):
    """Check the scored rows independent of row order or insignificant FP drift."""
    submitted = {} if submitted is None else submitted
    replayed = {} if replayed is None else replayed
    if submitted == replayed:
        return True
    if not isinstance(submitted, dict) or not isinstance(replayed, dict):
        return False
    for group in rubric["groups"]:
        if "evidence" not in group:
            continue
        field = group["evidence"]
        before, after = submitted.get(field), replayed.get(field)
        if before == after:
            continue
        if not isinstance(before, list) or not isinstance(after, list):
            return False
        if len(before) != len(after):
            return False
        comparison = {**group, "rows": after, "exact": True,
                      "relative_tolerance": {name: min(0.0001, tolerance) for name, tolerance
                                             in group.get("relative_tolerance", {}).items()},
                      "absolute_tolerance": {name: min(0.000001, tolerance) for name, tolerance
                                             in group.get("absolute_tolerance", {}).items()}}
        try:
            fraction, _ = _score_rows(comparison, before)
        except ValueError:
            return False
        if fraction != 1.:
            return False
    return True
