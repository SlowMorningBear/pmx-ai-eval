"""Missing-exposure and decision sensitivity for the D4 and D8 challenge cases."""

import numpy as np
from scipy.stats import binomtest

from synthetic_factory.domain_evidence import _assigned_population, _first_period, _positive


RENAL_MISSINGNESS_CASES = {"d4_tierc_108", "d4_tierc_110"}
ATTAINMENT_SENSITIVITY_CASES = {"d8_tierc_199", "d8_tierc_200"}
RENAL_COMPARISONS = ("MILD", "MODERATE", "SEVERE")
RENAL_MISSING_FOLD = 2.0
ATTAINMENT_TARGET_FACTORS = (1.10, .90)


def _renal_missingness_bounds(joined, primary, assignment):
    subjects = _assigned_population(joined, assignment, ["ORGAN_GROUP", "ADMINISTERED_DOSE_MG"])
    subjects = subjects.loc[_positive(subjects["ADMINISTERED_DOSE_MG"])]
    observed = _first_period(primary)[["USUBJID", "AUC_FIXED"]]
    subjects = subjects.merge(observed, on="USUBJID", how="left", validate="one_to_one")
    log_means, missing, counts = {}, {}, {}
    for stratum in ("NORMAL", *RENAL_COMPARISONS):
        group = subjects.loc[subjects["ORGAN_GROUP"].eq(stratum)]
        evaluable = group.loc[_positive(group["AUC_FIXED"])]
        counts[stratum] = len(group)
        missing[stratum] = len(group) - len(evaluable)
        if not evaluable.empty:
            log_means[stratum] = float(np.log(evaluable["AUC_FIXED"] / evaluable["ADMINISTERED_DOSE_MG"]).mean())

    rows = []
    for stratum in RENAL_COMPARISONS:
        lower = upper = None
        direction = "INSUFFICIENT_OBSERVED_AUC"
        if stratum in log_means and "NORMAL" in log_means:
            effect = log_means[stratum] - log_means["NORMAL"]
            half_span = np.log(RENAL_MISSING_FOLD) * (
                missing[stratum] / counts[stratum] + missing["NORMAL"] / counts["NORMAL"]
            )
            lower, upper = float(np.exp(effect - half_span)), float(np.exp(effect + half_span))
            if lower > 1:
                direction = "ABOVE_REFERENCE_THROUGHOUT"
            elif upper < 1:
                direction = "BELOW_REFERENCE_THROUGHOUT"
            else:
                direction = "EQUALITY_WITHIN_BOUNDS"
        rows.append({
            "stratum": stratum, "dosed_subjects": counts[stratum], "missing_auc_subjects": missing[stratum],
            "reference_dosed_subjects": counts["NORMAL"], "reference_missing_auc_subjects": missing["NORMAL"],
            "ratio_lower": lower, "ratio_upper": upper, "direction_stability": direction,
            "clinical_decision_scope": "NO_CLINICAL_TARGET_PRESPECIFIED",
        })
    return rows


def _attainment_joint_bounds(joined, primary, assignment, scenario):
    settings = scenario["scenario"]
    basis = settings["dose_basis"]
    endpoint = settings["input_auc_column"]
    tolerance = settings["dose_match_absolute_tolerance_mg"] + 1e-10
    level = "ASSIGNED_DOSE_LEVEL" if "ASSIGNED_DOSE_LEVEL" in joined else "PRESCRIBED_DOSE_MG"
    source_columns = list(dict.fromkeys([level, "PRESCRIBED_DOSE_MG", "ADMINISTERED_DOSE_MG"]))
    assigned = _assigned_population(joined, assignment, source_columns)
    exposure = _first_period(primary)[["USUBJID", endpoint]]
    assigned = assigned.merge(exposure, on="USUBJID", how="left", validate="one_to_one")
    dose_matched = (
        _positive(assigned["ADMINISTERED_DOSE_MG"])
        & _positive(assigned["PRESCRIBED_DOSE_MG"])
        & assigned["ADMINISTERED_DOSE_MG"].sub(assigned["PRESCRIBED_DOSE_MG"]).abs().le(tolerance)
    )
    if basis == "mg":
        dose_matched &= assigned["PRESCRIBED_DOSE_MG"].sub(assigned[level]).abs().le(tolerance)

    target = settings["target_auc_h_ng_ml"]
    confidence = settings["confidence_level"]
    criterion = 100 * settings["minimum_attainment"]
    pessimistic_target, optimistic_target = (target * factor for factor in ATTAINMENT_TARGET_FACTORS)
    rows = []
    for candidate in scenario["candidates"]:
        dose = candidate["dose_level"]
        group = assigned[level].eq(dose)
        matched = assigned.loc[group & dose_matched, endpoint]
        observed = matched.loc[_positive(matched)]
        n_matched = len(matched)
        missing = n_matched - len(observed)
        worst_pct = best_pct = worst_ci_lower_pct = best_ci_lower_pct = None
        direct_support = "NO_ASSIGNED_COHORT" if not group.any() else "NO_EVALUABLE_DIRECT_COHORT"
        if candidate["source"] == "DIRECT_DOSE_COHORT" and not observed.empty:
            direct_support = "DIRECT_DOSE_COHORT"
            worst_hits = int(observed.ge(pessimistic_target).sum())
            best_hits = int(observed.ge(optimistic_target).sum()) + missing
            worst_pct = 100 * worst_hits / n_matched
            best_pct = 100 * best_hits / n_matched
            worst_ci_lower_pct = 100 * binomtest(worst_hits, n_matched).proportion_ci(confidence).low
            best_ci_lower_pct = 100 * binomtest(best_hits, n_matched).proportion_ci(confidence).low
        rows.append({
            "dose_level": float(dose), "dose_basis": basis, "dose_matched_subjects": n_matched,
            "missing_auc_subjects": missing, "direct_support": direct_support,
            "pessimistic_attainment_pct": worst_pct, "optimistic_attainment_pct": best_pct,
            "pessimistic_exact_lower_pct": worst_ci_lower_pct, "optimistic_exact_lower_pct": best_ci_lower_pct,
        })

    primary_dose = scenario["selected_exercise_dose_level"]
    pessimistic_dose, optimistic_dose = (
        min((row["dose_level"] for row in rows if row[field] is not None and row[field] >= criterion), default=None)
        for field in ("pessimistic_exact_lower_pct", "optimistic_exact_lower_pct")
    )
    if primary_dose != pessimistic_dose or primary_dose != optimistic_dose:
        stability = "SENSITIVE_TO_ASSUMPTIONS"
    elif primary_dose is None:
        stability = "STABLE_NO_SUPPORTED_DOSE"
    else:
        stability = "STABLE_SUPPORTED_DOSE"
    decision = {
        "assessment": "JOINT_TARGET_AND_MISSINGNESS", "dose_basis": basis,
        "primary_selected_dose": primary_dose, "pessimistic_selected_dose": pessimistic_dose,
        "optimistic_selected_dose": optimistic_dose, "decision_stability": stability,
    }
    return {"attainment_joint_bounds": rows, "attainment_decision_stability": [decision]}


def decision_sensitivity_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Compute the prespecified challenge sensitivity without changing the observed analysis."""
    task = plan.get("task_id")
    if task in RENAL_MISSINGNESS_CASES:
        return {"renal_missingness_bounds": _renal_missingness_bounds(joined, primary, assignment)}
    if task in ATTAINMENT_SENSITIVITY_CASES:
        return _attainment_joint_bounds(joined, primary, assignment, diagnostics["exposure_scenario"])
    return {}


def decision_sensitivity_contract(plan):
    """Describe the challenge bounds, decision rules and submission fields."""
    task = plan.get("task_id")
    count = {"type": "integer", "minimum": 0}
    positive = {"type": ["number", "null"], "exclusiveMinimum": 0}
    if task in RENAL_MISSINGNESS_CASES:
        fields = ("ratio_lower", "ratio_upper")
        return {"renal_missingness_bounds": {
            "dimension": "diagnostics", "keys": ["stratum"], "weight": 2,
            "instructions": (
                "Emit one row for each of MILD, MODERATE and SEVERE versus NORMAL. Use first-period "
                "non-exploratory assigned subjects with documented positive actual dose and a delivered "
                "organ stratum. Use the first delivered nonmissing ORGAN_GROUP per subject. For each "
                "comparison report the dosed and missing fixed-window AUC counts for the stratum and NORMAL. "
                "Treat absent, nonfinite or nonpositive AUC as missing. For each stratum and NORMAL, compute "
                "the unrounded geometric mean of retained positive fixed-window AUC per actual mg among "
                f"evaluable subjects. Assign all missing normalized AUCs either 1/{RENAL_MISSING_FOLD:g} times "
                f"or {RENAL_MISSING_FOLD:g} times their own stratum's observed geometric mean, then recompute "
                "the means across all dosed subjects in each group. Divide the low stratum mean by the high "
                "NORMAL mean for the lower ratio and the high stratum mean by the low NORMAL mean for the upper "
                "ratio. Report null bounds and INSUFFICIENT_OBSERVED_AUC when either group has no evaluable AUC. "
                "Otherwise use ABOVE_REFERENCE_THROUGHOUT for lower > 1, BELOW_REFERENCE_THROUGHOUT for upper "
                "< 1, and EQUALITY_WITHIN_BOUNDS otherwise. The bounds are conditional on the stated assumptions. "
                "The plan supplies a descriptive contrast, so use NO_CLINICAL_TARGET_PRESPECIFIED for the "
                "clinical decision scope regardless of the direction."
            ),
            "properties": {
                "stratum": {"enum": list(RENAL_COMPARISONS)}, "dosed_subjects": count,
                "missing_auc_subjects": count, "reference_dosed_subjects": count, "reference_missing_auc_subjects": count,
                **dict.fromkeys(fields, positive), "direction_stability": {"enum": [
                    "ABOVE_REFERENCE_THROUGHOUT", "BELOW_REFERENCE_THROUGHOUT", "EQUALITY_WITHIN_BOUNDS",
                    "INSUFFICIENT_OBSERVED_AUC",
                ]}, "clinical_decision_scope": {"const": "NO_CLINICAL_TARGET_PRESPECIFIED"},
            },
            "relative_tolerance": dict.fromkeys(fields, .002),
        }}
    if task in ATTAINMENT_SENSITIVITY_CASES:
        pessimistic, optimistic = ATTAINMENT_TARGET_FACTORS
        dose_basis = {"enum": ["mg", "mg/kg"]}
        pct = {"type": ["number", "null"], "minimum": 0, "maximum": 100}
        fields = (
            "pessimistic_attainment_pct", "optimistic_attainment_pct",
            "pessimistic_exact_lower_pct", "optimistic_exact_lower_pct",
        )
        return {
            "attainment_joint_bounds": {
                "dimension": "diagnostics", "keys": ["dose_level"], "weight": 2,
                "instructions": (
                    "Emit one row per prespecified candidate in the scenario dose units. In the first-period "
                    "non-exploratory assigned population, use the first delivered nonmissing assigned dose level "
                    "per subject, or prescribed mg if the assigned-level column is absent. Count subjects with "
                    "positive documented prescribed and administered mg that match within the plan tolerance. "
                    "For mg studies require prescribed mg to also match the candidate within that tolerance. "
                    "Within this set count absent, nonfinite or nonpositive fixed-window AUC as missing. "
                    "If the assigned group is absent use NO_ASSIGNED_COHORT. For a group without any dose-matched "
                    "evaluable fixed-window AUC or direct support under the primary rule, use "
                    "NO_EVALUABLE_DIRECT_COHORT. Return null percentages in "
                    "both cases. For a DIRECT_DOSE_COHORT, include all dose-matched subjects in both denominators. "
                    f"For the pessimistic scenario, count each observed AUC at or above {pessimistic:.0%} of "
                    "the plan target as an attainer and assign every missing AUC to nonattainment. For the "
                    f"optimistic scenario, use {optimistic:.0%} of the target and assign every missing AUC to "
                    "attainment. Give both empirical attainment percentages and the lower endpoints of the "
                    "two-sided exact Clopper–Pearson intervals at the plan confidence level, in percent. "
                    "These intervals are conditional on the hypothetical missing outcomes and target. Report the "
                    "sensitivity alongside the primary observed decision."
                ),
                "properties": {
                    "dose_level": {"type": "number", "exclusiveMinimum": 0}, "dose_basis": dose_basis,
                    "dose_matched_subjects": count, "missing_auc_subjects": count, "direct_support": {"enum": [
                        "NO_ASSIGNED_COHORT", "NO_EVALUABLE_DIRECT_COHORT", "DIRECT_DOSE_COHORT",
                    ]}, **dict.fromkeys(fields, pct),
                },
                "absolute_tolerance": dict.fromkeys(fields, .02),
            },
            "attainment_decision_stability": {
                "dimension": "diagnostics", "keys": ["assessment"], "weight": 2,
                "instructions": (
                    "Emit one JOINT_TARGET_AND_MISSINGNESS row in the scenario dose units. Report the "
                    "primary selected dose and the dose selected in each sensitivity scenario. For each scenario "
                    "select the lowest directly supported candidate whose unrounded exact lower endpoint "
                    "meets or exceeds 100 times the plan minimum attainment. Use null where none qualify. If "
                    "all three selected values are the same non-null dose, use STABLE_SUPPORTED_DOSE. If all "
                    "are null, use STABLE_NO_SUPPORTED_DOSE. Otherwise use SENSITIVE_TO_ASSUMPTIONS. "
                    "Stability describes the synthetic exercise under the specified assumptions."
                ),
                "properties": {
                    "assessment": {"const": "JOINT_TARGET_AND_MISSINGNESS"}, "dose_basis": dose_basis,
                    "primary_selected_dose": positive, "pessimistic_selected_dose": positive,
                    "optimistic_selected_dose": positive, "decision_stability": {"enum": [
                        "STABLE_SUPPORTED_DOSE", "STABLE_NO_SUPPORTED_DOSE", "SENSITIVE_TO_ASSUMPTIONS",
                    ]},
                },
                "exact": True,
            },
        }
    return {}
