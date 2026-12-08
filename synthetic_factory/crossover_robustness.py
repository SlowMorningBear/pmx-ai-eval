"""Complete-pair inference and observed-record sensitivity for two-period crossovers."""

from __future__ import annotations

import math

import numpy as np
from scipy.stats import t as crossover_student_t

from synthetic_factory.tail_review import review_pk_tails


_D5_SEQUENCES = ("RT", "TR")
_D5_ENDPOINTS = ("AUCLAST", "CMAX")
_D5_CHALLENGES = {"d5_tierc_128", "d5_tierc_132"}
_D5_SCENARIOS = ("OBSERVED", "NO_ORDER_INVERSIONS", "NO_ELEVATED_PREDOSE", "NEITHER_FLAG")
_D5_SEQUENCE_STATS = ("mean_log_test_reference", "centered_sum_squares")
_D5_INTERVAL_STATS = (
    "pooled_log_contrast_variance", "log_treatment_effect", "log_treatment_se",
    "gmr", "ci90_lower", "ci90_upper",
)


def _d5_inference_table(keys, properties, instructions, dimension, continuous=()):
    return {
        "dimension": dimension,
        "keys": list(keys),
        "properties": properties,
        "instructions": instructions,
        "relative_tolerance": dict.fromkeys(continuous, .001),
        "absolute_tolerance": dict.fromkeys(continuous, 1e-8),
    }


def crossover_robustness_contract(plan):
    """Specify the source inputs, observed-count denominators, and sensitivity sets."""
    if plan["domain"] != "D5":
        return {}
    is_challenge = plan.get("task_id") in _D5_CHALLENGES
    scenario = {"enum": list(_D5_SCENARIOS if is_challenge else _D5_SCENARIOS[:1])}
    endpoint = {"enum": list(_D5_ENDPOINTS)}
    sequence = {"enum": list(_D5_SEQUENCES)}
    continuous = {"type": ["number", "null"]}
    count = {"type": "integer", "minimum": 0}
    key_fields = {"scenario": scenario, "endpoint": endpoint}
    population = (
        "Start with OBSERVED and the assigned RANDOMIZED population. Require periods 1 and 2 in the "
        "planned R/T order, actual positive dose equal to prescribed dose, finite predose, and positive "
        "finite fixed-window AUC, AUClast, and Cmax in both periods. For BE also require predose at or "
        "below 5% of same-period Cmax in both periods."
    )
    alternatives = ""
    if is_challenge:
        alternatives = (
            " Also analyze NO_ORDER_INVERSIONS, NO_ELEVATED_PREDOSE, and NEITHER_FLAG as defined in "
            "crossover_sensitivity_pairs. The DDI threshold for the predose sensitivity is a "
            "scenario assumption. The flags alone cannot establish a sample error or carryover."
        )
    sections = {
        "crossover_sequence_summary": _d5_inference_table(
            ("scenario", "endpoint", "sequence"),
            {
                **key_fields, "sequence": sequence, "n_randomized": count, "n_finite_pairs": count,
                **dict.fromkeys(_D5_SEQUENCE_STATS, continuous),
            },
            f"{population}{alternatives} Report one row per scenario, endpoint, and RT or TR sequence. "
            "Count randomized subjects in the sequence using the period-1 assignment ledger, including "
            "subjects missing either endpoint. Separately count complete finite pairs in the given "
            "scenario. Calculate each paired natural-log difference as log(test exposure) minus "
            "log(reference exposure), using AUClast for AUCLAST and Cmax for CMAX. Report its sequence "
            "mean and the sum of squared deviations from that mean, or null for both if there are no "
            "finite pairs. A sequence with a single finite pair has a centered sum of squares of zero.",
            "analysis_population",
            _D5_SEQUENCE_STATS,
        ),
        "crossover_interval_audit": _d5_inference_table(
            ("scenario", "endpoint"),
            {
                **key_fields, "n_finite_pairs": count, "residual_df": {"type": ["integer", "null"], "minimum": 0},
                **dict.fromkeys(_D5_INTERVAL_STATS, continuous),
                "decision": {"enum": ["EXPOSURE_RATIOS_ONLY", "MEETS_PRESPECIFIED_BE_CRITERIA",
                                      "BE_CRITERIA_NOT_ESTABLISHED", "INSUFFICIENT_PAIRED_EVIDENCE"]},
            },
            f"{population}{alternatives} Report one row per scenario and endpoint. Require at least "
            "two complete finite pairs per sequence and at least twelve in total for BE. When support "
            "fails, report the complete finite pair count and INSUFFICIENT_PAIRED_EVIDENCE, with null "
            "for residual_df and all continuous fields. Otherwise use the finite pair counts n_RT and "
            "n_TR for residual degrees of freedom n_RT + n_TR - 2. Divide the sum of the two sequence "
            "centered sums of squares by these degrees of freedom to get the pooled log contrast "
            "variance. The log treatment effect is half the sum of the sequence means. Its standard "
            "error is sqrt(pooled variance × (1/n_RT + 1/n_TR)) / 2. Form the two-sided 90% interval "
            "using the 95th percentile of Student's t and report the exponentiated estimate and limits. "
            "For BE, report MEETS_PRESPECIFIED_BE_CRITERIA only if both endpoint intervals lie within "
            "0.80–1.25, or BE_CRITERIA_NOT_ESTABLISHED otherwise. For DDI report EXPOSURE_RATIOS_ONLY "
            "whenever estimable. Compare decisions across scenarios when alternatives are specified.",
            "diagnostics",
            _D5_INTERVAL_STATS,
        ),
    }
    if is_challenge:
        sections["crossover_sensitivity_pairs"] = _d5_inference_table(
            ("usubjid",),
            {
                "usubjid": {"type": "string"},
                **dict.fromkeys(("order_inversion", "elevated_predose", "in_observed",
                                 "in_no_order_inversions", "in_no_elevated_predose", "in_neither_flag"),
                                {"type": "boolean"}),
            },
            "Report one row per subject assigned to the RANDOMIZED cohort in period 1. Check both "
            "periods for a retained SAMPLE_ORDER_INVERSION as defined in retained_pk_review.md, "
            "after applying source-confirmed sample adjudications. Check both period profiles for "
            "finite predose above 5% of the same period's positive finite Cmax. A flag means at least "
            "one period met its observed screening definition. Mark OBSERVED membership using the "
            "prespecified pair eligibility in crossover_sequence_summary. NO_ORDER_INVERSIONS keeps "
            "only OBSERVED pairs without the order flag, NO_ELEVATED_PREDOSE keeps only OBSERVED "
            "pairs without the predose flag, and NEITHER_FLAG keeps only OBSERVED pairs without "
            "either flag. Apply each restriction to the whole subject pair as a sensitivity "
            "comparison. Use the same concentrations and recorded times for the retained pairs.",
            "analysis_population",
        )
    return sections


def _d5_complete_pairs(primary, assignment, plan):
    # The period profiles already use adjudicated observations and assembled administrations.
    columns = ["USUBJID", "PERIOD", "ASSIGNED_TREATMENT", "SEQUENCE"]
    randomized = assignment.loc[assignment["PERIOD"].isin((1, 2))
                                & assignment["ANALYSIS_COHORT"].eq("RANDOMIZED"), columns].copy()
    roles = {plan["reference_treatment"]: "R", plan["test_treatment"]: "T"}
    randomized["role"] = randomized["ASSIGNED_TREATMENT"].map(roles)
    planned_role = randomized["SEQUENCE"].str[0].where(randomized["PERIOD"].eq(1), randomized["SEQUENCE"].str[1])
    ordered = randomized.loc[randomized["SEQUENCE"].isin(_D5_SEQUENCES) & randomized["role"].eq(planned_role)]
    eligible = np.isfinite(primary[["AUC_FIXED", *_D5_ENDPOINTS, "PREDOSE"]]).all(axis=1)
    eligible &= primary[["AUC_FIXED", *_D5_ENDPOINTS]].gt(0).all(axis=1)
    eligible &= np.isfinite(primary["AMT"]) & primary["AMT"].gt(0) & primary["AMT"].eq(primary["PRESCRIBED_DOSE_MG"])
    if plan["dose_comparison"] == "BE":
        eligible &= primary["PREDOSE"].le(.05 * primary["CMAX"])
    observed = ordered.merge(primary.loc[eligible, ["USUBJID", "PERIOD", *_D5_ENDPOINTS]],
                             on=["USUBJID", "PERIOD"], validate="one_to_one")
    wide = observed.pivot(index=["USUBJID", "SEQUENCE"], columns="role", values=list(_D5_ENDPOINTS))
    wide = wide.reindex(columns=[(endpoint, role) for endpoint in _D5_ENDPOINTS for role in ("R", "T")]).dropna()
    for endpoint in _D5_ENDPOINTS:
        wide[endpoint, "delta"] = np.log(wide[endpoint, "T"]) - np.log(wide[endpoint, "R"])
    subjects = randomized.loc[randomized["PERIOD"].eq(1)].sort_values("USUBJID")
    return subjects, wide


def _d5_challenge_membership(primary, joined, plan, subjects, complete_pairs):
    retained = joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["PERIOD"].isin((1, 2))]
    findings = review_pk_tails(retained, plan["lloq_ng_ml"])["findings"]
    inversions = {row["usubjid"] for row in findings if row["signal"] == "SAMPLE_ORDER_INVERSION"}
    predose = set(primary.loc[
        primary["PERIOD"].isin((1, 2)) & np.isfinite(primary["PREDOSE"]) & np.isfinite(primary["CMAX"])
        & primary["CMAX"].gt(0) & primary["PREDOSE"].gt(.05 * primary["CMAX"]), "USUBJID"
    ])
    paired = set(complete_pairs.index.get_level_values("USUBJID"))
    rows = []
    for subject in subjects["USUBJID"]:
        in_observed = subject in paired
        inverted = str(subject) in inversions
        elevated = subject in predose
        rows.append({
            "usubjid": str(subject), "order_inversion": inverted, "elevated_predose": elevated,
            "in_observed": in_observed, "in_no_order_inversions": in_observed and not inverted,
            "in_no_elevated_predose": in_observed and not elevated,
            "in_neither_flag": in_observed and not (inverted or elevated),
        })
    return rows


def _d5_interval_row(scenario, endpoint, summaries, is_be):
    n_rt, n_tr = (row["n_finite_pairs"] for row in summaries)
    total = n_rt + n_tr
    row = {"scenario": scenario, "endpoint": endpoint, "n_finite_pairs": total, "residual_df": None,
           **dict.fromkeys(_D5_INTERVAL_STATS)}
    if min(n_rt, n_tr) < 2 or (is_be and total < 12):
        return row
    degrees = total - 2
    variance = math.fsum(summary["centered_sum_squares"] for summary in summaries) / degrees
    effect = math.fsum(summary["mean_log_test_reference"] for summary in summaries) / 2
    se = math.sqrt(variance * (1 / n_rt + 1 / n_tr)) / 2
    radius = float(crossover_student_t.ppf(.95, degrees)) * se
    row.update(residual_df=degrees, pooled_log_contrast_variance=variance, log_treatment_effect=effect,
               log_treatment_se=se, gmr=math.exp(effect),
               ci90_lower=math.exp(effect - radius), ci90_upper=math.exp(effect + radius))
    return row


def _d5_crossover_decision(intervals, is_be):
    if any(row["residual_df"] is None for row in intervals):
        return "INSUFFICIENT_PAIRED_EVIDENCE"
    if not is_be:
        return "EXPOSURE_RATIOS_ONLY"
    if all(.8 <= row["ci90_lower"] and row["ci90_upper"] <= 1.25 for row in intervals):
        return "MEETS_PRESPECIFIED_BE_CRITERIA"
    return "BE_CRITERIA_NOT_ESTABLISHED"


def crossover_robustness_evidence(primary, assignment, plan, *, joined=None):
    """Compute sequence residuals, inferential denominators, and restricted estimates."""
    if plan["domain"] != "D5":
        return {}
    subjects, complete_pairs = _d5_complete_pairs(primary, assignment, plan)
    randomized = subjects["SEQUENCE"].value_counts()
    scenarios = {"OBSERVED": complete_pairs}
    evidence = {}
    if plan.get("task_id") in _D5_CHALLENGES:
        if joined is None:
            raise ValueError("Retained observation records are required for the crossover chronology sensitivity.")
        membership = _d5_challenge_membership(primary, joined, plan, subjects, complete_pairs)
        evidence["crossover_sensitivity_pairs"] = membership
        scenario_ids = complete_pairs.index.get_level_values("USUBJID").astype(str)
        for scenario in _D5_SCENARIOS[1:]:
            included = {row["usubjid"] for row in membership if row[f"in_{scenario.lower()}"]}
            scenarios[scenario] = complete_pairs.loc[scenario_ids.isin(included)]
    sequences, intervals = [], []
    is_be = plan["dose_comparison"] == "BE"
    for scenario, pairs in scenarios.items():
        scenario_intervals = []
        for endpoint in _D5_ENDPOINTS:
            summaries = []
            for sequence in _D5_SEQUENCES:
                deltas = pairs.loc[pairs.index.get_level_values("SEQUENCE") == sequence, (endpoint, "delta")]
                mean = float(deltas.mean()) if len(deltas) else None
                summaries.append({
                    "scenario": scenario, "endpoint": endpoint, "sequence": sequence,
                    "n_randomized": int(randomized.get(sequence, 0)), "n_finite_pairs": len(deltas),
                    "mean_log_test_reference": mean,
                    "centered_sum_squares": math.fsum((deltas - mean) ** 2) if len(deltas) else None,
                })
            sequences.extend(summaries)
            scenario_intervals.append(_d5_interval_row(scenario, endpoint, summaries, is_be))
        decision = _d5_crossover_decision(scenario_intervals, is_be)
        for row in scenario_intervals:
            row["decision"] = decision
        intervals.extend(scenario_intervals)
    return {**evidence, "crossover_sequence_summary": sequences, "crossover_interval_audit": intervals}
