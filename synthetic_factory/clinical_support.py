"""Support and sensitivity checks for three clinical benchmark challenges."""

from __future__ import annotations

import numpy as np
import pandas as pd


_COVARIATE_DOSE = "d2_tierb_043"
_COVARIATE_STRATA = "d2_tierc_060"
_TIMING = "d3_classic_064"
_MINIMUM = 10
_DOSE_DESIGNS = ("LOG_DOSE", "DOSE_INDICATORS", "OVERLAP_DOSE_INDICATORS")
_TIMING_RULES = ("RECORDED_EARLIEST", "RECORDED_LATEST", "NOMINAL_EARLIEST", "COMMON_VISITS")
_COMMON_VISITS = (1, 2, 4, 6, 24, 48)
_STRATA = {
    "CRCL_LT30": (0, 30), "CRCL_30_TO_LT60": (30, 60),
    "CRCL_60_TO_LT90": (60, 90), "CRCL_GE90": (90, np.inf),
}


def _support_positive(column):
    return column.gt(0) & np.isfinite(column)


def _support_covariate_population(primary):
    first = primary.loc[primary["PERIOD"].eq(1) & _support_positive(primary["AMT"])]
    eligible = _support_positive(first["AUC_FIXED"]) & _support_positive(first["WT"]) & _support_positive(first["CRCL"])
    return first, first.loc[eligible]


def _support_ols(subjects, model, *, no_overlap=False):
    levels = np.sort(subjects["AMT"].unique())
    weight = np.log(subjects["WT"] / 70)
    renal = np.log(subjects["CRCL"] / 90)
    columns = [np.ones(len(subjects)), weight, renal]
    if model == "LOG_DOSE":
        columns.append(np.log(subjects["AMT"] / 100))
    if model in ("DOSE_INDICATORS", "OVERLAP_DOSE_INDICATORS"):
        columns.extend(subjects["AMT"].eq(level).astype(float) for level in levels[1:])
    design = np.column_stack(columns)
    rank = int(np.linalg.matrix_rank(design)) if len(subjects) else 0
    status = "ESTIMABLE"
    if no_overlap:
        status = "NO_COVARIATE_OVERLAP"
    elif model in _DOSE_DESIGNS and len(levels) < 2:
        status = "FEWER_THAN_TWO_ACTUAL_DOSES"
    elif model in _DOSE_DESIGNS and subjects.groupby("AMT").size().min() < _MINIMUM:
        status = "INSUFFICIENT_PER_DOSE_SUPPORT"
    elif len(subjects) < _MINIMUM:
        status = "INSUFFICIENT_SUBJECTS"
    elif rank < design.shape[1]:
        status = "RANK_DEFICIENT"
    row = {"subjects": len(subjects), "design_rank": rank, "status": status,
           "log_weight_coefficient": None, "log_crcl_coefficient": None}
    if status == "ESTIMABLE":
        response = subjects["AUC_FIXED"]
        if model == "LOG_AUC_PER_MG":
            response = response / subjects["AMT"]
        coefficients = np.linalg.lstsq(design, np.log(response), rcond=None)[0]
        row.update(log_weight_coefficient=float(coefficients[1]), log_crcl_coefficient=float(coefficients[2]))
    return row


def _support_dose_evidence(primary):
    first, eligible = _support_covariate_population(primary)
    raw_doses = []
    for dose, profiles in first.groupby("AMT", sort=True):
        group = eligible.loc[eligible["AMT"].eq(dose)]
        row = {"actual_dose_mg": float(dose), "positive_dose_profiles": len(profiles), "evaluable_profiles": len(group)}
        for variable, label in (("WT", "weight_kg"), ("CRCL", "crcl_ml_min")):
            row[f"{label}_min"] = float(group[variable].min()) if len(group) else None
            row[f"{label}_max"] = float(group[variable].max()) if len(group) else None
        raw_doses.append(row)

    covariates = ["WT", "CRCL"]
    by_dose = eligible.groupby("AMT")[covariates]
    lower = by_dose.min().max()
    upper = by_dose.max().min()
    overlap = eligible.loc[(eligible[covariates].ge(lower) & eligible[covariates].le(upper)).all(axis=1)]
    matched = eligible.loc[eligible["AMT"].eq(eligible["PRESCRIBED_DOSE_MG"])]
    scenarios = (
        ("ALL_DOSE_NORMALIZED", eligible, "LOG_AUC_PER_MG"),
        ("MATCHED_DOSE_NORMALIZED", matched, "LOG_AUC_PER_MG"),
        ("LOG_DOSE", eligible, "LOG_DOSE"),
        ("DOSE_INDICATORS", eligible, "DOSE_INDICATORS"),
        ("OVERLAP_DOSE_INDICATORS", overlap, "OVERLAP_DOSE_INDICATORS"),
    )
    fits = []
    for scenario, subjects, model in scenarios:
        row = _support_ols(subjects, model, no_overlap=scenario == "OVERLAP_DOSE_INDICATORS" and not len(subjects))
        if (scenario == "OVERLAP_DOSE_INDICATORS" and len(subjects)
                and subjects["AMT"].nunique() < eligible["AMT"].nunique()):
            row.update(status="INCOMPLETE_DOSE_OVERLAP", log_weight_coefficient=None, log_crcl_coefficient=None)
        fits.append({"scenario": scenario, "actual_dose_levels": int(subjects["AMT"].nunique()), **row})
    bounds = {"scope": "ESTIMABLE_SCENARIOS"}
    for field in ("log_weight_coefficient", "log_crcl_coefficient"):
        values = [row[field] for row in fits if row[field] is not None]
        bounds[f"{field}_min"] = min(values, default=None)
        bounds[f"{field}_max"] = max(values, default=None)
    bounds["estimable_scenarios"] = sum(row["status"] == "ESTIMABLE" for row in fits)
    return {"actual_dose_covariate_support": raw_doses, "covariate_dose_sensitivity": fits,
            "covariate_dose_sensitivity_range": [bounds]}


def _support_stratum_evidence(primary):
    _, eligible = _support_covariate_population(primary)
    groups = {"POOLED": eligible}
    for band, (lower, upper) in _STRATA.items():
        renal = eligible.loc[eligible["CRCL"].ge(lower) & eligible["CRCL"].lt(upper)]
        groups[f"{band}_WT_LT70"] = renal.loc[renal["WT"].lt(70)]
        groups[f"{band}_WT_GE70"] = renal.loc[renal["WT"].ge(70)]
    fits = []
    for stratum, all_subjects in groups.items():
        matched = all_subjects.loc[all_subjects["AMT"].eq(all_subjects["PRESCRIBED_DOSE_MG"])]
        for scenario, subjects in (("ALL", all_subjects), ("PRESCRIBED_MATCH", matched)):
            fits.append({"stratum": stratum, "scenario": scenario, **_support_ols(subjects, "LOG_AUC_PER_MG")})
    return {"covariate_stratum_sensitivity": fits}


def _support_pd_pk_extrema(records, rule):
    clock = "NOMTIME" if rule in ("NOMINAL_EARLIEST", "COMMON_VISITS") else "TIME"
    visits = records.loc[_support_positive(records["TIME"]) & _support_positive(records[clock])]
    if rule == "COMMON_VISITS":
        visits = visits.loc[visits["NOMTIME"].isin(_COMMON_VISITS)]
    pd_values = visits.loc[np.isfinite(visits["PD_BIOMARKER"]), [clock, "PD_BIOMARKER"]]
    pk_values = visits.loc[visits["BLOQ"].eq(0) & _support_positive(visits["DV"])]
    pd_grid = pd_values.groupby(clock)["PD_BIOMARKER"].min()
    pk_grid = pk_values.groupby(clock)["DV"].mean()
    if pd_grid.empty or pk_grid.empty:
        return None
    nadirs = pd_grid.index[pd_grid.eq(pd_grid.min())]
    peaks = pk_grid.index[pk_grid.eq(pk_grid.max())]
    index = -1 if rule == "RECORDED_LATEST" else 0
    nadir, peak = float(nadirs[index]), float(peaks[index])
    bounds = None
    if rule == "RECORDED_EARLIEST":
        bounds = _support_neighbor_lag(pd_grid.index, pk_grid.index, nadirs, peaks)
    return {"nadir": nadir, "peak": peak, "lag": nadir - peak, "pd_tied": len(nadirs) > 1,
            "pk_tied": len(peaks) > 1, "lag_bracket": bounds}


def _support_neighbor_lag(pd_times, pk_times, nadirs, peaks):
    pd_left, pd_right = pd_times[pd_times < nadirs[0]], pd_times[pd_times > nadirs[-1]]
    pk_left, pk_right = pk_times[pk_times < peaks[0]], pk_times[pk_times > peaks[-1]]
    if min(len(pd_left), len(pd_right), len(pk_left), len(pk_right)) == 0:
        return None
    return float(pd_left[-1] - pk_right[0]), float(pd_right[0] - pk_left[-1])


def _support_timing_evidence(joined, assignment):
    randomized = assignment.loc[assignment["PERIOD"].eq(1) & assignment["ANALYSIS_COHORT"].eq("RANDOMIZED")]
    eligible = joined.loc[joined["PERIOD"].eq(1) & joined["USUBJID"].isin(randomized["USUBJID"])
                          & joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["EVID"].eq(0)
                          & _support_positive(joined["ADMINISTERED_DOSE_MG"])]
    by_subject = dict(tuple(eligible.groupby("USUBJID")))
    groups = [("POOLED", randomized), *randomized.groupby("ASSIGNED_TREATMENT", sort=True)]
    timing, brackets = [], []
    for rule in _TIMING_RULES:
        observed = {subject: _support_pd_pk_extrema(records, rule) for subject, records in by_subject.items()}
        for cohort, ledger in groups:
            pairs = [observed.get(subject) for subject in ledger["USUBJID"]]
            pairs = [pair for pair in pairs if pair is not None]
            medians = {f"median_{field}_h": float(np.median([pair[field] for pair in pairs]))
                       if len(pairs) >= _MINIMUM else None for field in ("nadir", "peak", "lag")}
            timing.append({"cohort": str(cohort), "rule": rule, "assigned_subjects": len(ledger),
                           "paired_subjects": len(pairs), "pd_tie_subjects": sum(pair["pd_tied"] for pair in pairs),
                           "pk_tie_subjects": sum(pair["pk_tied"] for pair in pairs), **medians})
            if rule == "RECORDED_EARLIEST":
                limits = [pair["lag_bracket"] for pair in pairs if pair["lag_bracket"] is not None]
                lo, hi = map(float, np.median(limits, axis=0)) if len(limits) >= _MINIMUM else (None, None)
                status = "INSUFFICIENT_BRACKETS"
                if lo is not None:
                    status = "ORDER_POSITIVE" if lo > 0 else "ORDER_NEGATIVE" if hi < 0 else "ORDER_UNRESOLVED"
                brackets.append({"cohort": str(cohort), "paired_subjects": len(pairs),
                                 "bracketed_subjects": len(limits), "edge_censored_subjects": len(pairs) - len(limits),
                                 "median_lag_lower_h": lo, "median_lag_upper_h": hi, "ordering": status})
    return {"pd_timing_sensitivity": timing, "pd_sampled_neighbor_brackets": brackets}


def clinical_support_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Compute the prespecified challenge evidence from delivered records."""
    task_id = plan.get("task_id")
    if task_id == _COVARIATE_DOSE:
        return _support_dose_evidence(primary)
    if task_id == _COVARIATE_STRATA:
        return _support_stratum_evidence(primary)
    if task_id == _TIMING:
        return _support_timing_evidence(joined, assignment)
    return {}


def _support_table(keys, instructions, properties, estimates=()):
    return {"keys": keys, "dimension": "diagnostics", "instructions": instructions,
            "properties": properties, "relative_tolerance": dict.fromkeys(estimates, .002),
            "absolute_tolerance": dict.fromkeys(estimates, 1e-8)}


def clinical_support_contract(plan):
    """Publish inputs, estimability criteria and tables for the challenge cases."""
    task_id = plan.get("task_id")
    count = {"type": "integer", "minimum": 0}
    number = {"type": "number"}
    nullable = {"type": ["number", "null"]}
    text = {"type": "string", "minLength": 1}
    coefficients = ("log_weight_coefficient", "log_crcl_coefficient")
    covariate_population = (
        "Use non-exploratory period-1 profiles with a positive administered dose. The evaluable screen "
        "also requires positive finite fixed-window AUC, weight and CrCl. "
    )
    covariate_design = (
        "Use ordinary least squares with an intercept, ln(WT/70) and ln(CRCL/90). "
        "Report the subject count, design rank including the intercept (zero when empty), and both "
        "covariate coefficients. Use null coefficients unless the status is ESTIMABLE. "
    )
    covariate_status = ("INSUFFICIENT_SUBJECTS for fewer than 10 subjects, RANK_DEFICIENT for rank below "
                        "the number of design columns, and ESTIMABLE otherwise")
    fit_properties = {"subjects": count, "design_rank": count, **dict.fromkeys(coefficients, nullable)}
    if task_id == _COVARIATE_DOSE:
        ranges = ("weight_kg_min", "weight_kg_max", "crcl_ml_min_min", "crcl_ml_min_max")
        endpoints = tuple(f"{field}_{end}" for field in coefficients for end in ("min", "max"))
        scenarios = ("ALL_DOSE_NORMALIZED", "MATCHED_DOSE_NORMALIZED", *_DOSE_DESIGNS)
        dose_statuses = ["NO_COVARIATE_OVERLAP", "INCOMPLETE_DOSE_OVERLAP", "FEWER_THAN_TWO_ACTUAL_DOSES",
                         "INSUFFICIENT_PER_DOSE_SUPPORT", "INSUFFICIENT_SUBJECTS", "RANK_DEFICIENT", "ESTIMABLE"]
        return {
            "actual_dose_covariate_support": _support_table(
                ["actual_dose_mg"], covariate_population +
                "For each observed positive administered amount in mg, report the positive-dose profile count, "
                "the evaluable profile count and the weight and CrCl minima and maxima among evaluable profiles. "
                "Use null for all endpoints of empty strata. Interpret these amounts against the one prescribed "
                "100 mg cohort and the administration ledger's documented modifications.",
                {"actual_dose_mg": number, "positive_dose_profiles": count, "evaluable_profiles": count,
                 **dict.fromkeys(ranges, nullable)}, ranges,
            ),
            "covariate_dose_sensitivity": _support_table(
                ["scenario"], covariate_population + covariate_design +
                "Emit one row per scenario and report the number of distinct actual amounts on that row. "
                "ALL_DOSE_NORMALIZED uses ln(fixed-window AUC/actual mg). MATCHED_DOSE_NORMALIZED uses the "
                "same response among profiles with actual amount equal to prescribed amount. LOG_DOSE uses "
                "ln(fixed-window AUC) and adds ln(actual mg/100). DOSE_INDICATORS uses ln(fixed-window AUC) "
                "and adds one indicator for each retained amount above the lowest retained amount. "
                "OVERLAP_DOSE_INDICATORS uses the indicator model after restricting WT and CrCl to the "
                "intersection of their inclusive per-amount ranges across all evaluable actual doses. For "
                "that scenario use NO_COVARIATE_OVERLAP if eligible profiles after restriction number zero, "
                "or INCOMPLETE_DOSE_OVERLAP if any evaluable actual amount disappears. Otherwise for the "
                "three models with explicit dose predictors, use FEWER_THAN_TWO_ACTUAL_DOSES when fewer "
                "than two amounts remain, or INSUFFICIENT_PER_DOSE_SUPPORT when any retained amount has "
                "fewer than 10 subjects. After applying those rules, use " + covariate_status + ".",
                {"scenario": {"enum": list(scenarios)}, "actual_dose_levels": count, **fit_properties,
                 "status": {"enum": dose_statuses}}, coefficients,
            ),
            "covariate_dose_sensitivity_range": _support_table(
                ["scope"], "Report one ESTIMABLE_SCENARIOS row with the number of estimable scenarios and the "
                "minimum and maximum for each coefficient across those scenarios. Use null endpoints if none "
                "are estimable. Interpret the range as sensitivity across supported descriptive models. "
                "Estimation of nonlinear dose dependence would require supported exposures across dose levels.",
                {"scope": {"const": "ESTIMABLE_SCENARIOS"}, "estimable_scenarios": count,
                 **dict.fromkeys(endpoints, nullable)}, endpoints,
            ),
        }
    if task_id == _COVARIATE_STRATA:
        strata = ["POOLED", *(f"{band}_{weight}" for band in _STRATA for weight in ("WT_LT70", "WT_GE70"))]
        return {"covariate_stratum_sensitivity": _support_table(
            ["stratum", "scenario"], covariate_population + covariate_design +
            "Use ln(fixed-window AUC/actual mg) as the response. Include POOLED and all eight crossed strata "
            "defined by CrCl bands below 30, 30 to below 60, 60 to below 90, and at least 90 mL/min, and WT "
            "bands below 70 and at least 70 kg. Emit ALL for every evaluable profile in a group and "
            "PRESCRIBED_MATCH using only profiles with actual dose equal to prescribed dose. Use " +
            covariate_status + ". Interpret estimates within the observed 24-hour sustained-release exposure "
            "window. Separation of absorption and elimination or a prediction beyond the supported strata "
            "requires additional evidence.",
            {"stratum": {"enum": strata}, "scenario": {"enum": ["ALL", "PRESCRIBED_MATCH"]},
             **fit_properties, "status": {"enum": ["INSUFFICIENT_SUBJECTS", "RANK_DEFICIENT", "ESTIMABLE"]}},
            coefficients,
        )}
    if task_id == _TIMING:
        times = ("median_nadir_h", "median_peak_h", "median_lag_h")
        bracket_endpoints = ("median_lag_lower_h", "median_lag_upper_h")
        return {
            "pd_timing_sensitivity": _support_table(
                ["cohort", "rule"],
                "Use randomized period-1 assignments and report results for POOLED and every assigned treatment. "
                "Count assigned subjects from the ledger. Within the positive actual dose population use "
                "retained EVID=0 observations with positive finite recorded time and positive finite time on "
                "the analysis clock. For each subject and clock time use the minimum finite PD value and "
                "the mean positive quantified PK concentration (BLOQ=0). Determine the observed PD nadir "
                "and PK peak separately. Count within-subject ties over distinct times of either extremum "
                "among subjects with both. RECORDED_EARLIEST and RECORDED_LATEST use recorded time and select "
                "the earliest and latest times of tied extrema, respectively. NOMINAL_EARLIEST uses nominal "
                "time and selects the earliest ties. COMMON_VISITS uses that nominal rule with observations "
                "restricted to scheduled nominal times 1, 2, 4, 6, 24 and 48 h. For each rule report the "
                "number with both observed extrema and the medians of their nadir time, peak time and "
                "within-subject nadir minus peak. Use null medians for fewer than 10 pairs.",
                {"cohort": text, "rule": {"enum": list(_TIMING_RULES)}, "assigned_subjects": count,
                 "paired_subjects": count, "pd_tie_subjects": count, "pk_tie_subjects": count,
                 **dict.fromkeys(times, nullable)}, times,
            ),
            "pd_sampled_neighbor_brackets": _support_table(
                ["cohort"],
                "Use RECORDED_EARLIEST pairs for POOLED and each assigned treatment. For each observed "
                "extremum take the closest earlier and later eligible times strictly outside its full "
                "tied span on its own analyte's recorded-time grid. Count a pair as bracketed if both "
                "extrema have two such neighbors. Count other pairs as edge censored. Subtract the "
                "upper PK time from the lower PD time for the lag lower endpoint and subtract the lower "
                "PK time from the upper PD time for the upper endpoint. Give the median of each endpoint "
                "over bracketed pairs. Use null endpoints and INSUFFICIENT_BRACKETS for fewer than 10 "
                "bracketed pairs. Otherwise label ORDER_POSITIVE if the median lower endpoint is above "
                "zero, ORDER_NEGATIVE if the median upper endpoint is below zero, and ORDER_UNRESOLVED "
                "otherwise. Interpret the brackets as sensitivity to neighboring sampled times among "
                "bracketed pairs. Identification of an underlying kinetic delay or continuous-time peak "
                "requires additional sampling or a justified model.",
                {"cohort": text, "paired_subjects": count, "bracketed_subjects": count,
                 "edge_censored_subjects": count, **dict.fromkeys(bracket_endpoints, nullable),
                 "ordering": {"enum": ["INSUFFICIENT_BRACKETS", "ORDER_POSITIVE", "ORDER_NEGATIVE",
                                       "ORDER_UNRESOLVED"]}}, bracket_endpoints,
            ),
        }
    return {}
