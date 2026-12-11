"""Prespecified chronology and terminal-window scenarios for three D1 studies."""

from __future__ import annotations

import numpy as np

from synthetic_factory.reference_exposure import summarize_exposure


_SECOND_PEAK_TASKS = {"d1_tierc_020", "d1_tierc_025"}
_TERMINAL_TASK = "d1_tierc_024"
_RECORDED_CLOCK = "RECORDED"
_NOMINAL_ORDER_CLOCK = "NOMINAL_ORDER"
_SENSITIVITY_CLOCKS = (_RECORDED_CLOCK, _NOMINAL_ORDER_CLOCK)
_TERMINAL_WINDOWS = (3, 4)
_CHRONOLOGY_ENDPOINTS = {
    "auc4_to_12": "AUC4_TO_12",
    "auc_window": "AUC_FIXED",
    "auclast": "AUCLAST",
}


def _nca_clock_scenarios(profile, key):
    """Rank-match observed clocks to nominal order in the sensitivity copy."""
    eligible = profile.loc[
        profile["NOMTIME"].gt(0) & np.isfinite(profile["NOMTIME"])
        & profile["TIME"].gt(0) & np.isfinite(profile["TIME"])
        & profile["BLOQ"].eq(0) & profile["DV"].gt(0) & np.isfinite(profile["DV"])
    ]
    scheduled = eligible.sort_values(["NOMTIME", "TIME", "SOURCE_ROW"])
    observed = eligible.sort_values(["TIME", "NOMTIME", "SOURCE_ROW"])
    clocks = {_RECORDED_CLOCK: profile, _NOMINAL_ORDER_CLOCK: profile}
    if np.array_equal(scheduled["TIME"].to_numpy(), observed["TIME"].to_numpy()):
        return clocks, []

    alternative = profile.copy()
    alternative.loc[scheduled.index, "TIME"] = observed["TIME"].to_numpy()
    clocks[_NOMINAL_ORDER_CLOCK] = alternative
    mappings = [
        {**key, "source_row": int(row.SOURCE_ROW), "nominal_h": float(row.NOMTIME),
         "recorded_h": float(row.TIME), "nominal_order_h": float(donor.TIME),
         "clock_donor_source_row": int(donor.SOURCE_ROW), "disposition": "RETAIN_UNRESOLVED"}
        for row, donor in zip(scheduled.itertuples(index=False), observed.itertuples(index=False))
        if row.TIME != donor.TIME
    ]
    return clocks, mappings


def _nca_second_peak(profile, lloq):
    """Screen for an early maximum, intervening trough and bracketed late rise."""
    positive = profile.loc[
        profile["TIME"].gt(0) & np.isfinite(profile["TIME"])
        & profile["DV"].gt(0) & np.isfinite(profile["DV"]) & profile["BLOQ"].eq(0)
    ]
    samples = positive.groupby("TIME", sort=True)["DV"].mean()
    result = {
        "peak_status": "UNEVALUABLE", "early_peak_h": None, "early_peak_ng_ml": None,
        "trough_h": None, "trough_ng_ml": None, "late_peak_h": None, "late_peak_ng_ml": None,
        "rebound_ratio": None,
    }
    times = samples.index.to_numpy(float)
    values = samples.to_numpy(float)
    early = np.flatnonzero(times <= 4)
    if not early.size:
        return result
    first_peak = early[np.argmax(values[early])]
    result.update(early_peak_h=float(times[first_peak]), early_peak_ng_ml=float(values[first_peak]))
    candidates = []
    for i in range(first_peak + 2, len(times) - 1):
        if not 4 < times[i] <= 12:
            continue
        result["peak_status"] = "NO_BRACKETED_SECOND_PEAK"
        trough = first_peak + 1 + np.argmin(values[first_peak + 1:i])
        if (values[trough] < values[first_peak]
                and values[i] > max(values[i - 1], values[i + 1])
                and values[i] >= 1.15 * values[trough]
                and values[i] - values[trough] >= max(lloq, .05 * values[first_peak])):
            candidates.append((i, trough))
    if candidates:
        i, trough = max(candidates, key=lambda candidate: values[candidate[0]])
        result.update(
            peak_status="BRACKETED_SECOND_PEAK",
            trough_h=float(times[trough]), trough_ng_ml=float(values[trough]),
            late_peak_h=float(times[i]), late_peak_ng_ml=float(values[i]),
            rebound_ratio=float(values[i] / values[trough]),
        )
    return result


def _nca_number(value):
    return float(value) if np.isfinite(value) else None


def _nca_chronology_estimate(profile, key, clock, plan):
    whole = summarize_exposure(profile, plan["exposure_window_h"], False)
    to_four = summarize_exposure(profile, 4, False)["AUC_FIXED"]
    to_twelve = summarize_exposure(profile, 12, False)["AUC_FIXED"]
    whole["AUC4_TO_12"] = to_twelve - to_four
    return {
        **key, "clock": clock, **_nca_second_peak(profile, plan["lloq_ng_ml"]),
        **{f"{name}_h_ng_ml": _nca_number(whole[source])
           for name, source in _CHRONOLOGY_ENDPOINTS.items()},
    }


def _nca_bounds(rows, field, prefix):
    values = [r[field] for r in rows if r[field] is not None]
    return {
        f"n_{prefix}_scenarios": len(values),
        f"{prefix}_lower_h_ng_ml": min(values, default=None),
        f"{prefix}_upper_h_ng_ml": max(values, default=None),
    }


def _nca_terminal_window(profile, exposure, key, clock, points):
    peak_time = exposure["TMAX_H"]
    post_peak = profile.loc[
        np.isfinite(profile["TIME"]) & profile["TIME"].gt(peak_time)
        & profile["BLOQ"].eq(0) & np.isfinite(profile["DV"])
    ]
    observations = post_peak.groupby("TIME", sort=True)["DV"].mean()
    terminal = observations.loc[observations.gt(0)].tail(points)
    result = {
        **key, "clock": clock, "window_points": points, "n_points": len(terminal),
        "tmax_h": _nca_number(peak_time), "auclast_h_ng_ml": _nca_number(exposure["AUCLAST"]),
        "terminal_start_h": float(terminal.index[0]) if len(terminal) else None,
        "terminal_end_h": float(terminal.index[-1]) if len(terminal) else None,
        "last_concentration_ng_ml": float(terminal.iloc[-1]) if len(terminal) else None,
        "slope_log_conc_per_h": None, "r_squared": None, "apparent_half_life_h": None,
        "extrapolated_fraction": None, "aucinf_h_ng_ml": None,
        "fit_status": "INSUFFICIENT_POINTS",
    }
    if len(terminal) != points:
        return result

    times = terminal.index.to_numpy(float)
    centered = times - times.mean()
    logs = np.log(terminal.to_numpy(float))
    if np.ptp(logs) == 0:
        result.update(slope_log_conc_per_h=0.0, fit_status="CONSTANT_CONCENTRATION")
        return result
    centered_logs = logs - logs.mean()
    slope = float(np.dot(centered, centered_logs) / np.dot(centered, centered))
    result["slope_log_conc_per_h"] = slope
    residuals = centered_logs - slope * centered
    r_squared = 1 - float(np.dot(residuals, residuals) / np.dot(centered_logs, centered_logs))
    result["r_squared"] = r_squared
    if slope >= 0:
        result["fit_status"] = "NONDECLINING"
        return result
    if r_squared < .8:
        result["fit_status"] = "POOR_FIT"
        return result
    result["apparent_half_life_h"] = -float(np.log(2)) / slope
    if not np.isfinite(exposure["AUCLAST"]) or exposure["AUCLAST"] <= 0:
        result["fit_status"] = "UNDEFINED_AUCLAST"
        return result
    tail = float(terminal.iloc[-1]) / -slope
    total = exposure["AUCLAST"] + tail
    result["extrapolated_fraction"] = float(tail / total)
    if result["extrapolated_fraction"] > .2:
        result["fit_status"] = "HIGH_EXTRAPOLATION"
        return result
    result.update(fit_status="RELIABLE", aucinf_h_ng_ml=float(total))
    return result


def nca_sensitivity_evidence(joined, profiles, primary, assignment, diagnostics, plan):
    """Derive case-specific evidence using retained samples and dose ledgers."""
    task = plan.get("task_id")
    second_peak = task in _SECOND_PEAK_TASKS
    if not second_peak and task != _TERMINAL_TASK:
        return {}
    retained = joined.loc[
        joined["EVID"].eq(0) & joined["SAMPLE_DISPOSITION"].eq("RETAIN")
        & joined["ANALYSIS_COHORT"].ne("EXPLORATORY_LEAD_IN")
        & joined["ADMINISTERED_DOSE_MG"].gt(0)
    ]
    if not second_peak:
        retained = retained.loc[retained["PERIOD"].eq(1)]

    mappings, estimates, bounds = [], [], []
    for (subject, period), profile in retained.groupby(["USUBJID", "PERIOD"], sort=True):
        key = {"usubjid": str(subject), "period": int(period)}
        clocks, changed_rows = _nca_clock_scenarios(profile, key)
        mappings.extend(changed_rows)
        if second_peak:
            if not changed_rows:
                continue
            rows = [_nca_chronology_estimate(scenario, key, clock, plan) for clock, scenario in clocks.items()]
            summary = {**key, "peak_status_changes": rows[0]["peak_status"] != rows[1]["peak_status"]}
            for endpoint in _CHRONOLOGY_ENDPOINTS:
                summary.update(_nca_bounds(rows, f"{endpoint}_h_ng_ml", endpoint))
        else:
            rows = []
            for clock, scenario in clocks.items():
                exposure = summarize_exposure(scenario, plan["exposure_window_h"], False)
                rows.extend(_nca_terminal_window(scenario, exposure, key, clock, points) for points in _TERMINAL_WINDOWS)
            summary = {**key, **_nca_bounds(rows, "aucinf_h_ng_ml", "aucinf")}
            baseline = rows[0]["fit_status"] == "RELIABLE"
            summary["recorded_three_reliable"] = baseline
            summary["n_eligibility_changes"] = sum((row["fit_status"] == "RELIABLE") != baseline for row in rows)
        estimates.extend(rows)
        bounds.append(summary)

    if second_peak:
        return {"nca_clock_provenance": mappings, "nca_chronology_estimates": estimates,
                "nca_chronology_bounds": bounds}
    return {"nca_clock_provenance": mappings, "nca_terminal_window_estimates": estimates,
            "nca_terminal_window_bounds": bounds}


def _nca_sensitivity_table(keys, dimension, instructions, fields):
    return {
        "keys": list(keys), "dimension": dimension, "instructions": instructions,
        "properties": {name: {"type": kind} for name, kind in fields.items()},
        "relative_tolerance": {name: .0001 for name, kind in fields.items()
                               if name not in keys and "number" in kind},
        "absolute_tolerance": {name: .000001 for name, kind in fields.items()
                               if name not in keys and "number" in kind},
    }


def nca_sensitivity_contract(plan):
    """Declare all public keys, fields and scenario rules without reference rows."""
    task = plan.get("task_id")
    if task not in _SECOND_PEAK_TASKS and task != _TERMINAL_TASK:
        return {}
    number = ["number", "null"]
    key = {"usubjid": "string", "period": "integer"}
    clock_key = {**key, "clock": "string"}
    provenance_key = {**key, "source_row": "integer"}
    terminal_key = {**clock_key, "window_points": "integer"}
    scope = ("For every period" if task in _SECOND_PEAK_TASKS else "For period 1")
    scope += ", use non-exploratory profiles with positive administered doses and at least one retained observation. "
    clocks = (
        "Analyze two clock scenarios named RECORDED and NOMINAL_ORDER. RECORDED keeps the delivered times. "
        "For NOMINAL_ORDER, select retained quantifiable postdose rows with finite positive recorded times, "
        "nominal times and concentrations (BLOQ=0). Sort these rows by nominal time, then recorded time, "
        "then source row. Assign the selected rows the original set of recorded times, ranked by recorded "
        "time, then nominal time, then source row. Leave all other rows at their recorded times. "
        "The nominal order is a scenario assumption and the underlying times remain unresolved. "
    )
    tables = {
        "nca_clock_provenance": _nca_sensitivity_table(
            provenance_key, "diagnostics",
            scope + clocks + "Report each row whose elapsed time changes, its original recorded time, its "
            "nominal time, its assigned time, and the source row that supplied the assigned clock. "
            "Use CSV line positions (header is row 1) and disposition RETAIN_UNRESOLVED.",
            {**provenance_key, **dict.fromkeys(("nominal_h", "recorded_h", "nominal_order_h"), "number"),
             "clock_donor_source_row": "integer", "disposition": "string"},
        ),
    }
    if task in _SECOND_PEAK_TASKS:
        exposure = {f"{endpoint}_h_ng_ml": number for endpoint in _CHRONOLOGY_ENDPOINTS}
        bounds = {}
        for endpoint in _CHRONOLOGY_ENDPOINTS:
            bounds[f"n_{endpoint}_scenarios"] = "integer"
            bounds[f"{endpoint}_lower_h_ng_ml"] = number
            bounds[f"{endpoint}_upper_h_ng_ml"] = number
        tables.update(
            nca_chronology_estimates=_nca_sensitivity_table(
                clock_key, "calculation",
                scope + clocks + "For profiles with at least one changed clock assignment, return one row "
                "per clock. Apply the plan's sample, tie, BLQ, "
                "time-zero and interpolation rules in each clock for AUClast and the common-window AUC. "
                "For AUC4–12 subtract AUC0–4 from AUC0–12 using those same rules and require coverage "
                "through 12 h. For the peak screen use only finite positive-time, finite positive-concentration "
                "quantifiable observations (BLOQ=0) and average concentrations tied at the scenario time. "
                "Select the earliest maximum in (0, 4] h as the early peak. Test each point in (4, 12] h "
                "that has at least one point strictly between it and the early peak and at least one "
                "later point. Its trough is the earliest minimum strictly between the early peak and "
                "the candidate. The trough must be below the early peak. A late peak must exceed both "
                "immediate neighbors and be at least "
                "1.15 times the trough, with an increase of at least max(LLOQ, 5% of early peak). "
                "Pick the highest qualifying late peak, taking the earliest at a tie. Use peak status "
                "UNEVALUABLE when there is no early maximum or testable point, NO_BRACKETED_SECOND_PEAK "
                "when points were tested but none qualifies, and BRACKETED_SECOND_PEAK otherwise. "
                "Report the early peak when present and give trough, late peak and late-to-trough ratio "
                "only for a bracketed peak. Use null for undefined fields. These are observed concentration "
                "patterns under a clock assumption and do not establish a physiological mechanism.",
                {**clock_key, "peak_status": "string",
                 **dict.fromkeys(("early_peak_h", "early_peak_ng_ml", "trough_h", "trough_ng_ml",
                                  "late_peak_h", "late_peak_ng_ml", "rebound_ratio"), number),
                 **exposure},
            ),
            nca_chronology_bounds=_nca_sensitivity_table(
                key, "calculation",
                scope + "Return one row per profile with at least one changed clock assignment. Report "
                "whether peak status changes between the clocks "
                "and give the count, minimum and maximum of the defined scenario estimates for each AUC. "
                "Use null limits when neither clock yields an estimate. These extrema span the two specified "
                "scenarios only. A single defined scenario gives equal limits and limited coverage.",
                {**key, "peak_status_changes": "boolean", **bounds},
            ),
        )
        return tables

    tables.update(
        nca_terminal_window_estimates=_nca_sensitivity_table(
            terminal_key, "diagnostics",
            scope + clocks + "Return one row per clock and requested window length (window_points 3 and 4). "
            "Compute observed Tmax and AUClast with the plan's NCA rules in each clock. Select the requested "
            "number of last positive observations strictly after that Tmax. Average retained quantified "
            "values at identical times before selecting positive observations. Give the actual number "
            "available up to the requested count, first and last selected time, and last concentration. "
            "Fit a line to the natural log concentration versus time. Report the log slope and R² before "
            "applying any gates. In order, report INSUFFICIENT_POINTS when the requested count is unavailable, "
            "CONSTANT_CONCENTRATION when all fitted concentrations are equal (R² undefined), NONDECLINING "
            "for a nonnegative slope, POOR_FIT for R² below 0.80, and UNDEFINED_AUCLAST if AUClast is undefined "
            "or nonpositive. Report apparent half-life ln(2)/(-slope) after passing the slope and fit gates. "
            "After passing the AUClast gate compute the tail as last concentration/(-slope) and report its "
            "fraction of AUClast plus tail. Mark HIGH_EXTRAPOLATION when the fraction exceeds 0.20. "
            "Only RELIABLE scenarios report that sum as AUCinf. Use null for undefined values. The terminal "
            "half-life in an oral prolonged-release profile is an apparent rate that can reflect absorption.",
            {**terminal_key, "n_points": "integer", "fit_status": "string",
             **dict.fromkeys(("tmax_h", "auclast_h_ng_ml", "terminal_start_h", "terminal_end_h",
                              "last_concentration_ng_ml", "slope_log_conc_per_h", "r_squared",
                              "apparent_half_life_h", "extrapolated_fraction", "aucinf_h_ng_ml"), number)},
        ),
        nca_terminal_window_bounds=_nca_sensitivity_table(
            key, "calculation",
            scope + "Return one row per profile. Report the reliability flag in the RECORDED three-point "
            "scenario, how many of the four scenarios change eligibility relative to that flag, and the "
            "count, minimum and maximum of reliable scenario AUCinf values. Use null limits when none is "
            "reliable. These extrema describe the reliable specified scenarios and do not provide a "
            "population interval or an estimate for any ineligible scenario.",
            {**key, "recorded_three_reliable": "boolean", "n_eligibility_changes": "integer",
             "n_aucinf_scenarios": "integer", "aucinf_lower_h_ng_ml": number, "aucinf_upper_h_ng_ml": number},
        ),
    )
    return tables
