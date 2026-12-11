"""Visit-specific ADA support and missing follow-up in three biologic exercises."""

from synthetic_factory.domain_evidence import _table


ADA_LANDMARK_TASKS = {"d6_tierc_153", "d6_tierc_154", "d6_tierc_157"}
_ADA_REPORTED = {0: "NEGATIVE", 1: "POSITIVE"}
_ADA_STATES = [*_ADA_REPORTED.values(), "MISSING", "DISCORDANT"]
_ADA_LANDMARKS = ("SECOND_CYCLE", "FINAL_SCHEDULED_CYCLE")


def ada_landmark_contract(plan):
    if plan["task_id"] not in ADA_LANDMARK_TASKS:
        return {}
    text = {"type": "string", "minLength": 1}
    state = {"enum": _ADA_STATES}
    count = {"type": "integer", "minimum": 0}
    percent = {"type": ["number", "null"], "minimum": 0, "maximum": 100}
    visit = {"enum": list(_ADA_LANDMARKS)}
    counts = ("n_assigned", "n_baseline_negative", "n_baseline_negative_with_binary_followup",
              "n_baseline_negative_observed_positive", "n_baseline_negative_followup_missing",
              "n_baseline_negative_followup_discordant")
    rates = ("observed_positive_pct", "lower_positive_pct", "upper_positive_pct")
    return {
        "ada_landmark_subjects": _table(
            ["usubjid", "landmark"], "analysis_population",
            "For every subject in the period-1 assignment ledger, report two rows using their period-1 cohort "
            "and assigned treatment. Use a baseline of period 1 NOMTIME=0. For SECOND_CYCLE use period 2, and "
            "for FINAL_SCHEDULED_CYCLE use the highest period anywhere in assignment.csv. At each landmark "
            "use the exact nominal time equal to exposure_window_h in analysis_plan.json. Use retained EVID=0 "
            "rows and ADA_STATUS of 0 or 1, independently of the concentration and dose. For each visit "
            "report MISSING for no retained binary status, DISCORDANT when both binary values occur at the "
            "same visit, or the unanimous NEGATIVE or POSITIVE. Use no carry-forward or visit substitutions.",
            {"usubjid": text, "cohort": text, "assigned_treatment": text, "landmark": visit,
             "landmark_period": count, "baseline_status": state, "landmark_status": state},
        ),
        "ada_landmark_sensitivity": _table(
            ["cohort", "assigned_treatment", "landmark"], "diagnostics",
            "For each period-1 ledger cohort and assigned treatment, and for each landmark, count all "
            "assigned subjects and those with NEGATIVE baseline. Among the latter count binary follow-up "
            "(NEGATIVE or POSITIVE), observed positives, MISSING follow-up and DISCORDANT follow-up. "
            "Divide positives by binary follow-up for the observed rate. Divide positives by all baseline "
            "negatives for the lower rate, and positives plus MISSING and DISCORDANT by all baseline "
            "negatives for the upper rate. Report percentages and use null for a zero denominator. These "
            "are descriptive landmark positivity bounds in those with documented negative baseline.",
            {"cohort": text, "assigned_treatment": text, "landmark": visit,
             **dict.fromkeys(counts, count), **dict.fromkeys(rates, percent)}, rates,
        ),
    }


def _ada_visit_states(records):
    groups = records.groupby("USUBJID")["ADA_STATUS"].agg(["min", "max"])
    return {str(subject): _ADA_REPORTED[low] if low == high else "DISCORDANT"
            for subject, low, high in groups.itertuples()}


def ada_landmark_evidence(joined, assignment, plan):
    if plan["task_id"] not in ADA_LANDMARK_TASKS:
        return {}
    ledger = assignment.loc[assignment["PERIOD"].eq(1)].sort_values("USUBJID")
    records = joined.loc[joined["EVID"].eq(0) & joined["SAMPLE_DISPOSITION"].eq("RETAIN")
                         & joined["ADA_STATUS"].isin(_ADA_REPORTED)]
    baseline = _ada_visit_states(records.loc[records["PERIOD"].eq(1) & records["NOMTIME"].eq(0)])
    followup = records.loc[records["NOMTIME"].eq(plan["exposure_window_h"])]
    subject_rows, summary_rows = [], []
    for label, period in zip(_ADA_LANDMARKS, (2, int(assignment["PERIOD"].max()))):
        states = _ada_visit_states(followup.loc[followup["PERIOD"].eq(period)])
        for (cohort, treatment), members in ledger.groupby(["ANALYSIS_COHORT", "ASSIGNED_TREATMENT"], sort=True):
            keys = {"cohort": str(cohort), "assigned_treatment": str(treatment), "landmark": label}
            rows = [{**keys, "usubjid": str(subject), "landmark_period": period,
                     "baseline_status": baseline.get(str(subject), "MISSING"),
                     "landmark_status": states.get(str(subject), "MISSING")} for subject in members["USUBJID"]]
            subject_rows.extend(rows)
            negative = [row["landmark_status"] for row in rows if row["baseline_status"] == "NEGATIVE"]
            positive, missing, discordant = (negative.count(state) for state in ("POSITIVE", "MISSING", "DISCORDANT"))
            observed_count = len(negative) - missing - discordant
            summary_rows.append({
                **keys, "n_assigned": len(members), "n_baseline_negative": len(negative),
                "n_baseline_negative_with_binary_followup": observed_count,
                "n_baseline_negative_observed_positive": positive, "n_baseline_negative_followup_missing": missing,
                "n_baseline_negative_followup_discordant": discordant,
                "observed_positive_pct": 100 * positive / observed_count if observed_count else None,
                "lower_positive_pct": 100 * positive / len(negative) if negative else None,
                "upper_positive_pct": 100 * (positive + missing + discordant) / len(negative) if negative else None,
            })
    return {"ada_landmark_subjects": subject_rows, "ada_landmark_sensitivity": summary_rows}
