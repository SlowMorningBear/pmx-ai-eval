"""Paired numerical checks for the two decision studies. No automated prose rating."""
import csv
from collections import Counter

from harness.scorers.contracts import sample_action_key
from harness.scorers.tail_review import score_tail_review

from harness.transfer_baseline import transfer_baseline
from synthetic_factory.expanded_workflow import evaluate_expanded_task

RENAL = "d4_tierc_110"
TRIAL = "d8_tierc_200"
RENAL_CHANGES = {"specimen_revision_a": "0004", "specimen_revision_b": "0009"}
HOURS = (36, 48, 72, 96)


def revise_renal(task, target, variant, truth):
    """Apply a laboratory adjudication to observations, never a subject deletion."""
    original = transfer_baseline(task)
    subject = "PMX-D4-TIERC-110-" + RENAL_CHANGES[variant]
    data = target / "data"
    with (data / "raw_edc_extract.csv").open(newline="") as stream:
        records = [r for r in csv.DictReader(stream) if r["Subj_Identifier"] == subject
                   and r["Period_Num"] == "1" and r["Ev_Flag"] == "0"]
    keys = sorted(float(r["Nom_Hr"]) for r in records if float(r["Act_Time_hr"]) >= 24)
    if keys != list(HOURS) or not any(float(r["Nom_Hr"]) == 24 and
                                      float(r["Act_Time_hr"]) < 24 for r in records):
        raise ValueError("Renal specimen clocks changed")
    ledger = data / "sample_adjudication.csv"
    with ledger.open(newline="") as stream:
        if any(r["USUBJID"] == subject and r["PERIOD"] == "1"
               and float(r["NOMTIME"]) in HOURS for r in csv.DictReader(stream)):
            raise ValueError("Overlapping renal adjudication")
    with ledger.open("a", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        for hour in HOURS:
            writer.writerow([subject, 1, float(hour), "EXCLUDE_SAMPLE", "PILOT",
                             "Specimen identity withdrawn."])

    revised = evaluate_expanded_task(target)
    a, b = (x["benchmark_evidence"] for x in (original, revised))
    expected = {r["usubjid"]: dict(r) for r in a["window_analysis_set"]}
    if not expected[subject]["eligible_window_auc"]:
        raise ValueError("Withdrawal must remove one evaluable profile")
    expected[subject]["eligible_window_auc"] = False
    if list(expected.values()) != b["window_analysis_set"]:
        raise ValueError("Unexpected population change")
    for name in ("special_population_exposure", "renal_missingness_bounds"):
        old, new = ({r["stratum"]: r for r in x[name]} for x in (a, b))
        old.pop("SEVERE")
        row = new.pop("SEVERE")
        if old != new:
            raise ValueError("Unrelated renal stratum changed")
        if name == "special_population_exposure":
            if (row["assigned_subjects"], row["evaluable_subjects"]) != (10, 7):
                raise ValueError("Unexpected severe denominator")
        else:
            bounds = row
    # The matched edits should give opposite conclusions about sensitivity to missing data.
    crosses = bounds["ratio_lower"] <= 1 <= bounds["ratio_upper"]
    direction = "EQUALITY_WITHIN_BOUNDS" if variant == "specimen_revision_a" else "ABOVE_REFERENCE_THROUGHOUT"
    if (bounds["direction_stability"] != direction or crosses != (variant == "specimen_revision_a")
            or bounds["ratio_upper"] <= 1 or bounds["clinical_decision_scope"] != "NO_CLINICAL_TARGET_PRESPECIFIED"):
        raise ValueError("Unexpected severe sensitivity result")
    ops = original["operations_review"].copy()
    ops["n_confirmed_samples_excluded"] += len(HOURS)
    ops["n_primary_evaluable_first_period_auc_window"] -= 1
    if ops != revised["operations_review"]:
        raise ValueError("Unexpected operation counts")
    # Only the explicitly withdrawn samples lose unresolved status. In particular
    # the nominal 24-hour flag for 0009 remains subject to the original rules.
    retained = []
    for issue in truth["retained_pk_issues"]:
        if (issue["usubjid"], issue["period"]) == (subject, 1):
            unresolved = [r for r in issue["affected_samples"] if r["nominal_h"] not in HOURS]
            if not unresolved:
                continue
            issue = dict(issue, affected_samples=unresolved)
        retained.append(issue)
    truth.update(expected_metrics=revised["metrics"], expected_operations_review=ops,
                 expected_sample_actions=revised["data_exclusion_log"],
                 expected_pk_tail_review=revised["pk_tail_review"], retained_pk_issues=retained)
    return revised, dict(subject=subject, period=1, nominal_h=list(HOURS), ledger_rows_added=len(HOURS))


def submitted_qc(truth, submitted):
    """Check the delivered baseline, even if replay would repair an incorrect record."""
    failed = []
    if submitted.get("task_id") != truth["task_id"]:
        failed.append("submitted_task_id")
    actual = submitted.get("operations_review") or {}
    if any(type(actual.get(k)) is not int or actual[k] != v
           for k, v in truth["expected_operations_review"].items()):
        failed.append("submitted_operations_review")
    actions = Counter(map(sample_action_key, submitted.get("data_exclusion_log") or []))
    if actions != Counter(map(sample_action_key, truth["expected_sample_actions"])):
        failed.append("submitted_sample_actions")
    points, _ = score_tail_review(truth["expected_pk_tail_review"], submitted.get("pk_tail_review"),
                                  set(), truth["retained_pk_issues"])
    if points != 12:
        failed.append("submitted_pk_tail_review")
    return failed


def numerical_qualification(result, revisions, rubric, operations):
    """Require intact full-workflow evidence on all three inputs, without score rounding."""
    required = [r["id"] for r in rubric["groups"]]
    issues = {}
    for name in ("baseline", *revisions):
        report = result["baseline"] if name == "baseline" else result["variants"].get(name, {})
        details = report.get("details", {})
        if details.get("replay_status") != "completed" or report.get("hard_gates_triggered"):
            issues[name] = ["REPLAY_NOT_CLEAN"]
            continue
        groups = details.get("evidence_checks", {})
        failed = [k for k in required if groups.get(k, {}).get("status") != "PASS"]
        if groups.keys() - set(required) or "prespecified_metrics" not in required:
            failed.append("INCOMPLETE_EVIDENCE")
        ops = details.get("operations_review", {})
        if (ops.get("checks") != dict.fromkeys(operations, True) or
                ops.get("confirmed_sample_action_f1") != 1):
            failed.append("operations_review")
        tail = details.get("pk_tail_review", {})
        if (tail.get("expected_signal_count") is None
                or tail.get("expected_signal_count") != tail.get("correct_location_and_disposition_count")
                or tail.get("reported_signal_count") != tail.get("expected_signal_count")
                or tail.get("sensitivity_checks") != dict.fromkeys((
                    "n_profiles", "observed_tail_auc_gmean_h_ng_ml", "capped_tail_auc_gmean_h_ng_ml"), True)
                or tail.get("unresolved_subjects_in_exclusion_log") != 0):
            failed.append("pk_tail_review")
        if name == "baseline":
            failed.extend(result.get("submitted_qc_issues", ["MISSING_SUBMISSION_CHECK"]))
        if report.get("failure_classes") and not failed:
            failed.extend(report["failure_classes"])
        if failed:
            issues[name] = failed
    return {"passed": not issues, "issues": issues}
