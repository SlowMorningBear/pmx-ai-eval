"""Observed longitudinal associations, independent of the source generator."""

import csv
from datetime import date
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import expit
from scipy.stats import norm


def fit_landmark(endpoint, rows):
    """Unpenalized logistic score iteration with a feasibility check for separation."""
    n = len(rows)
    positives = sum(y for _, _, y in rows)
    model = dict(endpoint=endpoint, n=n, positives=positives, scope="ASSOCIATION_ONLY",
                 intercept=None, beta=None, severity_beta=None, se=None, odds_ratio=None, lower=None, upper=None)
    if min(positives, n-positives) < 5:
        return dict(model, status="INSUFFICIENT")
    x = np.array([[1., log2_auc, (score-50)/10] for log2_auc, score, _ in rows])
    y = np.array([outcome for _, _, outcome in rows])
    if np.linalg.matrix_rank(x) < 3:
        return dict(model, status="RANK_DEFICIENT")
    signed = x*(2*y-1)[:, None]
    # A separating direction can be scaled to have total signed margin >= 1.
    feasible = linprog(np.zeros(3), A_ub=-np.vstack([signed, signed.sum(0)]),
                       b_ub=np.r_[np.zeros(n), -1.], bounds=(None, None), method="highs")
    if feasible.success:
        return dict(model, status="SEPARATED")
    if feasible.status != 2:
        raise ValueError("Separation check failed")
    coeff = np.zeros(3)
    for _ in range(100):
        p = expit(x @ coeff)
        information = x.T @ ((p*(1-p))[:, None] * x)
        step = np.linalg.solve(information, x.T @ (y-p))
        if np.max(np.abs(step)) < 1e-11:
            break
        coeff += step
    else:
        raise ArithmeticError("Logistic score iteration did not converge")
    se = math.sqrt(np.linalg.inv(information)[1, 1])
    beta = float(coeff[1])
    half = norm.ppf(.975)*se
    return dict(model, status="ESTIMATED", intercept=float(coeff[0]), beta=beta,
                severity_beta=float(coeff[2]), se=se, odds_ratio=math.exp(beta),
                lower=math.exp(beta-half), upper=math.exp(beta+half))


def landmark_evidence(workspace):
    base = Path(workspace)/"data"

    def read(name):
        with (base/name).open(encoding="utf-8", newline="") as source:
            return list(csv.DictReader(source))

    def first(name, field):
        return {r["USUBJID"]: r[field] for r in read(name) if r["PERIOD"] == "1"}

    arms = first("administration.csv", "PRESCRIBED_DOSE_MG")
    cohorts = first("assignment.csv", "ANALYSIS_COHORT")
    records = {r["subject"]: r for r in read("landmark/participants.csv")}
    if records.keys() != cohorts.keys() or records.keys() != arms.keys():
        raise ValueError("Longitudinal subject roster mismatch")
    revisions = {}
    for row in sorted(read("landmark/corrections.csv"), key=lambda r: int(r["revision"])):
        if row["status"] == "CONFIRMED":
            revisions[row["record_id"]] = row
    courses, events = {}, {}
    for row in read("landmark/administrations.csv"):
        corrected = revisions.get(row["record_id"], row)
        courses.setdefault(row["subject"], {})[row["date"]] = corrected
    for row in read("landmark/events.csv"):
        if int(row["grade"]) >= 3:
            events.setdefault(row["subject"], []).append((row["onset"], row["event_id"]))

    history = []
    outcomes = {"RESPONSE": [], "SAFETY": []}
    fit = {name: [] for name in outcomes}
    for subject, patient in sorted(records.items()):
        start = date.fromisoformat(patient["start_date"])

        def day(stamp):
            return (date.fromisoformat(stamp)-start).days+1

        treated = day(patient["treated_through"])
        followed = day(patient["safety_through"])
        course = {day(stamp): r for stamp, r in courses[subject].items()}
        if set(course) != set(range(1, treated+1)):
            raise ValueError("Incomplete daily roster")
        amounts = {k: float(r["actual_mg"]) for k, r in course.items()}
        mg = int(float(arms[subject]))
        modified = [k for k, amount in amounts.items() if amount != mg]
        aucs = [float(row["auc"]) for k, row in course.items() if k <= 14 and row["auc"]]
        auc = math.fsum(aucs) if len(aucs) == 14 else None
        log_auc = math.log2(auc/56000) if auc and auc > 0 else None
        history.append(dict(subject=subject, assigned_mg=mg, treated_days=treated,
                            actual_mg_14=math.fsum(v for k, v in amounts.items() if k <= 14),
                            actual_mg_total=math.fsum(amounts.values()), modified_days=len(modified),
                            first_modified_day=min(modified, default=None), auc14=auc, log2_auc=log_auc))
        onset, event = min(((day(stamp), key) for stamp, key in events.get(subject, [])
                            if 1 <= day(stamp) <= min(followed, 42)), default=(None, None))
        status = "ELIGIBLE"
        if cohorts[subject] != "RANDOMIZED":
            status = "LEAD_IN"
        elif treated < 14:
            status = "STOPPED_EARLY"
        elif log_auc is None:
            status = "NO_EXPOSURE"
        safety = status
        if safety == "ELIGIBLE":
            if followed < 14:
                safety = "SHORT_HISTORY"
            elif onset is not None and onset <= 14:
                safety = "PRIOR_EVENT"
        response = None
        if status == "ELIGIBLE" and patient["response"] and patient["response_date"] and day(patient["response_date"]) == 42:
            response = int(patient["response"])
        incident = None
        if safety == "ELIGIBLE":
            incident = 1 if onset is not None else (0 if followed >= 42 else None)
        outcomes["RESPONSE"].append(dict(subject=subject, status=status, outcome=response))
        outcomes["SAFETY"].append(dict(subject=subject, status=safety, outcome=incident,
                                       first_event_id=event, first_event_day=onset))
        for endpoint, value in [("RESPONSE", response), ("SAFETY", incident)]:
            if value is not None:
                fit[endpoint].append((log_auc, float(patient["severity"]), value))

    result = {"landmark_history": history, "landmark_arms": []}
    for endpoint, rows in outcomes.items():
        name = "landmark_"+endpoint.lower()
        result[name] = rows
        result[name+"_model"] = [fit_landmark(endpoint, fit[endpoint])]
        for dose in sorted(set(int(float(v)) for v in arms.values())):
            assigned = [r for r in rows if r["status"] != "LEAD_IN" and float(arms[r["subject"]]) == dose]
            eligible = [r["outcome"] for r in assigned if r["status"] == "ELIGIBLE"]
            n = len(eligible)
            missing = eligible.count(None)
            positives = eligible.count(1)
            result["landmark_arms"].append(dict(endpoint=endpoint, assigned_mg=dose, assigned=len(assigned),
                eligible=n, observed=n-missing, positives=positives, missing=missing,
                lower=positives/n if n else None, upper=(positives+missing)/n if n else None))
    return result
