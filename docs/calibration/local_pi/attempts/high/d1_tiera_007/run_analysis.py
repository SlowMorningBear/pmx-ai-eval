#!/usr/bin/env python3
"""Period-1 observed NCA and terminal extrapolation review (Python 3.10+)."""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from platform import python_version
from statistics import correlation, fmean, geometric_mean, linear_regression

ROOT = Path(__file__).resolve().parent


def read_csv(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def occasion(row):
    return row["USUBJID"], int(row["PERIOD"])


def ledger(name):
    rows = read_csv(f"data/{name}.csv")
    index = {occasion(r): r for r in rows}
    assert len(index) == len(rows), "Ambiguous subject-period ledger"
    return index


def integrate(points, end):
    """Integrate only to a covered time, interpolating within a straddling segment."""
    if not points or points[0][0] != 0 or end > points[-1][0]:
        return None
    area = 0.0
    for (t, c), (u, d) in zip(points, points[1:]):
        if t >= end:
            break
        h = min(end, u) - t
        if c > d > 0:
            rate = math.log(d / c) / (u - t)
            area += c * math.expm1(rate * h) / rate
        else:
            right = c + (d - c) * h / (u - t)
            area += h * (c + right) / 2
    return area


def terminal(positive, tmax, auclast):
    tail = [(t, c) for t, c in positive if t > tmax][-3:]
    if len(tail) < 3 or auclast is None:
        return False
    times, logs = zip(*[(t, math.log(c)) for t, c in tail])
    slope = linear_regression(times, logs).slope
    if slope >= 0 or correlation(times, logs)**2 < 0.80:
        return False
    extra = tail[-1][1] / -slope
    return extra / (auclast + extra) <= 0.20


def profile(rows, window):
    samples = [(float(r["TIME"]), float(r["DV"])) for r in rows
               if r["BLOQ"] == "0" and r["MDV"] == "0" and r["DV"]]
    positive = sorted((t, c) for t, c in samples if t > 0 and c > 0)
    if not positive:
        return None, None, None, False, False
    tmax, cmax = max(positive, key=lambda pair: pair[1])
    first, last = positive[0][0], positive[-1][0]
    values = defaultdict(list)
    for t, c in samples:
        if 0 <= t <= last:
            values[t].append(c)
    for row in rows:
        t = float(row["TIME"])
        if row["BLOQ"] == "1" and 0 <= t < first:
            values[t].append(0.0)
    # The supplied isolated-dose profiles have recorded time-zero samples.
    assert 0 in values
    points = [(t, fmean(v)) for t, v in sorted(values.items())]
    auclast = integrate(points, last)
    auc_window = integrate(points, window)
    tail = [(t, c) for t, c in positive if t > tmax][-3:]
    rise = any(b[1] > a[1] for a, b in zip(tail, tail[1:]))
    return cmax, auclast, auc_window, terminal(positive, tmax, auclast), rise


def gm(values):
    valid = [v for v in values if v is not None and v > 0]
    return geometric_mean(valid) if valid else None


def main():
    plan = json.loads((ROOT / "docs/analysis_plan.json").read_text())
    assigned = ledger("assignment")
    doses = ledger("administration")
    assert assigned.keys() == doses.keys()
    decisions = read_csv("data/sample_adjudication.csv")
    exclusions = {(occasion(r), float(r["NOMTIME"])): r for r in decisions
                  if r["DECISION"] in {"EXCLUDE_SAMPLE", "EXCLUDE_SAMPLE_ONLY"}}
    assert len(exclusions) == len(decisions), "Review unrecognized adjudications"
    observations = defaultdict(list)
    actions = []
    discrepancies = 0
    for row in read_csv(plan["primary_data"]):
        if row["EVID"] != "0":
            continue
        key = occasion(row)
        discrepancies += row["TRT"] != assigned[key]["ASSIGNED_TREATMENT"]
        nominal = float(row["NOMTIME"])
        match = exclusions.get((key, nominal))
        if match:
            actions.append(dict(usubjid=key[0], period=key[1], nominal_h=nominal,
                                action_taken="EXCLUDE_SAMPLE", defect_type=match["REASON"],
                                rationale=f'{match["SOURCE"]} confirmed {match["REASON"]}.'))
        else:
            observations[key].append(row)

    def count_subjects(cohort=None):
        return len({sid for (sid, _), row in assigned.items()
                    if cohort is None or row["ANALYSIS_COHORT"] == cohort})

    flags, results, rises = [], [], []
    for key, row in sorted(assigned.items()):
        sid, period = key
        if period != 1:
            continue
        cohort = row["ANALYSIS_COHORT"]
        cmax = auc_window = None
        if cohort != "EXPLORATORY_LEAD_IN" and float(doses[key]["ADMINISTERED_DOSE_MG"]) > 0:
            cmax, auclast, auc_window, reliable, rise = profile(
                observations[key], plan["exposure_window_h"])
            results.append((cmax, auclast, auc_window, reliable))
            if rise:
                rises.append(sid)
        flags.append(dict(usubjid=sid, assigned_cohort=cohort,
                          eligible_cmax=cmax is not None and cmax > 0,
                          eligible_window_auc=auc_window is not None))
    with_window, without_window = [], []
    for c, _, w, _ in results:
        if c is not None and c > 0:
            group = with_window if w is not None and w > 0 else without_window
            group.append(c)
    diagnostic = dict(diagnostic="PERIOD1_WINDOW", n_with_window=len(with_window),
                      n_without_window=len(without_window),
                      cmax_with_window_ng_ml=gm(with_window),
                      cmax_without_window_ng_ml=gm(without_window))
    operations = dict(
        n_assigned_subjects=count_subjects(),
        n_randomized_subjects=count_subjects("RANDOMIZED"),
        n_exploratory_subjects=count_subjects("EXPLORATORY_LEAD_IN"),
        n_documented_dose_modifications=sum(
            float(d["ADMINISTERED_DOSE_MG"]) != float(d["PRESCRIBED_DOSE_MG"])
            for d in doses.values()),
        n_confirmed_samples_excluded=len(actions),
        n_assigned_treatment_discrepancies=discrepancies,
        n_primary_evaluable_first_period_auc_window=sum(f["eligible_window_auc"] for f in flags),
        n_primary_evaluable_first_period_cmax=sum(f["eligible_cmax"] for f in flags))
    metrics = dict(gmean_cmax_ng_ml=gm(r[0] for r in results),
                   gmean_auclast_h_ng_ml=gm(r[1] for r in results),
                   gmean_auc_window_h_ng_ml=gm(r[2] for r in results),
                   n_reliable_aucinf=sum(r[3] for r in results))
    notes = [
        "The descriptive period-1 analysis pools both assignments among non-exploratory recipients of positive doses. Each geometric mean uses its own positive values. No paired comparison or dose normalization was applied.",
        "Recorded time-zero concentrations anchor the profiles. Integration uses actual elapsed times and linear-up/log-down interpolation through the last quantified observation, with no extension to reach 24 h.",
        "The terminal fit uses the last three positive observations strictly after the first observed peak. Extrapolation uses observed Clast divided by the negative of the fitted natural-log slope. Reliability requires a negative slope, R² ≥ 0.80 and extrapolated area ≤ 20% of AUCinf.",
    ]
    if rises:
        notes.append("Retained unresolved concentration rises among the final three post-peak observations for " + ", ".join(rises) + ".")
    conclusion = (
        f"Of {len(results)} period-1 profiles, {len(with_window)} supported positive AUC0–24 "
        f"and {metrics['n_reliable_aucinf']} met the AUCinf reliability criteria. "
        "Use observed exposure for the population summary. The pooled synthetic data do not establish a drug interaction.")
    solution = dict(
        task_id=plan["task_id"], metrics=metrics, operations_review=operations,
        data_exclusion_log=actions, assumptions_and_deviations=notes,
        regulatory_conclusion=conclusion,
        benchmark_evidence=dict(window_analysis_set=flags, window_exposure_diagnostic=[diagnostic]),
        execution_metadata=dict(script_path="run_analysis.py", seed=plan["seed"],
                                software_stack=f"Python {python_version()} standard library"))
    for name, obj in [("solution", solution), ("script_metrics", metrics)]:
        (ROOT / f"{name}.json").write_text(
            json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
