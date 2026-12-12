"""Observed repeat-dose NCA. Also embedded in the standalone reference."""

import csv
import math
from pathlib import Path
from statistics import stdev

from scipy.stats import t as student_t


def _repeat_window(index, draws, times):
    bounds = {float(row["nominal_h"]): row for row in draws}
    start, end = bounds[0], bounds[24]
    day = int(index["day"])
    result = dict(subject=index["subject"], day=day, dose_id=index["dose_id"],
                  start_id=start["sample_id"], end_id=end["sample_id"],
                  auc_0_24=None, bridged_blq=False)
    if index["status"] != "GIVEN":
        return dict(result, status="NO_DOSE")
    origin = float(index["actual_h"])
    last = float(end["actual_h"])
    initial_blank = day == 1 and start["status"] == "BLQ"
    if (start["order"] != "PRE" or float(start["actual_h"]) != origin
            or not (initial_blank or start["status"] == "QUANTIFIED")):
        return dict(result, status="INVALID_START")
    if any(origin < clock < last or (clock == last and end["order"] != "PRE") for clock in times):
        return dict(result, status="REDOSED")
    if last != origin + 24 or end["status"] != "QUANTIFIED":
        return dict(result, status="INVALID_END")
    inside = [row for row in draws if origin < float(row["actual_h"]) < last]
    points = sorted((float(r["actual_h"]), float(r["ng_ml"])) for r in inside
                    if r["status"] == "QUANTIFIED")
    if not any(value > 0 for _, value in points):
        return dict(result, status="NO_INTERIOR")
    points.insert(0, (origin, 0. if initial_blank else float(start["ng_ml"])))
    points.append((last, float(end["ng_ml"])))
    segments = []
    for (a, x), (b, y) in zip(points, points[1:]):
        mean = (x - y) / math.log1p((x - y) / y) if x > y > 0 else (x + y) / 2
        segments.append((b - a) * mean)
    return dict(result, status="OK", auc_0_24=math.fsum(segments),
                bridged_blq=any(r["status"] == "BLQ" for r in inside))


def _repeat_inference(ratios):
    values = [row["log_ratio"] for row in ratios]
    n = len(values)
    center = math.fsum(values) / n if n else None
    se = stdev(values) / math.sqrt(n) if n > 1 else None
    radius = float(student_t.ppf(.95, n - 1)) * se if n > 1 else None
    return dict(analysis="DAY7_VS_DAY1", n_pairs=n,
                gmr=math.exp(center) if n else None, log_se=se,
                ci90_lower=math.exp(center - radius) if n > 1 else None,
                ci90_upper=math.exp(center + radius) if n > 1 else None,
                interpretation="OCCASION_COMPARISON")


def repeat_evidence(workspace):
    folder = Path(workspace) / "data/repeat"
    doses, samples = {}, {}
    with (folder / "doses.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            doses.setdefault(row["subject"], {})[int(row["day"])] = row
    with (folder / "samples.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            samples.setdefault((row["subject"], int(row["day"])), []).append(row)

    windows, pairs, ratios = [], [], []
    for subject, ledger in sorted(doses.items()):
        given = {d: float(r["actual_h"]) for d, r in ledger.items() if r["status"] == "GIVEN"}
        previous = [clock for d, clock in given.items() if d < 7]
        gap = given[7] - max(previous) if previous and 7 in given else None
        trough = next((float(r["ng_ml"]) for r in samples[subject, 7]
                       if r["order"] == "PRE" and float(r["actual_h"]) == 144
                       and r["status"] == "QUANTIFIED"), None)
        first, final = [_repeat_window(ledger[d], samples[subject, d], given.values()) for d in (1, 7)]
        windows.extend([first, final])
        a, b = first["auc_0_24"], final["auc_0_24"]
        if len(given) < 7:
            status = "INCOMPLETE_COURSE"
        elif a is None or b is None or min(a, b) <= 0:
            status = "INELIGIBLE_WINDOW"
        else:
            status = "PAIRED"
            ratios.append(dict(subject=subject, log_ratio=math.log(b / a)))
        pairs.append(dict(subject=subject, doses_given=len(given), status=status,
                          day7_predose_ng_ml=trough, prior_gap_h=gap))
    return dict(repeat_windows=windows, repeat_pairs=pairs, repeat_ratios=ratios,
                repeat_inference=[_repeat_inference(ratios)])
