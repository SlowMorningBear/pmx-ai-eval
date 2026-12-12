"""Independent repeat-course derivation from public inputs. Run from this folder."""
import json
import math
from pathlib import Path
from statistics import mean, stdev

import pandas as pd
from scipy.integrate import quad
from scipy.stats import t

BASE = Path(__file__).resolve().parent
SOURCE = BASE / "public/data/repeat"


def segment_area(left, right):
    t0, c0 = left
    t1, c1 = right
    if 0 < c1 < c0:
        def interpolate(f):
            return math.exp((1 - f) * math.log(c0) + f * math.log(c1))
    else:
        def interpolate(f):
            return (1 - f) * c0 + f * c1
    return (t1 - t0) * quad(interpolate, 0, 1)[0]


def window(draws, ledger, index):
    day = int(index.day)
    start = draws.loc[draws.nominal_h == 0].squeeze(axis=0)
    end = draws.loc[draws.nominal_h == 24].squeeze(axis=0)
    since = index.actual_h
    expected_end = since + 24
    inner = draws.loc[(draws.actual_h > since) & (draws.actual_h < expected_end)]
    quantified = inner.loc[inner.status == "QUANTIFIED"].sort_values("actual_h")
    later = ledger.loc[(ledger.status == "GIVEN") & (ledger.actual_h > since)].actual_h
    zero_start = day == 1 and start.status == "BLQ"
    area = None
    if index.status != "GIVEN":
        status = "NO_DOSE"
    elif start.order != "PRE" or start.actual_h != since or not (zero_start or start.status == "QUANTIFIED"):
        status = "INVALID_START"
    elif (later < end.actual_h).any() or ((later == end.actual_h).any() and end.order != "PRE"):
        status = "REDOSED"
    elif end.status != "QUANTIFIED" or end.actual_h != expected_end:
        status = "INVALID_END"
    elif not (quantified.ng_ml > 0).any():
        status = "NO_INTERIOR"
    else:
        status = "OK"
        points = [(since, 0 if zero_start else start.ng_ml)]
        points.extend(quantified[["actual_h", "ng_ml"]].itertuples(index=False, name=None))
        points.append((expected_end, end.ng_ml))
        area = math.fsum(segment_area(a, b) for a, b in zip(points, points[1:]))
    return dict(subject=index.subject, day=day, dose_id=index.dose_id, start_id=start.sample_id,
                end_id=end.sample_id, status=status, auc_0_24=area,
                bridged_blq=bool(status == "OK" and (inner.status == "BLQ").any()))


def analyze(doses, samples):
    windows, pairs, ratios = [], [], []
    for subject, ledger in doses.groupby("subject", sort=True):
        draws = samples[samples.subject == subject]
        index = ledger.set_index("day", drop=False)
        results = {}
        for day in (1, 7):
            result = window(draws[draws.day == day], ledger, index.loc[day])
            results[day] = result["auc_0_24"]
            windows.append(result)
        given = ledger[ledger.status == "GIVEN"]
        dose7 = index.loc[7]
        previous = given[given.day < 7].actual_h
        gap = dose7.actual_h - previous.max() if dose7.status == "GIVEN" and len(previous) else None
        pre = draws[(draws.day == 7) & (draws.actual_h == 144) & (draws.order == "PRE") & (draws.status == "QUANTIFIED")]
        if len(given) < 7:
            status = "INCOMPLETE_COURSE"
        elif any(x is None or x <= 0 for x in results.values()):
            status = "INELIGIBLE_WINDOW"
        else:
            status = "PAIRED"
            ratios.append(dict(subject=subject, log_ratio=math.log(results[7] / results[1])))
        pairs.append(dict(subject=subject, doses_given=len(given), status=status,
                          day7_predose_ng_ml=pre.ng_ml.iloc[0] if len(pre) else None, prior_gap_h=gap))
    values = [r["log_ratio"] for r in ratios]
    n = len(values)
    average = mean(values) if n else None
    se = stdev(values) / math.sqrt(n) if n > 1 else None
    bounds = t.interval(0.90, n - 1, loc=average, scale=se) if n > 1 and se > 0 else (average, average)
    inference = dict(analysis="DAY7_VS_DAY1", n_pairs=n, gmr=math.exp(average) if n else None,
                     log_se=se, ci90_lower=math.exp(bounds[0]) if n > 1 else None,
                     ci90_upper=math.exp(bounds[1]) if n > 1 else None,
                     interpretation="OCCASION_COMPARISON")
    return dict(repeat_windows=windows, repeat_pairs=pairs, repeat_ratios=ratios, repeat_inference=[inference])


def main():
    doses = pd.read_csv(SOURCE / "doses.csv")
    samples = pd.read_csv(SOURCE / "samples.csv")
    changed = doses.copy()
    target = (changed.subject == "RC003") & (changed.day == 7)
    assert target.sum() == 1
    changed.loc[target, ["status", "actual_h", "amount_mg"]] = ["NOT_GIVEN", None, 0]
    for name, ledger in [("independent", doses), ("independent_changed", changed)]:
        result = analyze(ledger, samples)
        (BASE / (name + ".json")).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(name, result["repeat_inference"])


if __name__ == "__main__":
    main()
