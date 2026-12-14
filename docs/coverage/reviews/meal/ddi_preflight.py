"""Independent data and estimability audit of the original 113 DDI cohort."""
import csv
import json
from collections import Counter, defaultdict
from math import exp, isclose, log
from pathlib import Path

import numpy as np
from scipy.stats import t

ROOT = Path("tasks/d5_tiera_113")


def source(name):
    with (ROOT / "data" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def key(row):
    return row["USUBJID"], int(row["PERIOD"])


def integrate(points):
    assert points[0] == (0, 0) and points[-1][0] >= 24
    area = 0
    for (a, x), (b, y) in zip(points, points[1:]):
        assert b > a and y > 0
        area += (b-a)*((y-x)/log(y/x) if y < x else (y+x)/2)
    return area, max(c for time, c in points if time > 0)


def contrasts(window=None):
    allocation, doses = source("assignment"), source("administration")
    assigned = {key(r): r for r in allocation}
    dose = {key(r): r for r in doses}
    assert not source("sample_adjudication")
    groups = defaultdict(list)
    for r in source("pkpd_clean"):
        groups[key(r)].append(r)
    subjects = sorted({s for s, p in groups})
    assert len(assigned) == len(dose) == len(allocation) == len(doses) == 2*len(subjects)
    assert assigned.keys() == dose.keys() == groups.keys()
    meals, sequences = {}, {}
    design, values, terminal = [], [], 0
    for i, sub in enumerate(subjects):
        for period in (1, 2):
            k = sub, period
            a, d, rows = assigned[k], dose[k], groups[k]
            seq = a["SEQUENCE"]
            assert a["ANALYSIS_COHORT"] == "RANDOMIZED" and seq in ("RT", "TR")
            assert sequences.setdefault(sub, seq) == seq
            test = seq[period-1] == "T"
            expected = "VICTIM_WITH_INHIBITOR" if test else "VICTIM_ALONE"
            assert a["ASSIGNED_TREATMENT"] == expected
            assert {r["TRT"] for r in rows} == {expected}
            assert d["ADMINISTRATION_STATUS"] == "ADMINISTERED" and d["ROUTE"] == "ORAL"
            amount, = [float(r["AMT"]) for r in rows if r["EVID"] == "1"]
            assert amount == float(d["ADMINISTERED_DOSE_MG"]) == float(d["PRESCRIBED_DOSE_MG"]) == 100
            fed, = {r["FAST_FED_STATUS"] for r in rows}
            assert meals.setdefault(sub, fed) == fed
            samples = [r for r in rows if r["EVID"] == "0"]
            blq = [r for r in samples if r["BLOQ"] == "1"]
            assert all(r["MDV"] == "1" and float(r["TIME"]) == 48 for r in blq)
            terminal += len(blq)
            points = sorted((float(r["TIME"]), float(r["DV"])) for r in samples if r["BLOQ"] == "0")
            assert len(points) + len(blq) == len(samples) == 14
            assert any(x == 24 for x, _ in points)
            values.append(integrate(points if window is None else [p for p in points if p[0] <= window]))
            design.append([int(j == i) for j in range(len(subjects))]+[int(period == 2), int(test), int(fed=="FED")])
    x = np.array(design)
    rank = np.linalg.matrix_rank(x[:, :-1])
    assert rank == len(subjects)+2 == np.linalg.matrix_rank(x)
    return x[:, :-1], np.log(values), dict(pairs=len(subjects), sequences=dict(Counter(sequences.values())),
        meal_by_subject=dict(Counter(meals.values())), terminal_blq=terminal, ddi_rank=int(rank),
        rank_with_food=int(np.linalg.matrix_rank(x)))


def fit(x, y):
    beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    df = len(y)-int(rank)
    assert rank == x.shape[1] and df > 0
    mse = np.sum((y - x @ beta)**2)/df
    se = float(np.sqrt(mse * np.linalg.inv(x.T @ x)[-1, -1]))
    half = se*t.ppf(.95, df)
    ratio = float(beta[-1])
    return dict(residual_df=df, log_treatment_effect=ratio, log_treatment_se=se,
                gmr=exp(ratio), ci90_lower=exp(ratio-half), ci90_upper=exp(ratio+half))


def audit():
    x, y, result = contrasts()
    names = ("AUCLAST", "CMAX")
    fits = {name: fit(x, y[:, i]) for i, name in enumerate(names)}
    # Open the existing reference only after reconstruction.
    gold = json.loads((ROOT / "grader/gold_solution/solution.json").read_text())
    metrics = gold["metrics"]
    assert result["pairs"] == metrics["n_primary_pairs"]
    assert metrics["decision"] == "EXPOSURE_RATIOS_ONLY"
    rows = gold["benchmark_evidence"]["crossover_interval_audit"]
    assert len(rows) == 2 and {r["endpoint"] for r in rows} == set(names)
    for r in rows:
        assert r["decision"] == metrics["decision"] and r["n_finite_pairs"] == result["pairs"]
        prefix = "auc" if r["endpoint"] == "AUCLAST" else "cmax"
        for k, v in fits[r["endpoint"]].items():
            assert isclose(r[k], v, rel_tol=0, abs_tol=1e-10), (k, r[k], v)
            if k in ("gmr", "ci90_lower", "ci90_upper"):
                assert round(v, 6) == metrics[prefix+"_"+k]
    x24, y24, _ = contrasts(24)
    return dict(**result, fits=fits, exploratory_auc_0_24=fit(x24, y24[:, 0]))


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
