"""Reconcile the expanded 134 independent trial probability checks."""

import csv
import json
import math
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
N = 20000


def load(name):
    return json.loads((HERE / name).read_text())


def validate(records, doses):
    expected = {"fixed", "uncertain", "null"}
    if len(doses) == 2:
        expected.add("stress")
    assert set(records) == expected
    for mode, metrics in records.items():
        if mode == "null":
            assert set(metrics) == {"any_reject"}
            continue
        kinds = ["select", "latent"] if len(doses) == 2 else ["select"]
        for kind in kinds:
            probs = [metrics[f"{kind}_{d}"][0] for d in [*doses, "NONE"]]
            assert abs(sum(probs)-1) < 1e-12
            assert all(abs(round(p*N)-p*N) < 1e-9 for p in probs)
        for key, (p, se) in metrics.items():
            assert 0 <= p <= 1 and 0 <= se < .003536
            if mode == "stress" and key.startswith(("latent_", "missed_")):
                assert metrics[key] == records["uncertain"][key]


def smooth_se(p):
    p = (p*N+.5)/(N+1)
    return math.sqrt(p*(1-p)/N)


def comparisons():
    primary = load("simulation.json")
    independent = load("blind/trial.json")
    design = load("design_checks.json")
    z = design["comparison_z"]
    rows = []
    for task, doses in [("d8_tierc_199", [160, 240, 360]), ("d8_tierc_200", [100, 150])]:
        runs = [primary[task]["0"]["scenarios"], independent[task], primary[task]["2"]["scenarios"]]
        for record in runs:
            validate(record, doses)
        exact = design["null_"+task[-3:]]["family"]
        for rep in (0, 1):
            p = runs[rep]["null"]["any_reject"][0]
            limit = z*math.sqrt(exact*(1-exact)/N) + 2/N
            rows.append([task, "null", rep, "any_reject", exact, p, abs(exact-p), limit])
        for mode, metrics in runs[0].items():
            if mode == "null":
                continue
            for rep in (1, 2):
                other = runs[rep][mode]
                assert set(metrics) == set(other)
                for key, (p, se) in metrics.items():
                    if mode == "stress" and key.startswith("latent_"):
                        continue
                    q, se2 = other[key]
                    if key.startswith(("select_", "latent_")):
                        se, se2 = smooth_se(p), smooth_se(q)
                    limit = z*math.hypot(se, se2)+2/N
                    rows.append([task, mode, rep, key, p, q, abs(p-q), limit])
    assert len(rows) == 134
    assert all(row[-2] <= row[-1] for row in rows), [r for r in rows if r[-2] > r[-1]]
    return rows


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("task,scenario,replicate,metric,reference,estimate,abs_error,limit".split(","))
    writer.writerows(comparisons())
