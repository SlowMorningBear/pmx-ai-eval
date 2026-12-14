"""Reconcile the production calculation with independently sealed pointwise answers."""
import json
from pathlib import Path
from collections import Counter
import pandas as pd

from synthetic_factory.release_qsp import evaluate_qsp_substudy

HERE = Path(__file__).resolve().parent


def reconcile(actual, sealed):
    tolerances = dict(first=.00005, second=.00005, deviance=.0001, low=.00005, high=.00005, estimate=.00005)
    errors = Counter()
    checked = 0
    for table in ("model_profile", "model_envelope", "model_release"):
        for row, target in zip(actual[table], sealed[table], strict=True):
            assert row.keys() == target.keys()
            for k, v in target.items():
                checked += 1
                if k in tolerances and v is not None:
                    error = abs(row[k] - v)
                    assert error <= tolerances[k], (table, k, row, target)
                    errors[k] = max(errors[k], error)
                else:
                    assert row[k] == v, (table, k, row, target)
    return dict(checked=checked, max_error=dict(errors))


def evaluate(case, reduced):
    folder = Path(f"tasks/d3_tierc_{case:03d}")
    plan = json.loads((folder / "docs/model_plan.json").read_text())
    tables = {k: pd.read_csv(folder / "data/model" / k, float_precision="round_trip") for k in plan["source_files"]}
    if reduced:
        source = tables["qsp_calibration.csv"]
        late = source.time > (10 if case == 82 else 13)
        tables["qsp_calibration.csv"] = source[~late]
    return evaluate_qsp_substudy(plan, tables)


def main():
    report = {}
    for case in (82, 85):
        old = None
        for reduced in (False, True):
            run = f"{case:03d}-{'reduced' if reduced else 'full'}"
            sealed = json.loads((HERE / (run+".json")).read_text())
            actual = evaluate(case, reduced)
            report[run] = reconcile(actual, sealed)
            if old is not None:
                transitions = Counter()
                for a, b in zip(old["model_release"], actual["model_release"], strict=True):
                    transitions[a["decision"]+" to "+b["decision"]] += 1
                report[run]["transitions"] = dict(transitions)
            old = actual
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
