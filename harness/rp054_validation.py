"""Evaluator-only second stage for the 054 repeated oral exercise."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

from harness.scorers.evidence import _score_rows
from synthetic_factory.rp054 import RPPanel, rp_choice, rp_forecasts, rp_joint, rp_nodes, rp_sources


def freeze_forecasts(task, evidence):
    """Check public inputs and forecasts before opening any private assays."""
    gold = json.loads((task/"grader/gold_solution/solution.json").read_bytes())["benchmark_evidence"]
    rubric = json.loads((task/"grader/ground_truth.json").read_bytes())["evidence_rubric"]
    groups = [{**group, "rows": gold[group["id"]]} for group in rubric["groups"]
              if group["id"].startswith("rp_")]
    if len(groups) != 6:
        raise ValueError("Invalid repeated-dose contract")
    failed = [group["id"] for group in groups
              if _score_rows(group, evidence.get(group["id"]))[0] != 1.]
    if failed:
        raise ValueError("Withhold qualification. Public evidence failed " + ", ".join(failed))
    data, _ = rp_sources(task)
    fits = evidence["rp_fit"]
    if (len(fits) != 3 or {f["model"] for f in fits} != {"constant", "clearance", "input"}
            or any(f["status"] != "OK" or f["converged"] != 2 for f in fits)):
        raise ValueError("Incomplete comparison. Withhold predictive qualification.")
    for f in fits:
        if (not 2 < f["c"] < 25 or not .05 < f["omega"] < 1 or not .05 < f["sigma"] < 1 or
                (f["b"] is not None if f["model"] == "constant" else not -.8 < f["b"] < 1.2)):
            raise ValueError("Invalid fit parameters")
    choice = rp_choice(fits)
    if evidence["rp_choice"] != [choice]:
        raise ValueError("Inconsistent model selection")
    predictions = {(r["model"], r["record"]): r for r in evidence["rp_forecast"]}
    expected = rp_forecasts(data, fits, choice)
    if len(predictions) != len(expected) or len(predictions) != len(evidence["rp_forecast"]):
        raise ValueError("Duplicate or incomplete forecasts")
    for row in expected:
        supplied = predictions.get((row["model"], row["record"]))
        if not supplied or not (0 <= supplied["p_blq"] <= 1 and
                                0 < supplied["lower"] < supplied["median"] < supplied["upper"]):
            raise ValueError("Invalid probability or interval")
        if any(not np.isclose(supplied[k], row[k], atol=1e-5, rtol=1e-4)
                               for k in ("lower", "median", "upper", "p_blq")):
            raise ValueError("Forecast incompatible with population fit and dosing")
    return data, predictions, choice["selected"]


def validate_054(task, evidence):
    data, predictions, selected = freeze_forecasts(task, evidence)
    inputs = pd.read_csv(task/"grader/validation/assays.csv").set_index("record", verify_integrity=True)
    schedule = pd.read_csv(task/"data/repeat_pk/samples.csv").set_index("record")
    valid = data[0].query("partition == 'validation'").index
    expected = schedule[schedule.subject.isin(valid)]
    retained = data[2][data[2].partition == "validation"].index
    if not set(retained) <= set(inputs.index) <= set(expected.index):
        raise ValueError("Validation assay key mismatch")
    inputs = inputs.loc[retained]
    if (not inputs.subject.equals(expected.loc[inputs.index, "subject"]) or
            not inputs.blq.isin([0, 1]).all() or not inputs.blq.eq(1).equals(inputs.ng_ml.isna()) or
            not np.isfinite(inputs.ng_ml.dropna()).all() or
            (inputs.ng_ml < expected.loc[inputs.index, "lloq"]).any()):
        raise ValueError("Validation assay mismatch")
    subjects, summaries, nll = [], [], {}
    fits = {r["model"]: r for r in evidence["rp_fit"]}
    nodes = rp_nodes(480)
    for label in ("constant", "clearance", "input", "omit"):
        fit = fits[selected if label == "omit" else label]
        panel = RPPanel(data, "validation", omit=label == "omit")
        s = panel.samples
        curves = panel.log_curve(fit["model"], fit["c"], fit["b"], fit["omega"]*nodes[0])
        ll, _ = rp_joint(panel, curves, fit["sigma"], nodes, inputs.loc[s.index])
        nll[label] = float(-ll.mean())
        subjects.extend(dict(model=label, subject=key, loglik=float(x)) for key, x in zip(panel.people.index, ll))
        daily = []
        for r in s[s.day == 14].itertuples():
            forecast = predictions[label, r.Index]
            low, high = forecast["lower"], forecast["upper"]
            blq, y = inputs.loc[r.Index, ["blq", "ng_ml"]]
            covered = int(low <= y <= high)
            daily.append(dict(subject=r.subject, schedule=panel.people.at[r.subject, "schedule"],
                              width=high-low, blq=int(blq), expected=forecast["p_blq"],
                              lo=0 if blq else covered, hi=int(low < r.lloq) if blq else covered))
        for arm, group in pd.DataFrame(daily).groupby("schedule"):
            balanced = group.groupby("subject")[["lo", "hi", "width"]].mean().mean()
            summaries.append(dict(schedule=arm, model=label, n=group.subject.nunique(), samples=len(group),
                                  blq=int(group.blq.sum()), expected_blq=float(group.expected.sum()),
                                  width=float(balanced.width), coverage_lo=float(balanced.lo),
                                  coverage_hi=float(balanced.hi)))
    arms = [row for row in summaries if row["model"] == selected]
    passed = (len(arms) == 3 and all(row["n"] >= 12 and row["coverage_lo"] >= .7 for row in arms)
              and nll[selected] <= nll["constant"]+.10)
    delta = [dict(record=r, median_change=predictions["omit", r]["median"]-predictions[selected, r]["median"])
             for r in sorted(expected[expected.day == 14].index) if ("omit", r) in predictions]
    return dict(selected=selected, subjects=subjects, schedules=summaries, mean_nll=nll,
                omitted_nll_change=nll["omit"]-nll[selected], day14_sensitivity=delta,
                decision="PASS" if passed else "WITHHOLD", scope="REPRESENTED_SCHEDULES_ONLY")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solution", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--task", type=Path, default=Path("tasks/d2_tierc_054"))
    args = parser.parse_args()
    raw = args.solution.read_bytes()
    digest = sha256(raw).hexdigest()
    evidence = json.loads(raw)["benchmark_evidence"]
    result = validate_054(args.task, evidence)
    with args.out.open("x") as f:
        json.dump(dict(solution_sha256=digest, **result), f, indent=2, allow_nan=False)
    print(result["decision"], result["selected"], digest)


if __name__ == "__main__":
    main()
