"""Controlled validation changes for 054. Reuse frozen calibration estimates."""
from copy import deepcopy
import json
import shutil

import pandas as pd

from harness.rp054_validation import validate_054
from synthetic_factory.rp054 import rp_sources, rp_forecasts


def revise_054(task, target, variant, original):
    shutil.copytree(task/"grader/validation", target/"grader/validation")
    updated = deepcopy(original)
    evidence = updated["benchmark_evidence"]
    data, _ = rp_sources(task)
    people, _, s = data
    sid = people[(people.partition == "validation") & (people.schedule == "standard") &
                 (people.intensity == "rich")].index[0]
    keys = set(s[(s.subject == sid) & (s.day == 14)].index)
    if variant == "validation_assay":
        path = target/"grader/validation/assays.csv"
        rows = pd.read_csv(path, float_precision="round_trip")
        index = rows[(rows.record.isin(keys)) & (rows.blq == 0)].sort_values("record").index[0]
        rows.at[index, "ng_ml"] *= 1.5
        key = rows.at[index, "record"]
        rows.to_csv(path, index=False)
    elif variant == "validation_dose":
        path = target/"data/repeat_pk/administrations.csv"
        rows = pd.read_csv(path, float_precision="round_trip")
        index = rows[(rows.subject == sid) & (rows.day == 14)].index.item()
        key = rows.at[index, "record"]
        if rows.at[index, "status"] != "OBSERVED" or rows.at[index, "amount_mg"] != 100:
            raise ValueError("Invalid dose control")
        rows.at[index, "amount_mg"] = 65
        rows.to_csv(path, index=False)
        revised, trace = rp_sources(target)
        evidence.update(trace)
        # Compare the same quadrature runtime on the two public histories.
        fit, choice = evidence["rp_fit"], evidence["rp_choice"][0]
        before = rp_forecasts(data, fit, choice)
        after = rp_forecasts(revised, fit, choice)
        changed = {(r["record"], r["model"]) for r, q in zip(before, after, strict=True) if r != q}
        if changed != {(k, model) for k in keys for model in ("constant", "input", "clearance", "omit")}:
            raise ValueError("Forecast isolation failed")
        evidence["rp_forecast"] = json.loads(json.dumps(after, allow_nan=False))
    else:
        raise ValueError(variant)
    return updated, dict(subject=sid, record=key, changed_forecasts=0 if variant == "validation_assay" else len(changed))


def confirm_054(task, target, original, updated, edit):
    a, b = [validate_054(folder, result["benchmark_evidence"])
            for folder, result in ((task, original), (target, updated))]
    changes = [(x["subject"], x["model"]) for x, y in zip(a["subjects"], b["subjects"], strict=True) if x != y]
    if len(changes) != 4 or any(s != edit["subject"] for s, m in changes):
        raise ValueError("Incorrect scope of validation score changes")
    edit.update(changed_scores=len(changes), revised_decision=b["decision"])
