"""Fit or score the separate oral/IV PK evidence challenge."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from jsonschema import Draft202012Validator, ValidationError
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from harness.scorers.evidence import _score_rows, evidence_matches_replay
from harness.scorers.regulatory_grader import _read_json_object
from synthetic_factory.route_bridge_pilot import PARAMETERS, POINTS, ROW_KEYS


PUBLIC_FILES = (
    "administrations.csv", "samples.csv", "assay_release.csv",
    "prediction_design.csv", "solution.schema.json", "prompt.md",
)


def _log_shape(absorption, elimination, dose, time, oral):
    slow, fast = sorted((absorption, elimination))
    gap = fast - slow
    result = np.log(dose) - elimination * time
    result[oral] = (
        np.log(dose[oral]) + np.log(absorption) - slow * time[oral] - np.log(gap)
        + np.log(-np.expm1(-gap * time[oral]))
    )
    return result


def _profile(order, log_rates, dose, time, oral, observed):
    slow, gap = np.exp(log_rates)
    absorption, elimination = (slow + gap, slow) if order == 0 else (slow, slow + gap)
    shape = _log_shape(absorption, elimination, dose, time, oral)
    offsets = observed - shape
    log_inverse_volume = offsets[~oral].mean()
    log_f = offsets[oral].mean() - log_inverse_volume
    if log_f > 0:
        # At the physical boundary, both routes share the same fitted intercept.
        log_inverse_volume = offsets.mean()
        log_f = 0.
    residual = offsets - log_inverse_volume - log_f * oral
    volume = math.exp(-log_inverse_volume)
    return residual, (absorption, elimination, volume, elimination * volume, math.exp(log_f))


def _witnesses(rows):
    dose = rows.dose_mg.to_numpy()
    time = rows.elapsed_h.to_numpy()
    oral = rows.route.eq("PO").to_numpy()
    observed = np.log(rows.concentration_mg_l.to_numpy())
    results = []
    for order in (0, 1):
        def residual(rates):
            return _profile(order, rates, dose, time, oral, observed)[0]

        fits = [
            least_squares(residual, np.log([slow, gap]), bounds=(np.log(1e-7), np.log(100.)),
                          ftol=1e-13, xtol=1e-13, gtol=1e-13)
            for slow, gap in ((.03, .12), (.14, .7), (.4, 2.), (1.5, 5.))
        ]
        fit = min((fit for fit in fits if fit.success), key=lambda result: result.cost)
        results.append((fit.cost, _profile(order, fit.x, dose, time, oral, observed)[1]))
    best = min(cost for cost, _ in results)
    witnesses = []
    for cost, parameters in sorted(results, key=lambda result: result[1][1]):
        if cost <= best + 1e-10:
            witnesses.append({name: float(value) for name, value in zip(PARAMETERS, parameters)})
    return witnesses


def _predict(rows, witness):
    return np.exp(_log_shape(
        witness["absorption_h_inv"], witness["elimination_h_inv"],
        rows.dose_mg.to_numpy(), rows.elapsed_h.to_numpy(), rows.route.eq("PO").to_numpy(),
    )) * np.where(rows.route.eq("PO"), witness["bioavailability"], 1.) / witness["volume_l"]


def _identified(values):
    return float(values[0]) if all(math.isclose(values[0], value, rel_tol=2e-7, abs_tol=1e-10)
                                   for value in values[1:]) else None


def reference(public):
    samples = pd.read_csv(public / "samples.csv")
    visits = pd.read_csv(public / "administrations.csv")
    releases = pd.read_csv(public / "assay_release.csv")
    queries = pd.read_csv(public / "prediction_design.csv")
    study = samples.merge(visits, on="visit_id", validate="many_to_one").merge(
        releases, on="sample_id", validate="one_to_one"
    )
    study["disposition"] = np.select(
        [study.admin_status.ne("CONFIRMED"), study.assay_release.ne("FINAL")],
        ["no_confirmed_administration", "unreleased_assay"], default="fit",
    )
    study["elapsed_h"] = (
        pd.to_datetime(study.collection_utc, utc=True) - pd.to_datetime(study.actual_dose_utc, utc=True)
    ).dt.total_seconds() / 3600.
    study["concentration_mg_l"] = study.concentration * study.unit.map({"mg/L": 1., "ng/mL": .001})
    source = study[["sample_id", "disposition", "elapsed_h", "concentration_mg_l"]].astype(object)
    source.loc[source.disposition.ne("fit"), ["elapsed_h", "concentration_mg_l"]] = None
    output = {name: [] for name in ROW_KEYS}
    output["source_rows"] = source.to_dict("records")
    for cohort, rows in study.loc[study.disposition.eq("fit")].groupby("cohort"):
        witnesses = _witnesses(rows)
        output["witnesses"].extend(
            {"cohort": cohort, "witness": i, **witness} for i, witness in enumerate(witnesses, 1)
        )
        output["estimates"].append({
            "cohort": cohort, **{name: _identified([w[name] for w in witnesses]) for name in PARAMETERS},
            "apparent_clearance_l_h": _identified([w["clearance_l_h"] / w["bioavailability"] for w in witnesses]),
        })
        prediction = _predict(rows, witnesses[0])
        signed_log_residual = np.log(rows.concentration_mg_l.to_numpy() / prediction)
        output["residuals"].extend(
            {"sample_id": sample_id, "prediction_mg_l": float(value), "residual_ln": float(error)}
            for sample_id, value, error in zip(rows.sample_id, prediction, signed_log_residual)
        )
        design = queries.loc[queries.cohort.eq(cohort)]
        query_predictions = [_predict(design, witness) for witness in witnesses]
        for query_id, values in zip(design.query_id, zip(*query_predictions)):
            output["predictions"].append({"query_id": query_id, "concentration_mg_l": _identified(values)})
            output["witness_predictions"].extend(
                {"query_id": query_id, "witness": i, "concentration_mg_l": float(value)}
                for i, value in enumerate(values, 1)
            )
    return output


def _groups(expected):
    for name, keys in ROW_KEYS.items():
        fields = set(expected[name][0]) - set(keys)
        yield {
            "id": name, "evidence": name, "keys": keys, "rows": expected[name],
            "relative_tolerance": dict.fromkeys(fields, 0. if name == "source_rows" else .005),
            "absolute_tolerance": dict.fromkeys(fields, 1e-8 if name == "source_rows" else 2e-5),
        }


def _replay(public, script):
    with TemporaryDirectory(prefix="pmx-route-bridge-") as directory:
        replay = Path(directory)
        for filename in PUBLIC_FILES:
            shutil.copy2(public / filename, replay / filename)
        shutil.copy2(script, replay / "analysis.py")
        process = subprocess.run([sys.executable, "analysis.py"], cwd=replay, capture_output=True,
                                 text=True, errors="replace", timeout=120, check=False)
        if process.returncode:
            raise ValueError(f"Replay exited with {process.returncode}: {process.stderr[-1000:]}")
        solution = replay / "solution.json"
        if solution.is_symlink():
            raise ValueError("Replay must write the solution file directly.")
        return _read_json_object(solution)


def grade(public, submission):
    """Score a reviewed submission. Replay uses a fresh directory on the evaluator host."""
    schema = Draft202012Validator(_read_json_object(public / "solution.schema.json"))
    expected = reference(public)
    schema.validate(expected)
    groups = list(_groups(expected))
    stage = "submission"
    try:
        saved = _read_json_object(submission / "solution.json")
        schema.validate(saved)
        stage = "replay"
        replay = _replay(public, submission / "analysis.py")
        schema.validate(replay)
        if not evidence_matches_replay({"groups": groups}, saved, replay):
            raise ValueError("The submitted tables and fresh replay disagree.")
    except (OSError, ValueError, ValidationError, subprocess.TimeoutExpired) as error:
        return {"score": None, "replay_status": stage + "_failed", "error": getattr(error, "message", str(error))}

    detail = {}
    for group in groups:
        name = group["id"]
        fraction, diagnostic = _score_rows(group, replay[name])
        detail[name] = {"points": fraction * POINTS[name], "available": POINTS[name], **diagnostic}
    return {"score": round(sum(group["points"] for group in detail.values()), 4),
            "replay_status": "completed", "groups": detail}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path, help="Original public case directory")
    parser.add_argument("--submission", type=Path, help="Case with the agent's analysis.py and solution.json")
    parser.add_argument("--execute-script", action="store_true", help="Replay reviewed submission on the evaluator")
    args = parser.parse_args()
    if bool(args.submission) != args.execute_script:
        parser.error("Use --submission and --execute-script together to grade a reviewed script.")
    result = grade(args.public, args.submission) if args.submission else reference(args.public)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
