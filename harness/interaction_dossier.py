"""Freeze and grade the open-method clinical interaction dossier."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from jsonschema import Draft202012Validator

from harness.model_selection_pilot import SCHEMA, _hash, _object, _public_hashes, _write
from harness.pilot_replay import verified_submission
from harness.scorers.evidence import _score_rows
from harness.scorers.regulatory_grader import _read_json_object
from synthetic_factory import interaction_dossier as study


VERSION = "open-interaction.1"
POINTS = {"samples": 15, "bridges": 10, "support": 15, "contrasts": 20,
          "forecasts": 30, "witnesses": 10}
SCORING_PROMPT = """
## Evaluation

The grader checks source decisions, estimability, effect estimates and
uncertainty, predictions, and any required alternative explanations.
It replays the submitted script against the original inputs. Forecasts
are scored on unseen observations with a weighted interval score in log
concentration units. It rewards accurate medians and calibrated 90% intervals,
with penalties for missing forecasts. Effect interval credit uses a broad
width band around a paired reference analysis to allow different estimation
methods. Parameter names and fitting methods carry no scoring weight.
"""
INTERVAL_FIELDS = {"contrasts": ("ratio", "lower90", "upper90"),
                   "forecasts": ("median", "lower90", "upper90")}
ID = {"contrasts": "contrast_id", "forecasts": "query_id"}


def _schema():
    return {"$schema": "https://json-schema.org/draft/2020-12/schema",
            **_object({name: {"type": "array", "items": _object(fields)}
                       for name, fields in study.FIELDS.items()})}


def _groups(expected):
    for name, rows in expected.items():
        values = study.FIELDS[name].keys() - set(study.KEYS[name])
        yield {
            "id": name, "evidence": name, "keys": study.KEYS[name], "rows": rows,
            "relative_tolerance": dict.fromkeys(values, 1e-4),
            "absolute_tolerance": dict.fromkeys(values, 1e-6),
        }


def _unique_by(rows, key):
    """Duplicate IDs never supply usable evidence."""
    indexed = {}
    for row in rows:
        value = row[key]
        indexed[value] = None if value in indexed else row
    return indexed


def _interval(row, field):
    if row is None or row["status"] != "SUPPORTED":
        return None
    center, lower, upper = (row[name] for name in INTERVAL_FIELDS[field])
    if center is not None and lower is not None and upper is not None and 0 < lower <= center <= upper and lower < upper:
        return tuple(math.log(value) for value in (center, lower, upper))
    return None


def _support_rows(rows, field):
    return [
        {ID[field]: row[ID[field]], "status": row["status"], "valid_values": (
            _interval(row, field) is not None if row["status"] == "SUPPORTED"
            else all(row[name] is None for name in INTERVAL_FIELDS[field])
        )} for row in rows
    ]


def _band(loss, full_at, zero_at):
    return min(1., max(0., (zero_at - loss) / (zero_at - full_at)))


def _contrast_credit(actual, reference, truth):
    actual_log = _interval(actual, "contrasts")
    if actual_log is None:
        return 0., {"valid_interval": False}
    center, lower, upper = actual_log
    _, ref_low, ref_high = _interval(reference, "contrasts")
    width_multiple = (upper - lower) / (ref_high - ref_low)
    log_truth = math.log(truth)
    log_error = abs(center - log_truth)
    point = _band(log_error, .06, .20)
    # These are broad plausibility bands for confidence intervals. Calibration
    # of observation-level uncertainty is measured with held-back outcomes.
    near_truth = lower - .03 <= log_truth <= upper + .03
    interval = float(near_truth and .5 <= width_multiple <= 2.5)
    return .65 * point + .35 * interval, {
        "valid_interval": True, "absolute_log_error": log_error,
        "interval_width_multiple": width_multiple, "covers_truth_with_margin": near_truth,
    }


def _wis(observation, interval):
    center, lower, upper = interval
    interval_score = upper - lower + 20. * max(0., lower - observation, observation - upper)
    return (.5 * abs(observation - center) + .05 * interval_score) / .55


def _forecast_credit(actual, reference, truth):
    losses, reference_losses = {}, []
    evaluated = missing = covered = 0
    for name, response in truth.items():
        best = _wis(math.log(response), _interval(reference[name], "forecasts"))
        reference_losses.append(best)
        interval = _interval(actual.get(name), "forecasts")
        if interval is None:
            losses[name] = None
            missing += 1
            continue
        observation = math.log(response)
        losses[name] = _wis(observation, interval)
        evaluated += 1
        covered += int(interval[1] <= observation <= interval[2])
    baseline = sum(reference_losses) / len(reference_losses)
    full_at = max(1.15 * baseline, baseline + .01)
    zero_at = max(3. * baseline, baseline + .25)
    weighted_score = sum(zero_at if loss is None else loss for loss in losses.values()) / len(losses)
    return _band(weighted_score, full_at, zero_at), {
        "expected_n": len(losses), "evaluated_n": evaluated, "missing_n": missing, "covered_n": covered,
        "mean_log_wis_with_missing_penalty": weighted_score,
        "reference_log_wis": baseline, "full_credit_max_log_wis": full_at,
        "per_query_log_wis": losses,
    }


def _witness_credit(actual, expected, contrasts):
    required = {(row["stratum"], row["scenario"]) for row in expected}
    scores = {}
    for stratum in sorted({stratum for stratum, _ in required}):
        accepted = sorted((row for row in actual if row["stratum"] == stratum),
                          key=lambda row: row["scenario"])
        deployed = contrasts.get(f"{stratum}_DEPLOYED")
        deployed_log = _interval(deployed, "contrasts")
        target = sorted(scenario for group, scenario in required if group == stratum)
        valid = [row["scenario"] for row in accepted] == target and deployed_log is not None
        if valid:
            low, high = (row["clinical_ratio"] for row in accepted)
            valid = low <= 1.23 and high >= 1.27 and all(
                .5 <= row["method_multiplier"] <= 2 and row["clinical_ratio"] > 0
                and abs(math.log(row["method_multiplier"]) + math.log(row["clinical_ratio"])
                        - deployed_log[0]) <= math.log(1.02)
                for row in accepted
            )
        scores[stratum] = valid
    other = sum((row["stratum"], row["scenario"]) not in required for row in actual)
    fraction = sum(scores.values()) / (len(scores) + other) if scores or other else 1.
    return fraction, {"compatible_scenarios_by_stratum": scores, "extra_rows": other}


def score_solution(submission, evidence):
    """Score decisions and predictions without comparing fitted model parameters."""
    expected = evidence["expected"]
    detail = {}
    for group in _groups(expected):
        name = group["id"]
        if name in ("samples", "bridges"):
            fraction, report = _score_rows(group, submission[name])
            detail[name] = {"points": fraction * POINTS[name], **report}
    scope = {}
    for field in INTERVAL_FIELDS:
        group = {"id": field, "keys": [ID[field]], "rows": _support_rows(expected[field], field)}
        fraction, report = _score_rows(group, _support_rows(submission[field], field))
        scope[field] = {"credit": fraction, **report}
    detail["support"] = {"points": POINTS["support"] * sum(row["credit"] for row in scope.values()) / 2,
                         "tables": scope}
    contrasts = _unique_by(submission["contrasts"], ID["contrasts"])
    reference = _unique_by(expected["contrasts"], ID["contrasts"])
    effects = {name: _contrast_credit(contrasts.get(name), reference[name], value)
               for name, value in evidence["ratio_truth"].items()}
    detail["contrasts"] = {"points": POINTS["contrasts"] * sum(score for score, _ in effects.values()) / len(effects),
                           "effects": {name: {"credit": score, **report}
                                       for name, (score, report) in effects.items()}}
    fraction, report = _forecast_credit(_unique_by(submission["forecasts"], ID["forecasts"]),
                                        _unique_by(expected["forecasts"], ID["forecasts"]),
                                        evidence["forecast_truth"])
    detail["forecasts"] = {"points": POINTS["forecasts"] * fraction, **report}
    fraction, report = _witness_credit(submission["witnesses"], expected["witnesses"], contrasts)
    detail["witnesses"] = {"points": POINTS["witnesses"] * fraction, **report}
    return {"score": round(sum(row["points"] for row in detail.values()), 4), "groups": detail}


def export_public(case_id, public):
    study.export_case(public, case_id)
    schema = _schema()
    Draft202012Validator.check_schema(schema)
    _write(public / SCHEMA, schema)
    prompt = public / "prompt.md"
    with prompt.open("a", encoding="utf-8") as stream:
        stream.write(SCORING_PROMPT)


def prepare(case_id, bundle):
    bundle.mkdir(parents=True, exist_ok=False)
    public, evaluator = bundle / "public", bundle / "evaluator"
    export_public(case_id, public)
    evidence = study.evaluate_reference(public, case_id)
    Draft202012Validator(_schema()).validate(evidence["expected"])
    for field, truth in (("contrasts", "ratio_truth"), ("forecasts", "forecast_truth")):
        ids = {row[ID[field]] for row in evidence["expected"][field] if _interval(row, field) is not None}
        if not ids or ids != evidence[truth].keys():
            raise ValueError(f"Expected {field} and evaluator truth disagree on supported IDs.")
    test = score_solution(evidence["expected"], evidence)
    if test["score"] != 100:
        raise ValueError(f"Reference violates the scoring contract: {test}")
    evaluator.mkdir()
    _write(evaluator / "reference.json", evidence)
    manifest = {"format": VERSION, "case_id": case_id,
                "public_files_sha256": _public_hashes(public),
                "reference_sha256": _hash(evaluator / "reference.json")}
    _write(evaluator / "manifest.json", manifest)
    return manifest


def load_bundle(bundle):
    public, evaluator = bundle / "public", bundle / "evaluator"
    manifest = _read_json_object(evaluator / "manifest.json")
    if manifest["format"] != VERSION or manifest["public_files_sha256"] != _public_hashes(public):
        raise ValueError("The case inputs differ from the interaction dossier manifest.")
    if _hash(evaluator / "reference.json") != manifest["reference_sha256"]:
        raise ValueError("The interaction dossier reference has changed.")
    evidence = _read_json_object(evaluator / "reference.json")
    return manifest, _read_json_object(public / SCHEMA), evidence


def grade(bundle, submission):
    manifest, schema, evidence = load_bundle(bundle)
    public = bundle / "public"
    failure, replay = verified_submission(public, manifest["public_files_sha256"], submission,
                                          schema, list(_groups(evidence["expected"])))
    if failure is not None:
        return {"case_id": manifest["case_id"], **failure}
    return {"case_id": manifest["case_id"], "replay_status": "completed", **score_solution(replay, evidence)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="command", required=True)
    export = actions.add_parser("prepare", help="Freeze public and evaluator files")
    export.add_argument("case_id", choices=("RX_402", "RX_715"))
    export.add_argument("--out", type=Path, required=True)
    evaluation = actions.add_parser("grade", help="Replay and grade a reviewed script")
    evaluation.add_argument("bundle", type=Path)
    evaluation.add_argument("--submission", type=Path, required=True)
    evaluation.add_argument("--execute-script", action="store_true", required=True)
    args = parser.parse_args()
    try:
        report = prepare(args.case_id, args.out) if args.command == "prepare" else grade(args.bundle, args.submission)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
