"""Evaluate an existing analysis against a frozen, changed set of public inputs."""

from __future__ import annotations

import argparse
from importlib import import_module
import json
import math
from pathlib import Path
from shutil import copytree
import subprocess

from jsonschema import Draft202012Validator, ValidationError

from harness import interaction_dossier, model_selection_pilot
from harness.model_selection_pilot import _hash, _public_hashes, _write
from harness.pilot_replay import replay_analysis, score_tables
from harness.scorers.evidence import evidence_matches_replay
from harness.scorers.regulatory_grader import _read_json_object
from synthetic_factory import pilot_transfers, interaction_dossier as interaction_study


_LOG_RATIO_TOLERANCE = .03
_MIN_LOG_WIDTH_INCREASE = .001


def _scope(rows, key, state):
    return {row[key]: row[state] for row in rows}


def _stable_effects(before, after, skip=()):
    prior = {row["contrast_id"]: row for row in before["contrasts"]}
    revised = {row["contrast_id"]: row for row in after["contrasts"]}
    if len(revised) != len(after["contrasts"]) or prior.keys() != revised.keys():
        return False
    for name, old in prior.items():
        if name in skip:
            continue
        original = interaction_dossier._interval(old, "contrasts")
        current = interaction_dossier._interval(revised[name], "contrasts")
        if original is None or current is None or abs(original[0] - current[0]) > _LOG_RATIO_TOLERANCE:
            return False
    return True


def _g1_width(result):
    row, = [row for row in result["contrasts"] if row["contrast_id"] == "G1_REFERENCE"]
    interval = interaction_dossier._interval(row, "contrasts")
    return None if interval is None else interval[2] - interval[1]


def _dossier_checks(name, before, after, grade):
    groups = grade["groups"]
    checks = {
        "source_decisions": math.isclose(groups["samples"]["points"], interaction_dossier.POINTS["samples"])
                            and math.isclose(groups["bridges"]["points"], interaction_dossier.POINTS["bridges"]),
        "supported_contrasts_and_predictions": math.isclose(groups["support"]["points"],
                                                          interaction_dossier.POINTS["support"]),
        "forecast_accuracy_and_interval_score": math.isclose(groups["forecasts"]["points"],
                                                           interaction_dossier.POINTS["forecasts"]),
        "compatible_explanations": math.isclose(groups["witnesses"]["points"],
                                               interaction_dossier.POINTS["witnesses"]),
    }
    diagnostics = {}
    if name == "bridge_uncertainty":
        try:
            prior_width, new_width = _g1_width(before), _g1_width(after)
        except ValueError:
            prior_width, new_width = None, None
        checks["stable_effect_estimates"] = _stable_effects(before, after)
        checks["g1_interval_widens"] = bool(
            prior_width is not None and new_width is not None
            and new_width - prior_width >= _MIN_LOG_WIDTH_INCREASE
        )
        diagnostics["g1_log_interval_width"] = {"before": prior_width, "after": new_width}
    else:
        affected = ("G2_REFERENCE",) if name == "bridge_revoked" else ("G2_REFERENCE", "G2_DEPLOYED")
        checks["stable_unaffected_effect_estimates"] = _stable_effects(before, after, skip=affected)
    return checks, diagnostics


def _model_checks(before, after, groups, report):
    forecast = report["groups"]["forecasts"]
    fitted = [group for group in groups if group["evidence"] != "forecasts"]
    return {
        "supported_forecasts_and_values": forecast["status"] == "PASS",
        "stable_fits_diagnostics_and_source_decisions": evidence_matches_replay(
            {"groups": fitted}, before, after
        ),
    }, {}


def _assert_reference_change(name, before, after):
    if name == "bridge_uncertainty":
        if not _stable_effects(before, after) or _g1_width(after) - _g1_width(before) < _MIN_LOG_WIDTH_INCREASE:
            raise ValueError("The uncertainty transfer must widen the G1 interval and preserve point estimates.")
    elif name == "bridge_revoked":
        scope = _scope(after["contrasts"], "contrast_id", "status")
        former = _scope(before["forecasts"], "query_id", "status")
        current = _scope(after["forecasts"], "query_id", "status")
        lost = sum(former[key] == "SUPPORTED" and value == "UNIDENTIFIED" for key, value in current.items())
        if scope.get("G2_REFERENCE") != "UNIDENTIFIED" or lost != 10:
            raise ValueError("Revocation must withdraw G2 reference inference in ten prediction queries.")
    elif name == "incomplete_crossover":
        old = _scope(before["contrasts"], "contrast_id", "status")
        if (old != _scope(after["contrasts"], "contrast_id", "status")
                or before["samples"] == after["samples"]
                or before["contrasts"] == after["contrasts"]):
            raise ValueError("The incomplete crossover must change the audit and fitted contrasts while preserving scope.")
    else:
        if not all(before[key] == after[key] for key in before if key != "forecasts"):
            raise ValueError("The prognosis transfer must preserve training and validation.")
        if before["forecasts"] == after["forecasts"]:
            raise ValueError("The prognosis transfer must change at least one forecast.")


def prepare(name, destination):
    case_id = pilot_transfers.TRANSFERS[name]
    destination.mkdir(parents=True, exist_ok=False)
    baseline, variant = destination / "baseline", destination / "variant"
    public, evaluator = variant / "public", variant / "evaluator"
    dossier = case_id in interaction_study.CASES
    pilot = interaction_dossier if dossier else model_selection_pilot
    manifest = pilot.prepare(case_id, baseline)
    copytree(baseline / "public", public)
    pilot_transfers.apply_transfer(name, public)
    before = _read_json_object(baseline / "evaluator/reference.json")
    if dossier:
        answer = interaction_study.evaluate_reference(public, case_id)
        original_solution, new_solution = before["expected"], answer["expected"]
    else:
        family = import_module(f"synthetic_factory.{model_selection_pilot.STUDIES[case_id]}_selection_pilot")
        answer = family.reference(public)
        original_solution, new_solution = before, answer
    schema = _read_json_object(public / model_selection_pilot.SCHEMA)
    Draft202012Validator(schema).validate(new_solution)
    _assert_reference_change(name, original_solution, new_solution)

    evaluator.mkdir()
    reference = evaluator / "reference.json"
    _write(reference, answer)
    varied_manifest = {**manifest, "public_files_sha256": _public_hashes(public)}
    if dossier:
        varied_manifest["reference_sha256"] = _hash(reference)
    else:
        varied_manifest["evaluator_files_sha256"] = {"reference.json": _hash(reference)}
    _write(evaluator / "manifest.json", varied_manifest)
    result = {
        "format": 1,
        "transfer": name,
        "case_id": case_id,
        "manifests_sha256": {directory.name: _hash(directory / "evaluator/manifest.json")
                             for directory in (baseline, variant)},
    }
    _write(destination / "transfer_manifest.json", result)
    return result


def grade(bundle, submission):
    manifest = _read_json_object(bundle / "transfer_manifest.json")
    name = manifest["transfer"]
    if manifest["format"] != 1 or manifest["case_id"] != pilot_transfers.TRANSFERS[name]:
        raise ValueError("Unrecognized transfer manifest.")
    for label in ("baseline", "variant"):
        if _hash(bundle / label / "evaluator/manifest.json") != manifest["manifests_sha256"][label]:
            raise ValueError(f"The {label} evaluator manifest has changed.")
    dossier = manifest["case_id"] in interaction_study.CASES
    pilot = interaction_dossier if dossier else model_selection_pilot
    original = pilot.grade(bundle / "baseline", submission)
    result = {"case_id": manifest["case_id"], "transfer": name,
              "baseline_score": original["score"], "baseline_replay_status": original["replay_status"]}
    if original["replay_status"] != "completed":
        return {**result, "status": "baseline_failed", "error": original["error"]}

    variant = bundle / "variant"
    varied, schema, evidence = pilot.load_bundle(variant)
    try:
        replay = replay_analysis(variant / "public", varied["public_files_sha256"], submission / "analysis.py")
        Draft202012Validator(schema).validate(replay)
    except (OSError, ValueError, ValidationError, subprocess.TimeoutExpired) as error:
        return {**result, "status": "transfer_failed", "error": getattr(error, "message", str(error))}
    saved = _read_json_object(submission / "solution.json")
    if dossier:
        scientific = interaction_dossier.score_solution(replay, evidence)
        checks, diagnostics = _dossier_checks(name, saved, replay, scientific)
    else:
        scientific = score_tables(replay, evidence, varied["points"])
        checks, diagnostics = _model_checks(saved, replay, evidence, scientific)
    return {**result, "status": "completed", "passed_all_checks": all(checks.values()),
            "checks": checks, "diagnostics": diagnostics, "transferred": scientific}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("prepare", help="Freeze baseline and revised evaluator bundles")
    build.add_argument("transfer", choices=pilot_transfers.TRANSFERS)
    build.add_argument("--out", type=Path, required=True)
    run = commands.add_parser("grade", help="Replay a reviewed submission on both inputs")
    run.add_argument("bundle", type=Path)
    run.add_argument("--submission", type=Path, required=True)
    run.add_argument("--execute-script", action="store_true", required=True)
    args = parser.parse_args()
    try:
        report = (prepare(args.transfer, args.out) if args.command == "prepare"
                  else grade(args.bundle, args.submission))
    except (KeyError, OSError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
