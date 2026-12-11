"""Export and grade standalone model-selection studies with frozen references."""

from __future__ import annotations

import argparse
from hashlib import sha256
from importlib import import_module
import json
import math
from pathlib import Path

from jsonschema import Draft202012Validator

from harness.pilot_replay import grade_tables
from harness.scorers.regulatory_grader import _read_json_object


STUDIES = {
    "IV_308": "iv",
    "IV_516": "iv",
    "PD_214": "pd",
    "PD_693": "pd",
}
SCHEMA = "solution.schema.json"


def _write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _hash(path):
    return sha256(path.read_bytes()).hexdigest()


def _public_hashes(public):
    hashes = {}
    for path in sorted(public.rglob("*")):
        if path.is_symlink():
            raise ValueError("Pilot inputs must be regular files and directories.")
        if path.is_file():
            if path.suffix not in {".csv", ".json", ".md"} or path.name == "solution.json":
                raise ValueError(f"Unexpected public input {path.name}.")
            hashes[path.relative_to(public).as_posix()] = _hash(path)
    if not {"prompt.md", SCHEMA} <= hashes.keys():
        raise ValueError("Pilot inputs must include prompt.md and the solution schema.")
    return hashes


def _object(properties):
    return {"type": "object", "properties": properties,
            "required": list(properties), "additionalProperties": False}


def _contract(family):
    fields = family.FIELDS
    groups = family.GROUPS
    if fields.keys() != groups.keys() or sum(points for _, points in groups.values()) != 100:
        raise ValueError("Every evidence table needs points and the total must be 100.")
    schema = {"$schema": "https://json-schema.org/draft/2020-12/schema",
              **_object({name: {"type": "array", "items": _object(columns)}
                         for name, columns in fields.items()})}
    Draft202012Validator.check_schema(schema)
    weights, contract = {}, {}
    overrides = getattr(family, "TOLERANCES", {})
    for name, (keys, points) in groups.items():
        if len(set(keys)) != len(keys) or not set(keys) <= fields[name].keys() or points <= 0:
            raise ValueError(f"Invalid evidence keys or weight for {name}.")
        values = set(fields[name]) - set(keys)
        per_table = overrides.get(name, {})
        weights[name] = points
        contract[name] = {
            "keys": keys,
            "relative_tolerance": {field: per_table.get("relative_tolerance", {}).get(field, .005)
                                   for field in sorted(values)},
            "absolute_tolerance": {field: per_table.get("absolute_tolerance", {}).get(field, 1e-5)
                                   for field in sorted(values)},
        }
    return schema, weights, contract


def prepare(case_id, destination):
    """Create an agent-visible export and a separately hashed evaluator bundle."""
    family = import_module(f"synthetic_factory.{STUDIES[case_id]}_selection_pilot")
    schema, points, contract = _contract(family)
    destination.mkdir(parents=True, exist_ok=False)
    public = destination / "public"
    family.export_case(public, case_id)
    _write(public / SCHEMA, schema)
    public_files = _public_hashes(public)

    expected = family.reference(public)
    Draft202012Validator(schema).validate(expected)
    for name, group in contract.items():
        keys = group["keys"]
        seen = {tuple(row[field] for field in keys) for row in expected[name]}
        if len(seen) != len(expected[name]):
            raise ValueError(f"Reference for {name} contains duplicate keys.")
    evaluator = destination / "evaluator"
    evaluator.mkdir()
    reference_file = evaluator / "reference.json"
    _write(reference_file, expected)
    evidence_files = {reference_file.name: _hash(reference_file)}
    if hasattr(family, "forecast_targets"):
        outcomes_file = evaluator / "forecast_outcomes.json"
        _write(outcomes_file, family.forecast_targets(case_id))
        evidence_files[outcomes_file.name] = _hash(outcomes_file)
    manifest = {
        "format": 1,
        "case_id": case_id,
        "public_files_sha256": public_files,
        "evaluator_files_sha256": evidence_files,
        "points": points,
        "contract": contract,
    }
    _write(evaluator / "manifest.json", manifest)
    return manifest


def _forecast_errors(replay, outcomes):
    observed = outcomes["observed"]
    table, key, field, scale = (outcomes[name] for name in ("table", "key", "prediction", "scale"))
    if scale not in ("log", "raw"):
        raise ValueError("Unknown forecast outcome scale.")
    predictions = {}
    for row in replay[table]:
        identity = row[key]
        predictions[identity] = None if identity in predictions else row[field]
    errors = []
    for identity, value in observed.items():
        prediction = predictions.get(identity)
        if prediction is None or (scale == "log" and prediction <= 0):
            continue
        error = math.log(value) - math.log(prediction) if scale == "log" else value - prediction
        if math.isfinite(error):
            errors.append(error)
    return {"scale": scale, "expected_n": len(observed), "evaluated_n": len(errors),
            "rmse_observed_minus_predicted": math.hypot(*errors) / math.sqrt(len(errors)) if errors else None}


def load_bundle(bundle):
    """Check the frozen contents and load the evidence contract."""
    public, evaluator = bundle / "public", bundle / "evaluator"
    manifest = _read_json_object(evaluator / "manifest.json")
    if manifest["format"] != 1 or _public_hashes(public) != manifest["public_files_sha256"]:
        raise ValueError("The case inputs differ from the evaluation manifest.")
    if any(_hash(evaluator / name) != digest for name, digest in manifest["evaluator_files_sha256"].items()):
        raise ValueError("The frozen evaluator files differ from the evaluation manifest.")
    expected = _read_json_object(evaluator / "reference.json")
    groups = [{"id": name, "evidence": name, "rows": expected[name], **group}
              for name, group in manifest["contract"].items()]
    schema = _read_json_object(public / SCHEMA)
    return manifest, schema, groups


def grade(bundle, submission):
    """Reject changed inputs or reference files before scoring a reviewed script."""
    public, evaluator = bundle / "public", bundle / "evaluator"
    manifest, schema, groups = load_bundle(bundle)
    report, replay = grade_tables(public, manifest["public_files_sha256"], submission, schema,
                                  groups, manifest["points"])
    result = {"case_id": manifest["case_id"], **report}
    if replay is not None and "forecast_outcomes.json" in manifest["evaluator_files_sha256"]:
        result["forecast_outcomes"] = _forecast_errors(
            replay, _read_json_object(evaluator / "forecast_outcomes.json")
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    export = actions.add_parser("prepare", help="Create a frozen case bundle")
    export.add_argument("case_id", choices=STUDIES)
    export.add_argument("--out", type=Path, required=True)
    check = actions.add_parser("grade", help="Score a reviewed analysis script")
    check.add_argument("bundle", type=Path)
    check.add_argument("--submission", type=Path, required=True)
    check.add_argument("--execute-script", action="store_true", required=True)
    args = parser.parse_args()
    try:
        result = (prepare(args.case_id, args.out) if args.action == "prepare"
                  else grade(args.bundle, args.submission))
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
