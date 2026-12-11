"""Replay and grade keyed evidence in a reviewed standalone pilot submission."""

from __future__ import annotations

from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from jsonschema import Draft202012Validator, ValidationError

from harness.scorers.evidence import _score_rows, evidence_matches_replay
from harness.scorers.regulatory_grader import _read_json_object


def replay_analysis(public, files, script):
    with TemporaryDirectory(prefix="pmx-pilot-replay-") as directory:
        workspace = Path(directory)
        for filename in files:
            target = workspace / filename
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(public / filename, target)
        shutil.copy2(script, workspace / "analysis.py")
        process = subprocess.run([sys.executable, "analysis.py"], cwd=workspace, capture_output=True,
                                 text=True, errors="replace", timeout=120, check=False)
        if process.returncode:
            raise ValueError(f"Replay exited with {process.returncode}: {process.stderr[-1000:]}")
        solution = workspace / "solution.json"
        if solution.is_symlink():
            raise ValueError("Replay must write the solution file directly.")
        return _read_json_object(solution)


def verified_submission(public, input_files, submission, schema, groups):
    """Return the replayed output or a delivery or replay failure report."""
    validator = Draft202012Validator(schema)
    expected = {group["evidence"]: group["rows"] for group in groups}
    validator.validate(expected)
    stage = "submission"
    try:
        saved = _read_json_object(submission / "solution.json")
        validator.validate(saved)
        stage = "replay"
        replay = replay_analysis(public, input_files, submission / "analysis.py")
        validator.validate(replay)
        if not evidence_matches_replay({"groups": groups}, saved, replay):
            raise ValueError("The submitted tables and fresh replay disagree.")
    except (OSError, ValueError, ValidationError, subprocess.TimeoutExpired) as error:
        return {"score": None, "replay_status": stage + "_failed", "error": getattr(error, "message", str(error))}, None
    return None, replay


def grade_tables(public, input_files, submission, schema, groups, points):
    """Use only the specified case inputs and the submitted script during replay."""
    failure, replay = verified_submission(public, input_files, submission, schema, groups)
    if failure is not None:
        return failure, None

    return score_tables(replay, groups, points), replay


def score_tables(replay, groups, points):
    detail = {}
    for group in groups:
        name = group["id"]
        fraction, diagnostic = _score_rows(group, replay[group["evidence"]])
        detail[name] = {"points": fraction * points[name], "available": points[name], **diagnostic}
    return {
        "score": round(sum(group["points"] for group in detail.values()), 4),
        "replay_status": "completed",
        "groups": detail,
    }
