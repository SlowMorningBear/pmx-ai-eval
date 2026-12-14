"""Rescore archived public-only attempts and replay the same file on source edits."""
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from harness.model_transfers import MODELED_CHANGES, revise_model_sources
from harness.scorers.evidence import _score_rows
from synthetic_factory.release_substudy import evaluate_modeled_task

HERE = Path(__file__).resolve().parent


def score(task, solution):
    # Official grading reads JSON. Normalize NumPy scalars through that same boundary.
    expected = json.loads(json.dumps(evaluate_modeled_task(task)["benchmark_evidence"], allow_nan=False))
    groups = json.loads((task / "grader/ground_truth.json").read_text())["evidence_rubric"]["groups"]
    result = {}
    for group in groups:
        name = group["id"]
        if name.startswith("model_"):
            fraction, detail = _score_rows(dict(group, rows=expected[name]), solution.get(name))
            result[name] = dict(credit=fraction, matched=detail["matched_rows"], rows=detail["expected_rows"])
    assert len(result) == 6
    return result


def run():
    script = HERE / "solve.py"
    reports = {"program_sha256": sha256(script.read_bytes()).hexdigest(), "checks": {}}
    for code in ("082", "085"):
        task = Path("tasks") / f"d3_tierc_{code}"
        original = HERE / (code + ".json")
        reports["checks"][code] = score(task, json.loads(original.read_text()))
        for variant, change in MODELED_CHANGES[task.name].items():
            with TemporaryDirectory() as tmp:
                revised = Path(tmp) / task.name
                shutil.copytree(task, revised)
                revise_model_sources(revised, variant, change)
                # Only the public plan and ledgers are supplied to the unchanged attempt.
                public = Path(tmp) / "public"
                (public / "docs").mkdir(parents=True)
                shutil.copy2(revised / "docs/model_plan.json", public / "docs")
                shutil.copytree(revised / "data/model", public / "data/model")
                result = public / "submission.json"
                subprocess.run([sys.executable, str(script), str(public), str(result)],
                               check=True, cwd=public, timeout=180)
                reports["checks"][code + "-" + variant] = score(revised, json.loads(result.read_text()))
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    run()
