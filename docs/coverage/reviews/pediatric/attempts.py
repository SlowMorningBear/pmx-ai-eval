"""Replay only the reviewed, archived pediatric attempts, never arbitrary submissions."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from jsonschema import Draft202012Validator

from harness.catalog_transfer import ROOT, GOLD, prepare
from harness.scorers.evidence import _score_rows
from harness.scorers.regulatory_grader import copy_public_inputs
from synthetic_factory.pediatric_release import PED_CASES, PED_REVIEW, pediatric_sections


def check(task, script):
    with TemporaryDirectory() as folder:
        out = Path(folder)
        copy_public_inputs(task, out)
        (out/"analysis.py").write_bytes(script)
        run = subprocess.run([sys.executable, "-I", "analysis.py"], cwd=out,
                             timeout=120, capture_output=True, text=True)
        if run.returncode:
            return dict(passed=False, error=run.stderr.strip().splitlines()[-1])
        answers = json.loads((out/"review.json").read_bytes())
    tables = pediatric_sections('iv_model' in json.loads((task/'docs/pediatric.json').read_bytes()))
    schema = json.loads((task/"solution_schema.json").read_bytes())["properties"]["benchmark_evidence"]
    schema["properties"] = {k: schema["properties"][k] for k in tables}
    schema["required"] = list(schema["properties"])
    valid = Draft202012Validator(schema).is_valid(answers)
    groups = json.loads((task/"grader/ground_truth.json").read_bytes())["evidence_rubric"]["groups"]
    gold = json.loads((task/GOLD/"solution.json").read_bytes())["benchmark_evidence"]
    table = {}
    for group in groups:
        key = group.get("evidence")
        if key in tables:
            group["rows"] = gold[key]
            fraction, details = _score_rows(group, answers.get(key))
            table[key] = dict(fraction=fraction, matches=details.get("matched_rows", 0), total=len(gold[key]),
                              mismatches=details.get("field_mismatch_counts", {}))
    assert set(table) == set(tables)
    return dict(passed=valid and all(v["fraction"] == 1 for v in table.values()), schema=valid, tables=table)


if __name__ == "__main__":
    import sys
    results = {}
    for case in PED_CASES:
        script = (PED_REVIEW/"attempts"/(case+".py")).read_bytes()
        with TemporaryDirectory() as folder:
            target = Path(folder)/"bundle"
            if len(sys.argv)>1:
                target = Path(sys.argv[1])/case
                manifest = json.loads((target/"transfer_manifest.json").read_text())
            else:
                manifest = prepare(ROOT,case,target)
            result = dict(sha256=sha256(script).hexdigest(), baseline=check(ROOT/"tasks"/case, script))
            for name in manifest["variants"]:
                result[name] = check(target/"evaluator"/name, script)
            results[case] = result
            print(case, {k: v["passed"] for k, v in result.items() if isinstance(v, dict)}, flush=True)
            (PED_REVIEW/"attempts.json").write_text(json.dumps(results, indent=2)+"\n")
