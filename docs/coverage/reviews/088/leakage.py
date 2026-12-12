"""A runnable negative control that leaks later exposure into landmark models."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from harness.catalog_transfer import GOLD, ROOT
from harness.scorers.regulatory_grader import copy_public_inputs, grade_workspace


def check():
    task = ROOT / "tasks/d3_tierc_088"
    source = (task / GOLD / "run_analysis.py").read_text()
    before = "auc = math.fsum(aucs) if len(aucs) == 14 else None"
    # Preserve eligibility and the day-14 anchor but replace the predictor by
    # exposure accumulated over every observed day of treatment.
    assert source.count(before) == 1
    source = source.replace(before, before + """
        if auc is not None:
            auc = math.fsum(float(r["auc"]) for r in course.values() if r["auc"])""")
    with TemporaryDirectory() as tmp:
        candidate = Path(tmp)
        copy_public_inputs(task, candidate)
        (candidate / "run_analysis.py").write_text(source)
        subprocess.run([sys.executable, "run_analysis.py"], cwd=candidate, check=True)
        report = grade_workspace(task, candidate, execute_script=True, rubric_version=3)
        checks = report["details"]["evidence_checks"]
        assert not report["hard_gates_triggered"]
        assert all(checks["landmark_"+name]["credit"] == 1 for name in ["response", "safety"])
        assert all(checks["landmark_"+name+"_model"]["credit"] == 0 for name in ["response", "safety"])
        return dict(score=report["final_score"], affected_groups={
            key: value["credit"] for key, value in checks.items() if value["credit"] < 1})


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
