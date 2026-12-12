"""Exercise the committed correct script and two deliberately wrong implementations."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, GOLD, grade, prepare


def run(bundle, work):
    task = ROOT/"tasks/d2_tierc_054"
    gold = task/GOLD
    output = {}
    for label in ("reference", "fixed", "reset"):
        submission = gold
        if label != "reference":
            submission = work/label
            shutil.copytree(bundle/"baseline", submission)
            source = (gold/"run_analysis.py").read_text()
            if label == "fixed":
                baseline = json.loads((gold/"solution.json").read_bytes())["benchmark_evidence"]
                fixed = {k: v for k, v in baseline.items() if k.startswith("rp_")}
                modified = source.replace("evidence.update(rp_evidence(workspace))",
                                          "evidence.update("+repr(fixed)+")")
            else:
                # Remove the carried amounts in forecasts only. Keep adaptation and fit fixed.
                modified = source.replace("means = panel.log_curve(fit", "panel.reset = True\n    means = panel.log_curve(fit")
                modified = modified.replace("            if len(ids):", """            if getattr(self, 'reset', False):
                gut = central = np.zeros_like(self.v)
            if len(ids):""")
            assert modified != source
            (submission/"run_analysis.py").write_text(modified)
            subprocess.run([sys.executable, "run_analysis.py"], cwd=submission, check=True)
        result = grade(ROOT, bundle, submission)
        assert result["status"] == "COMPLETED"
        reports = {"baseline": result["baseline"], **result["variants"]}
        rows = {}
        for variant, report in reports.items():
            assert not report["hard_gates_triggered"]
            groups = report["details"]["evidence_checks"]
            failed = {k: v["credit"] for k, v in groups.items() if v["status"] != "PASS"}
            expected = ({"rp_forecast"} if label == "reset" else
                        {"rp_doses", "rp_forecast"} if label == "fixed" and variant == "validation_dose"
                        else set())
            assert set(failed) == expected, (label, variant, failed)
            rows[variant] = dict(points=report["final_score"], failed_groups=failed)
        output[label] = dict(script_sha256=result["script_sha256"], scores=rows)
    return output


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        bundle = work/"transfer"
        manifest = prepare(ROOT, "d2_tierc_054", bundle)
        print(json.dumps(dict(manifest=manifest, runs=run(bundle, work)), indent=2))
