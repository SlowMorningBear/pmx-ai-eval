"""Execute only the trusted reference and local test mutations. Run as a module."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, GOLD, grade, prepare


def controls(folder):
    task = "d7_tierc_174"
    gold = ROOT/"tasks"/task/GOLD
    bundle = folder/"transfer"
    receipt = {"manifest": prepare(ROOT, task, bundle)}
    for label in ("correct", "leak", "fixed"):
        path = gold
        if label != "correct":
            path = folder/label
            shutil.copytree(bundle/"baseline", path)
            source = (gold/"run_analysis.py").read_text()
            if label == "leak":
                script = source.replace('_diag_fit(objective, model == "split")',
                    '_diag_fit(test if panel == "B" and model == "split" else objective, model == "split")')
            else:
                tables = json.loads((gold/"solution.json").read_bytes())["benchmark_evidence"]
                fixed = {k: v for k, v in tables.items() if k.startswith("diag_")}
                script = source.replace("evidence.update(diagnostic_evidence(workspace))",
                                        "evidence.update("+repr(fixed)+")")
            assert script != source
            (path/"run_analysis.py").write_text(script)
            subprocess.run([sys.executable, "run_analysis.py"], cwd=path, check=True)
        result = grade(ROOT, bundle, path)
        assert result["status"] == "COMPLETED"
        check = result["diagnostic_qualification"]
        assert check["passed"] == (label == "correct")
        scores = {name: item["final_score"] for name, item in
                  {"baseline": result["baseline"], **result["variants"]}.items()}
        receipt[label] = dict(scores=scores, qualification=check, script_sha256=result["script_sha256"])
    return receipt


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        print(json.dumps(controls(Path(directory)), indent=2))
