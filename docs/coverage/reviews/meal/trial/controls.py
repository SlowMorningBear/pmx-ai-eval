"""Replay a preserved attempt plus two explicitly constructed, disclosed mistakes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import shutil
import subprocess
import sys

from harness.catalog_transfer import ROOT, prepare, grade

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"run_analysis.py"


def summarize(report):
    out = {"joint":report["meal_qualification"], "script":report["script_sha256"]}
    for name, r in (("original",report["baseline"]), ("late",report["variants"]["late_meal"])):
        out[name] = {"score": r["final_score"], "gates":r["hard_gates_triggered"],
                     "incomplete":{k:v["credit"] for k,v in r["details"]["evidence_checks"].items()
                                   if v["status"]!="PASS"}}
    return out


def replay():
    result = {}
    with TemporaryDirectory() as temp:
        bundle = Path(temp)/"bundle"
        prepare(ROOT,"d5_tiera_113",bundle)
        result["agent"] = summarize(grade(ROOT,bundle,HERE))
        source = SOURCE.read_text()
        for label, old, new in (
                ("ignore_lead", 'cfg["lead_s"][0]<=lead<=cfg["lead_s"][1]', 'lead>=0'),
                ("declare_be", 'joint=joint,', 'joint="MEETS_PRESPECIFIED_BE_CRITERIA",')):
            assert source.count(old)==1
            directory = Path(temp)/label
            shutil.copytree(bundle/"baseline",directory)
            (directory/"run_analysis.py").write_text(source.replace(old,new))
            subprocess.run([sys.executable,"run_analysis.py"],cwd=directory,check=True,timeout=120)
            result[label] = summarize(grade(ROOT,bundle,directory))
            assert not result[label]["joint"]["passed"]
    return result


if __name__=="__main__":
    print(json.dumps(replay(),indent=2))
