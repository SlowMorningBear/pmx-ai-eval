"""Replay only the archived, reviewed submissions on their corresponding checkout."""
from pathlib import Path
import json
import sys
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, prepare, grade
from synthetic_factory.pediatric_release import PED_CASES, PED_REVIEW


def reduced(report):
    d = report["details"]
    groups = d.get("evidence_checks", {})
    out = dict(score=report["final_score"], hard_gates=report["hard_gates_triggered"],
               replay=d.get("replay_status"), dimensions=report["dimension_scores"],
               failures=report["failure_classes"], groups={k:v["credit"] for k,v in groups.items()})
    if d.get("error"):
        out["error"] = str(d["error"])[:300]
    return out


def run(case, target):
    report = grade(ROOT, target, PED_REVIEW/"full"/case)
    return dict(status=report["status"], baseline_sha256=report["baseline_sha256"],
                script_sha256=report.get("script_sha256"), qualification=report["pediatric_qualification"],
                baseline=reduced(report["baseline"]),
                revisions={k:reduced(r) for k,r in report["variants"].items()})


if __name__ == "__main__":
    results = {}
    for case in PED_CASES:
        with TemporaryDirectory() as folder:
            if len(sys.argv)>1:
                bundle = Path(sys.argv[1])/case
            else:
                bundle = Path(folder)/case
                prepare(ROOT,case,bundle)
            r = results[case] = run(case,bundle)
            print(case, r["status"], r["baseline"]["score"],r["qualification"],flush=True)
            (PED_REVIEW/"full.json").write_text(json.dumps(results,indent=2)+"\n")
