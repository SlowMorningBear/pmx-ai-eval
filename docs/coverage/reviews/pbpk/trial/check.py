"""Retrospective audit of two blind public-only submissions with the final PBPK scorer."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from harness.catalog_transfer import ROOT, grade, prepare

HERE=Path(__file__).resolve().parent


def summary(report):
    result=dict(task_id=report["task_id"], status=report["status"], script_sha256=report.get("script_sha256"),
                baseline_sha256=report["baseline_sha256"], qualification=report["pbpk_qualification"])
    for name, row in {"baseline":report["baseline"], **report["variants"]}.items():
        detail=row["details"]
        result[name]=dict(score=row["final_score"], gates=row["hard_gates_triggered"],
                          failures=row["failure_classes"], replay=detail.get("replay_status"),
                          groups={k:dict(status=v["status"], credit=v["credit"], mismatches=v.get("field_mismatch_counts",{}))
                                  for k,v in detail.get("evidence_checks",{}).items()})
    return result


if __name__=="__main__":
    result = {}
    for case in ("179","180"):
        with TemporaryDirectory() as tmp:
            bundle = Path(tmp)/"transfer"
            prepare(ROOT,"d7_tierc_"+case,bundle)
            result[case]=summary(grade(ROOT,bundle,HERE/case))
    print(json.dumps(result,indent=2))
