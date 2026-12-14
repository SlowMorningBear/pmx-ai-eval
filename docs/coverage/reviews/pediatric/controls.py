"""Run only the trusted historical pipeline and predeclared pediatric controls."""
from pathlib import Path
import json
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, GOLD, prepare, grade
from synthetic_factory.pediatric_release import PED_CASES, PED_REVIEW


def program(task, mode):
    original = (task/GOLD/"run_analysis.py").read_text()
    if mode == "point_only":
        assert original.count("left <= low and high <= right") == 1
        return original.replace("left <= low and high <= right","left <= ratio <= right")
    if mode == "assume_release":
        assert original.count('study=="NEW" and valid') == 1
        return original.replace('study=="NEW" and valid','study=="NEW"').replace(
            'people,groups["ADULT"][0],valid,cfg', 'people,groups["ADULT"][0],True,cfg')
    if mode == "independent":
        # Keep historical analyses and swap in only the independent supplement.
        start = original.index("def _ped_data(")
        main = original.index('if __name__ == "__main__"', start)
        blind = (PED_REVIEW/"blind/solve.py").read_text().split("if __name__")[0]
        return original[:start]+blind+"\ndef pediatric_evidence(root, plan):\n    return solve(root)\n\n"+original[main:]
    raise ValueError(mode)


def runs(case, bundle):
    task = ROOT/"tasks"/case
    results = {}
    for mode in ("independent","point_only","assume_release"):
        with TemporaryDirectory() as tmp:
            sub = Path(tmp)
            (sub/"run_analysis.py").write_text(program(task,mode))
            (sub/"solution.json").write_bytes((task/GOLD/"solution.json").read_bytes())
            result = grade(ROOT,bundle,sub)
        out = dict(qualification=result["pediatric_qualification"],sha256=result["script_sha256"])
        for state,r in {"baseline":result["baseline"],**result["variants"]}.items():
            assert not r["hard_gates_triggered"], (case,mode,state,r["details"].get("error"))
            assert r["details"]["replay_status"] == "completed"
            failed = [k for k,item in r["details"]["evidence_checks"].items() if item["status"]!="PASS"]
            assert all(k.startswith("ped_") for k in failed)
            expected = ((mode=="point_only" and state=="narrower_margin") or
                        (mode=="assume_release" and state in ("withdraw_adult_source","mismatch_assay")))
            assert bool(failed)==expected, (case,mode,state,failed)
            out[state] = dict(score=r["final_score"], failed=failed)
        assert result["pediatric_qualification"]["passed"] == (mode=="independent")
        results[mode] = out
        print(case,mode,"verified",flush=True)
    return results


if __name__ == "__main__":
    import sys
    root = Path(sys.argv[1])
    results = {}
    for case in PED_CASES:
        prepare(ROOT,case,root/case)
        results[case] = runs(case, root/case)
        (PED_REVIEW/"controls.json").write_text(json.dumps(results,indent=2)+"\n")
