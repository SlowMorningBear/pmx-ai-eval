"""Trusted examples only. Grade each fixed script on baseline and revised public inputs."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, GOLD, prepare, grade
from synthetic_factory.source_release import REVIEW, SOURCE_CASES


def script(task, mode):
    base = (task/GOLD/"run_analysis.py").read_text()
    blind = (REVIEW/"blind/solve.py").read_text().split("if __name__")[0]
    # Keep all pre-existing work untouched. Replace only the source computations.
    start = base.index("def source_evidence(")
    end = base.index('if __name__ == "__main__"', start)
    if mode == "freeze":
        history = (task/"data/source/history.csv").read_text()
        blind = blind.replace("for e in read(plan['history']):",
                              f"for e in csv.DictReader({history!r}.splitlines()):")
    elif mode == "discard_rise":
        blind = blind.replace("if status=='CONFIRMED' or sensitive:",
                              "if status in ('CONFIRMED','OPEN') or sensitive:")
    elif mode == "future":
        blind = blind.replace("if utc(e['effective_utc'])<=utc(cfg['through']):", "if True:")
    elif mode != "independent":
        raise ValueError(mode)
    replacement = blind+'\n\ndef source_evidence(workspace,plan):\n    return solve(workspace)\n\n'
    return base[:start]+replacement+base[end:]


def run(folder, case, mode):
    task = ROOT/"tasks"/case
    sub = folder/(case+"-"+mode)
    sub.mkdir()
    (sub/"run_analysis.py").write_text(script(task, mode))
    solution = json.loads((task/GOLD/"solution.json").read_text())
    # Hand in the same baseline source results the modified script produces.
    namespace = {}
    exec(script(task, mode).split('if __name__ == "__main__"')[0], namespace)
    solution["benchmark_evidence"].update(namespace["solve"](task))
    (sub/"solution.json").write_text(json.dumps(solution, allow_nan=False))
    result = grade(ROOT, folder/case, sub)
    record = {"qualification": result["source_qualification"], "sha256": result["script_sha256"]}
    for name, receipt in {"baseline": result["baseline"], **result["variants"]}.items():
        assert not receipt["hard_gates_triggered"], (name, receipt["details"].get("error"))
        assert receipt["details"]["replay_status"] == "completed"
        failed = [k for k, v in receipt["details"]["evidence_checks"].items() if v["status"] != "PASS"]
        assert all(k.startswith("source_") for k in failed)
        clean = mode == "independent" or (mode == "freeze" and name not in (
            "advance_retraction", "withdraw_retraction")) or (mode == "future" and name in (
            "advance_retraction", "withdraw_retraction"))
        assert (not failed) == clean, (name, failed)
        record[name] = dict(score=receipt["final_score"], failed=failed)
    assert record["qualification"]["passed"] == (mode == "independent")
    return record


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        results = {}
        for case in SOURCE_CASES:
            prepare(ROOT, case, folder/case)
            results[case] = {}
            for mode in ("independent", "freeze", "discard_rise", "future"):
                results[case][mode] = run(folder, case, mode)
                print(case, mode, "ok", flush=True)
                (REVIEW/"controls.json").write_text(json.dumps(results, indent=2)+"\n")
