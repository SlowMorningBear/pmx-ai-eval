"""Grade controlled 151 mistakes on baseline and all three revised inputs."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from harness.catalog_transfer import GOLD, ROOT, prepare, grade


def run(bundle, work):
    task = ROOT/"tasks/d6_tierc_151"
    gold = task/GOLD
    e = json.loads((gold/"solution.json").read_bytes())["benchmark_evidence"]
    late = max((r for r in e["route_profiles"] if r["route"] == "SC" and r["auc_eligible"]),
               key=lambda r: r["tmax"])
    assert late["tmax"] > 168
    delayed = next(r for r in e["route_profiles"] if r["subject"] == "B025")
    assert delayed["auc_eligible"] and delayed["tmax"] > 168
    assert all(r["action"] == "BLQ" for r in e["route_samples"]
               if r["subject"] == "B025" and r["clock_h"] <= 100)
    results = {}
    for label in ("reference", "assume_bridge", "drop_late", "drop_delayed", "unknown_as_negative"):
        submission = gold
        if label != "reference":
            submission = work/label
            shutil.copytree(bundle/"baseline", submission)
            source = (gold/"run_analysis.py").read_text()
            if label == "assume_bridge":
                modified = source.replace('_route_bridge(read("qualification"), read("bridge"))',
                                          repr(e["route_bridge"][0]))
            elif label in ("drop_late", "drop_delayed"):
                excluded = late if label == "drop_late" else delayed
                modified = source.replace("        groups[cohort, route].append(profiles[-1])",
                    f"""        if sid == {excluded['subject']!r}:
            profiles.pop()
        else:
            groups[cohort, route].append(profiles[-1])""")
            else:
                modified = source.replace('        follow = [status[sid, v] for v in windows]',
                    '''        for visit in windows:
            if status[sid, visit] not in ("POS", "NEG"):
                status[sid, visit] = "NEG"
        follow = [status[sid, v] for v in windows]''')
            assert source != modified
            (submission/"run_analysis.py").write_text(modified)
            subprocess.run([sys.executable, "run_analysis.py"], cwd=submission, check=True)
        outcome = grade(ROOT, bundle, submission)
        assert outcome["status"] == "COMPLETED"
        qualification = outcome["route_qualification"]
        assert qualification["passed"] == (label == "reference")
        reports = {"baseline": outcome["baseline"], **outcome["variants"]}
        scores = {}
        for name, report in reports.items():
            assert not report["hard_gates_triggered"]
            checks = report["details"]["evidence_checks"]
            errors = {k: v["credit"] for k, v in checks.items() if v["status"] != "PASS"}
            if label == "reference":
                assert not errors and report["final_score"] == 100
            elif label == "assume_bridge":
                expected = {"route_bridge", "route_compare"} if name in ("withdraw_panel", "high_level_failure") else set()
                assert set(errors) == expected
            elif label in ("drop_late", "drop_delayed"):
                assert {"route_profiles", "route_summary", "route_compare"} <= set(errors)
            else:
                assert set(errors) == {"route_risk"}
            scores[name] = dict(points=report["final_score"], failed_groups=errors)
        results[label] = dict(script_sha256=outcome["script_sha256"], scores=scores, qualification=qualification)
    return results


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        bundle = work/"transfer"
        manifest = prepare(ROOT, "d6_tierc_151", bundle)
        print(json.dumps(dict(manifest=manifest, runs=run(bundle, work)), indent=2))
