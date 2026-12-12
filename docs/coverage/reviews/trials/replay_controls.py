"""End-to-end corrected-source controls using only repository-owned scripts."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from harness.catalog_transfer import ROOT, prepare, grade, GOLD


def check(task):
    source = ROOT / "tasks" / task / GOLD
    with TemporaryDirectory() as directory:
        root = Path(directory)
        stale = root / "fixed"
        stale.mkdir()
        submission = (source / "solution.json").read_text()
        (stale / "solution.json").write_text(submission)
        metrics = json.dumps(json.loads(submission)["metrics"])
        (stale / "run_analysis.py").write_text(
            "from pathlib import Path\n"
            f"Path('solution.json').write_text({submission!r})\n"
            f"Path('script_metrics.json').write_text({metrics!r})\n"
        )
        bundle = root / "transfer"
        prepare(ROOT, task, bundle)
        output = {}
        for label, code in (("reference", source), ("fixed", stale)):
            results = grade(ROOT, bundle, code)
            assert results["status"] == "COMPLETED"
            assert results["baseline"]["final_score"] == 100
            output[label] = {"baseline": 100}
            for change, report in results["variants"].items():
                assert not report["hard_gates_triggered"]
                evidence = report["details"]["evidence_checks"]
                assert evidence["prespecified_metrics"]["credit"] == 1
                if label == "fixed":
                    assert all(evidence[k]["credit"] == 0 for k in
                               ("trial_support", "trial_selection", "trial_rates"))
                else:
                    assert report["final_score"] == 100
                output[label][change] = report["final_score"]
        return output


if __name__ == "__main__":
    print(json.dumps({task: check(task) for task in ("d8_tierc_199", "d8_tierc_200")}, indent=2))
