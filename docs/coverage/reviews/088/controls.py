"""Replay known correct and constant analyses under both dated source revisions."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from harness.catalog_transfer import GOLD, ROOT, grade, prepare


def check():
    task = "d3_tierc_088"
    source = ROOT / "tasks" / task / GOLD
    with TemporaryDirectory() as directory:
        root = Path(directory)
        fixed = root / "fixed"
        fixed.mkdir()
        submitted = (source / "solution.json").read_text()
        (fixed / "solution.json").write_text(submitted)
        metrics = json.dumps(json.loads(submitted)["metrics"])
        (fixed / "run_analysis.py").write_text(
            "from pathlib import Path\n"
            f"Path('solution.json').write_text({submitted!r})\n"
            f"Path('script_metrics.json').write_text({metrics!r})\n"
        )
        bundle = root / "transfer"
        prepare(ROOT, task, bundle)
        output = {}
        for label, code in (("reference", source), ("fixed", fixed)):
            results = grade(ROOT, bundle, code)
            assert results["status"] == "COMPLETED" and results["baseline"]["final_score"] == 100
            output[label] = {"baseline": 100}
            for change, report in results["variants"].items():
                assert not report["hard_gates_triggered"]
                evidence = report["details"]["evidence_checks"]
                assert evidence["prespecified_metrics"]["credit"] == 1
                assert evidence["landmark_response_model"]["credit"] == 1
                if label == "reference":
                    assert report["final_score"] == 100
                elif change == "shift_reduction":
                    assert evidence["landmark_history"]["matched_rows"] == 219
                    assert evidence["landmark_safety_model"]["credit"] == 1
                else:
                    assert evidence["landmark_safety_model"]["credit"] == 0
                    assert evidence["landmark_safety"]["credit"] == 0
                output[label][change] = dict(score=report["final_score"],
                    affected_groups={k: v["credit"] for k, v in evidence.items() if v["credit"] < 1})
        return output


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
