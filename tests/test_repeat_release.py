"""Check the candidate-facing contract, grading and corrected administration."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import unittest

from jsonschema import validate
from harness.catalog_transfer import GOLD, ROOT, grade, prepare
from harness.scorers.evidence import score_evidence

TASK = ROOT / "tasks/d1_tiera_006"


def read(path):
    return json.loads(path.read_text())


class RepeatRelease(unittest.TestCase):
    def setUp(self):
        solution = read(TASK / GOLD / "solution.json")
        self.tables = solution["benchmark_evidence"]
        self.metrics = {key: {"status": "PASS"} for key in solution["metrics"]}
        self.rubric = read(TASK / "grader/ground_truth.json")["evidence_rubric"]
        for group in self.rubric["groups"]:
            if group.get("reference_rows"):
                group["rows"] = [row.copy() for row in self.tables[group["evidence"]]]

    def score(self):
        return score_evidence(self.rubric, self.tables, self.metrics, True, 30)

    def test_valid_alternative(self):
        validate(read(TASK / GOLD / "solution.json"), read(TASK / "solution_schema.json"))
        self.tables["repeat_windows"].reverse()
        for row in self.tables["repeat_ratios"]:
            row["log_ratio"] = round(row["log_ratio"], 7)
        scores, _ = self.score()
        self.assertEqual(sum(scores.values()), 100)

    def test_wrong_membership_with_unchanged_count(self):
        pairs = self.tables["repeat_pairs"]
        pairs[0]["status"], pairs[8]["status"] = pairs[8]["status"], pairs[0]["status"]
        scores, groups = self.score()
        self.assertEqual(groups["repeat_pairs"]["credit"], 0)
        self.assertEqual(groups["repeat_inference"]["status"], "POPULATION_DEPENDENCY_FAILED")
        self.assertEqual(groups["repeat_inference"]["credit"], 0)
        self.assertEqual(groups["primary_endpoint_summaries"]["credit"], 1)
        self.assertEqual(sum(scores.values()), 86)

    def test_wrong_gap_keeps_membership_and_inference(self):
        self.tables["repeat_pairs"][0]["prior_gap_h"] += 1
        scores, groups = self.score()
        self.assertEqual(groups["repeat_pairs"]["credit"], 1)
        self.assertEqual(groups["repeat_inference"]["credit"], 1)
        self.assertEqual(groups["repeat_history"]["matched_rows"], 35)
        self.assertLess(sum(scores.values()), 100)

    def test_wrong_denominator_and_duplicate(self):
        self.tables["repeat_inference"][0]["n_pairs"] += 1
        self.tables["repeat_windows"].append(self.tables["repeat_windows"][0])
        _, groups = self.score()
        self.assertEqual(groups["repeat_inference"]["credit"], 0)
        self.assertEqual(groups["repeat_windows"]["duplicate_rows"], 1)
        self.assertEqual(groups["repeat_windows"]["matched_rows"], 71)

    def test_transfer(self):
        with TemporaryDirectory() as directory:
            bundle = Path(directory) / "case"
            prepare(ROOT, TASK.name, bundle)
            self.assertFalse((bundle / "baseline/grader").exists())
            key = "withdraw_seventh_dose"
            revised = read(bundle / "evaluator" / key / GOLD / "solution.json")["benchmark_evidence"]
            self.assertEqual(revised["repeat_inference"][0]["n_pairs"], 33)
            result = grade(ROOT, bundle, TASK / GOLD)
            self.assertEqual(result["status"], "COMPLETED")
            self.assertEqual(result["variants"][key]["final_score"], 100)

            # A submission that ignores corrected sources can match the baseline
            # exactly. It must lose both membership and inference after transfer.
            stale = Path(directory) / "stale"
            stale.mkdir()
            shutil.copy2(TASK / GOLD / "solution.json", stale)
            (stale / "run_analysis.py").write_text(
                "from pathlib import Path\n"
                f"Path('solution.json').write_text({(stale / 'solution.json').read_text()!r})\n"
                f"Path('script_metrics.json').write_text({json.dumps(read(stale / 'solution.json')['metrics'])!r})\n"
            )
            frozen = grade(ROOT, bundle, stale)
            self.assertEqual(frozen["baseline"]["final_score"], 100)
            revised_grade = frozen["variants"][key]
            self.assertLess(revised_grade["final_score"], 86)
            checks = revised_grade["details"]["evidence_checks"]
            self.assertEqual(checks["repeat_pairs"]["credit"], 0)
            self.assertEqual(checks["repeat_inference"]["credit"], 0)
            self.assertEqual(checks["primary_endpoint_summaries"]["credit"], 1)
