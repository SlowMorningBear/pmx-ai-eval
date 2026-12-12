"""Assess independent solutions and plausible scientific errors for 088."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from harness.catalog_transfer import GOLD, ROOT, prepare
from harness.scorers.evidence import score_evidence


TASK = ROOT/"tasks/d3_tierc_088"
BLIND = ROOT/"docs/coverage/reviews/088/blind/independent.json"


def score(task, changes):
    solution = json.loads((task/GOLD/"solution.json").read_text())
    rubric = json.loads((task/"grader/ground_truth.json").read_text())["evidence_rubric"]
    evidence = solution["benchmark_evidence"]
    for group in rubric["groups"]:
        if group.get("reference_rows"):
            group["rows"] = evidence[group["evidence"]]
    metrics = {key: {"status": "PASS"} for key in solution["metrics"]}
    scores, details = score_evidence(rubric, {**evidence, **changes}, metrics, True, 30)
    return sum(scores.values()), details


class LandmarkRelease(unittest.TestCase):
    def test_independent_alternatives_on_three_sources(self):
        with TemporaryDirectory() as temp:
            bundle = Path(temp)/"changed"
            prepare(ROOT, TASK.name, bundle)
            for variant, evidence in json.loads(BLIND.read_text()).items():
                task = TASK if variant == "baseline" else bundle/"evaluator"/variant
                for group in evidence.values():
                    group.reverse()
                points, checks = score(task, evidence)
                self.assertAlmostEqual(points, 100, msg=str(checks))

    def test_false_negatives_only_gate_the_corresponding_fit(self):
        for endpoint, other in (("response", "safety"), ("safety", "response")):
            records = json.loads(BLIND.read_text())["baseline"]["landmark_"+endpoint]
            for record in records:
                if record["outcome"] is None and record["status"] == "ELIGIBLE":
                    record["outcome"] = 0
            points, checks = score(TASK, {"landmark_"+endpoint: records})
            self.assertLess(points, 89)
            self.assertEqual(checks["landmark_"+endpoint+"_model"]["credit"], 0)
            self.assertEqual(checks["landmark_"+other+"_model"]["credit"], 1)
            self.assertEqual(checks["prespecified_metrics"]["credit"], 1)

    def test_event_id_is_a_separate_trace_check(self):
        records = json.loads(BLIND.read_text())["baseline"]["landmark_safety"]
        records[2]["first_event_id"] = "typo"
        points, checks = score(TASK, {"landmark_safety": records})
        self.assertLess(points, 100)
        self.assertEqual(checks["landmark_event_trace"]["matched_rows"], 219)
        self.assertEqual(checks["landmark_safety_model"]["credit"], 1)
