"""Independent longitudinal reference checks and estimability controls."""

import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from synthetic_factory.landmark_sources import write_landmark
from synthetic_factory.landmark_controls import revise_landmark
from synthetic_factory.landmark import fit_landmark, landmark_evidence


ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"tasks/d3_tierc_088"
REVIEW = ROOT/"docs/coverage/reviews/088"


class LandmarkTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.task = Path(temp.name)
        (self.task/"data").mkdir()
        (self.task/"docs").mkdir()
        for filename in ["assignment.csv", "administration.csv"]:
            shutil.copy2(CASE/"data"/filename, self.task/"data"/filename)
        write_landmark(self.task)

    def test_all_sealed_tables_and_variants(self):
        blind = json.loads((REVIEW/"blind/independent.json").read_text())
        for name, expected in blind.items():
            write_landmark(self.task)
            if name != "baseline":
                revise_landmark(self.task, name)
            result = landmark_evidence(self.task)
            self.assertEqual(result.keys(), expected.keys())
            for group, rows in expected.items():
                self.assertEqual(len(rows), len(result[group]))
                for x, y in zip(result[group], rows):
                    self.assertEqual(x.keys(), y.keys())
                    for key, value in y.items():
                        if isinstance(value, float):
                            self.assertAlmostEqual(x[key], value, delta=1e-8)
                        else:
                            self.assertEqual(x[key], value)

    def test_corrections_followup_and_hold(self):
        evidence = landmark_evidence(self.task)
        response, safety = evidence["landmark_response"], evidence["landmark_safety"]
        for group in (response, safety):
            self.assertEqual(group[3]["status"], "ELIGIBLE")
            self.assertIsNone(group[3]["outcome"])
        h = evidence["landmark_history"]
        self.assertEqual(h[5]["first_modified_day"], 7)
        self.assertEqual(h[6]["first_modified_day"], 9)
        self.assertEqual(h[6]["actual_mg_14"], h[6]["assigned_mg"]*13.5)
        self.assertEqual(safety[2]["first_event_day"], 15)
        self.assertEqual(safety[2]["outcome"], 1)
        revise_landmark(self.task, "prior_event")
        changed = landmark_evidence(self.task)
        self.assertEqual(changed["landmark_safety"][2]["status"], "PRIOR_EVENT")
        self.assertIsNone(changed["landmark_safety"][2]["outcome"])
        self.assertEqual(changed["landmark_response_model"], evidence["landmark_response_model"])
        self.assertEqual(changed["landmark_history"], h)

    def test_no_post_landmark_leakage(self):
        evidence = landmark_evidence(self.task)
        revise_landmark(self.task, "shift_reduction")
        altered = landmark_evidence(self.task)
        original, revised = evidence.pop("landmark_history"), altered.pop("landmark_history")
        self.assertEqual(evidence, altered)
        self.assertEqual(original[1:], revised[1:])
        self.assertEqual(revised[0]["first_modified_day"], 22)
        self.assertEqual(original[0]["auc14"], revised[0]["auc14"])
        self.assertNotEqual(original[0]["actual_mg_total"], revised[0]["actual_mg_total"])

    def test_nonestimability(self):
        rows = [(x, 50+i, int(x>0)) for i in range(6) for x in [-1, 1]]
        for inputs, status in [(rows[:6], "INSUFFICIENT"), (rows, "SEPARATED"),
                               (rows+[(0, 50, 0), (0, 50, 1)], "SEPARATED"),
                               ([(x, 50, y) for x, _, y in rows], "RANK_DEFICIENT")]:
            result = fit_landmark("SAFETY", inputs)
            self.assertEqual(result["status"], status)
            for field in ("intercept", "beta", "severity_beta", "se", "odds_ratio", "lower", "upper"):
                self.assertIsNone(result[field])
