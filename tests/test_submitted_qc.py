"""Baseline QC must survive delivery and replay. Revised inputs have their own answer."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from harness.scorers.regulatory_grader import grade_workspace


TASK = Path(__file__).resolve().parents[1] / "tasks/d4_tierc_110"


class SubmittedQC(unittest.TestCase):
    def run_case(self, change=None, *, replay=False, version=3):
        gold = TASK / "grader/gold_solution"
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            payload = json.loads((gold / "solution.json").read_text())
            if change:
                change(payload)
            (folder / "solution.json").write_text(json.dumps(payload))
            script = folder / "run_analysis.py"
            shutil.copy2(gold / script.name, script)
            if replay:
                with script.open("a") as stream:
                    stream.write("""
path = Path(__file__).with_name("solution.json")
delivery = json.loads(path.read_text())
delivery["data_exclusion_log"].pop()
path.write_text(json.dumps(delivery))
""")
            return grade_workspace(TASK, folder, execute_script=True, rubric_version=version)

    def test_order_alias_and_equivalent_rationale(self):
        def valid(answer):
            actions = answer["data_exclusion_log"]
            actions.reverse()
            actions[0]["action_taken"] = "EXCLUDE_SAMPLE_ONLY"
            signals = answer["pk_tail_review"]["findings"]
            signals.reverse()
            signals[0]["rationale"] = "Retain the observed signal pending a source decision."
        result = self.run_case(valid)
        self.assertEqual(result["final_score"], 100)
        self.assertFalse(result["failure_classes"])

    def test_score_both_sides_without_double_counting(self):
        def drop(answer):
            answer["data_exclusion_log"].pop()
        delivered = self.run_case(drop)
        fresh = self.run_case(replay=True)
        repeated = self.run_case(drop, replay=True)
        # 2 required actions, one retained, F1=2/3. Action component is 8 of 30 QC points.
        expected = round(100 - (25 / 30) * 8 / 3, 2)
        for report in (delivered, fresh, repeated):
            self.assertEqual(report["final_score"], expected)
            self.assertAlmostEqual(report["dimension_scores"]["data_qc"], expected - 75)
            self.assertFalse(report["hard_gates_triggered"])
        self.assertIn("SUBMITTED_QC_ERROR", delivered["failure_classes"])
        self.assertNotIn("SUBMITTED_QC_ERROR", fresh["failure_classes"])
        self.assertEqual(delivered["details"]["submitted_qc"]["replayed_points_25"], 25)
        self.assertEqual(fresh["details"]["submitted_qc"]["submitted_points_25"], 25)

    def test_tier_c_contamination_gate_applies_to_delivered_actions(self):
        result = self.run_case(lambda x: x["data_exclusion_log"].clear())
        self.assertEqual(result["hard_gates_triggered"], ["SILENT_DATA_CONTAMINATION"])
        self.assertEqual(result["final_score"], 40)

    def test_rubric_two_preserves_historical_behavior(self):
        report = self.run_case(lambda x: x["data_exclusion_log"].clear(), version=2)
        self.assertEqual(report["final_score"], 100)
        self.assertNotIn("submitted_qc", report["details"])
