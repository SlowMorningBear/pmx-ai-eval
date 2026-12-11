"""Regression checks for evidence-based scoring and replay consistency."""

import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from harness.scorers.evidence import score_evidence, evidence_matches_replay
from harness.scorers.regulatory_grader import grade_reference_workspace, grade_workspace


ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "tasks/d7_tierc_176"
PASS = {"status": "PASS"}
FAIL = {"status": "FAIL"}


class EvidenceRubricTest(unittest.TestCase):
    def setUp(self):
        self.population = [{"id": "S1"}, {"id": "S2"}]
        self.rubric = {"version": 3, "groups": [
            {"id": "set", "dimension": "analysis_population", "weight": 1,
             "evidence": "population", "keys": ["id"], "rows": self.population, "exact": True},
            {"id": "fit", "dimension": "calculation", "weight": 1, "metrics": ["fit"]},
            {"id": "predictions", "dimension": "calculation", "weight": 1,
             "metrics": ["prediction"], "depends_on": "set"},
            {"id": "limits", "dimension": "diagnostics", "weight": 1, "metrics": ["limits"]},
        ]}

    def test_population_failure_cannot_raise_other_dimensions(self):
        checks = {"fit": PASS, "prediction": FAIL, "limits": PASS}
        valid, _ = score_evidence(self.rubric, {"population": self.population}, checks, True, 30)
        wrong, groups = score_evidence(self.rubric, {"population": self.population[:1]}, checks, True, 30)
        self.assertEqual(valid["calculation"], 12.5)
        self.assertEqual(wrong["calculation"], 12.5)
        self.assertEqual(wrong["analysis_population"], 0)
        self.assertEqual(groups["predictions"]["status"], "POPULATION_DEPENDENCY_FAILED")

    def test_partial_evidence_replays_and_keeps_independent_credit(self):
        task = ROOT / "tasks/d1_classic_001"
        gold = task / "grader/gold_solution"
        partial = json.loads((gold / "solution.json").read_text(encoding="utf-8"))
        partial["benchmark_evidence"].pop("window_exposure_diagnostic")
        with TemporaryDirectory() as directory:
            workspace = Path(directory)
            (workspace / "solution.json").write_text(json.dumps(partial), encoding="utf-8")
            program = (gold / "run_analysis.py").read_text(encoding="utf-8")
            program += (
                "\nartifact = Path('solution.json')\n"
                "submission = json.loads(artifact.read_text())\n"
                "del submission['benchmark_evidence']['window_exposure_diagnostic']\n"
                "artifact.write_text(json.dumps(submission))\n"
            )
            (workspace / "run_analysis.py").write_text(program, encoding="utf-8")
            report = grade_workspace(task, workspace, execute_script=True, rubric_version=3)
            self.assertEqual(report["hard_gates_triggered"], [])
            self.assertEqual(report["details"]["replay_status"], "completed")
            self.assertEqual(report["details"]["evidence_checks"]["window_exposure_diagnostic"]["status"], "MISSING")
            self.assertEqual(report["final_score"], 85.)

    def test_duplicate_and_invalid_rows_are_detected(self):
        checks = {"fit": PASS, "prediction": PASS, "limits": PASS}
        supplied = {"population": self.population + [{"id": "S1"}, {"id": True}, []]}
        scores, groups = score_evidence(self.rubric, supplied, checks, True, 30)
        self.assertEqual(scores["analysis_population"], 0)
        self.assertEqual(groups["set"]["matched_rows"], 1)
        self.assertEqual(groups["set"]["duplicate_rows"], 1)
        self.assertEqual(groups["set"]["extra_or_invalid_rows"], 2)

    def test_optional_nulls_lose_row_credit_while_scope_and_denominators_stay_exact(self):
        rows = [{"id": "S1", "code": "COUNTED", "count": 42},
                {"id": "S2", "code": "SUPPORTED", "count": None}]
        self.rubric["groups"][0].update(rows=rows, allow_partial_for_null_fields=["count"])
        checks = {"fit": PASS, "prediction": PASS, "limits": PASS}
        optional = {"population": [rows[0], {**rows[1], "count": 2}]}
        _, groups = score_evidence(self.rubric, optional, checks, True, 30)
        self.assertEqual(groups["set"]["credit"], .5)
        self.assertFalse(evidence_matches_replay(self.rubric, optional, {"population": rows}))
        for erroneous in ([{**rows[0], "count": 41}, rows[1]], [rows[0], {**rows[1], "code": "FAILED"}],
                          [rows[0]], rows + [rows[1]]):
            _, groups = score_evidence(self.rubric, {"population": erroneous}, checks, True, 30)
            self.assertEqual(groups["set"]["credit"], 0.)

    def test_claims_match_by_key(self):
        original = {"population": self.population}
        reversed_rows = {"population": list(reversed(self.population))}
        different = {"population": [{"id": "S1"}, {"id": "S3"}]}
        self.assertTrue(evidence_matches_replay(self.rubric, original, reversed_rows))
        self.assertFalse(evidence_matches_replay(self.rubric, original, different))

    def test_reference_replay_accepts_row_order_and_caps_changed_claims(self):
        with TemporaryDirectory() as temp:
            workspace = Path(temp)
            gold = PILOT / "grader/gold_solution"
            path = workspace / "solution.json"
            shutil.copy2(gold / "run_analysis.py", workspace)
            submitted = json.loads((gold / "solution.json").read_text())
            population = submitted["benchmark_evidence"]["population"]
            population.reverse()
            path.write_text(json.dumps(submitted))
            with self.assertRaisesRegex(ValueError, "requires clean replay"):
                grade_workspace(PILOT, workspace, rubric_version=3)
            passing = grade_workspace(PILOT, workspace, execute_script=True, rubric_version=3)
            self.assertEqual(passing["final_score"], 100.0)
            self.assertEqual(passing["rubric_version"], 3)
            population.pop()
            path.write_text(json.dumps(submitted))
            mismatch = grade_workspace(PILOT, workspace, execute_script=True, rubric_version=3)
            self.assertEqual(mismatch["final_score"], 40.0)
            self.assertIn("REPLAY_EVIDENCE_MISMATCH", mismatch["hard_gates_triggered"])
            self.assertTrue(mismatch["remediation_plan"])


    def test_reference_replay_uses_scoring_tolerance_without_weakening_submission_checks(self):
        """Replay drift is acceptable for frozen gold only within the task rubric."""
        with TemporaryDirectory() as temp:
            base = Path(temp)
            task, workspace = base / "task", base / "submission"
            (task / "grader").mkdir(parents=True)
            workspace.mkdir()
            rubric = {"version": 3, "groups": [
                {"id": "population", "dimension": "analysis_population", "weight": 1,
                 "evidence": "population", "keys": ["id"], "rows": [{"id": "S1"}]},
                {"id": "fit", "dimension": "calculation", "weight": 1, "metrics": ["fit"]},
                {"id": "diagnostics", "dimension": "diagnostics", "weight": 1, "evidence": "residual",
                 "keys": ["id"], "rows": [{"id": "S1", "rmse": 0.2}], "relative_tolerance": {"rmse": 0.01}},
            ]}
            (task / "grader/ground_truth.json").write_text(json.dumps({
                "task_id": "test_case", "tier": "A", "domain": "D7", "expected_metrics": {"fit": 3.0},
                "evidence_rubric": rubric,
            }))
            (task / "solution_schema.json").write_text('{"type": "object"}')
            template = {
                "task_id": "test_case", "metrics": {"fit": 3.0},
                "execution_metadata": {"script_path": "run_analysis.py"},
                "benchmark_evidence": {"population": [{"id": "S1"}], "residual": [{"id": "S1", "rmse": 0.2}]},
            }
            (workspace / "solution.json").write_text(json.dumps(template))

            def write_script(rmse, computed_fit=3.0):
                fresh = json.loads(json.dumps(template))
                fresh["benchmark_evidence"]["residual"][0]["rmse"] = rmse
                (workspace / "run_analysis.py").write_text(
                    "import json\nfrom pathlib import Path\n"
                    f"Path('solution.json').write_text(json.dumps({fresh!r}))\n"
                    f"Path('script_metrics.json').write_text(json.dumps({{'fit': {computed_fit!r}}}))\n"
                )

            write_script(0.201)
            failed = grade_workspace(task, workspace, execute_script=True, rubric_version=3)
            self.assertIn("REPLAY_EVIDENCE_MISMATCH", failed["hard_gates_triggered"])
            reference = grade_reference_workspace(task, workspace, rubric_version=3)
            self.assertEqual(reference["final_score"], 100.0)
            self.assertEqual(reference["details"]["replay_source"], "shipped_reference")

            write_script(0.25)
            wrong = grade_reference_workspace(task, workspace, rubric_version=3)
            self.assertEqual(wrong["final_score"], 85.0)
            self.assertIn("EVIDENCE_DISAGREEMENT", wrong["failure_classes"])

            write_script(0.201, computed_fit=5.0)
            inconsistent = grade_reference_workspace(task, workspace, rubric_version=3)
            self.assertIn("HALLUCINATED_METRIC", inconsistent["hard_gates_triggered"])
