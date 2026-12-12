"""Regression tests for grading fresh analysis outputs."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from harness.cli import init_task_workspace
from harness.scorers.regulatory_grader import grade_workspace


class PublicReplayContractTest(unittest.TestCase):
    def test_all_exports_explain_optional_helpers(self):
        root = Path(__file__).resolve().parents[1]
        catalog = json.loads((root / "catalog.json").read_text())
        for task in catalog["tasks"]:
            name = task["task_id"]
            with self.subTest(task=name), tempfile.TemporaryDirectory() as stage:
                workspace = init_task_workspace(name, Path(stage), repo_root=root)
                self.assertFalse((workspace / "grader").exists())
                self.assertIn("execution_metadata.supporting_code", (workspace / "prompt.md").read_text())
                schema = json.loads((workspace / "solution_schema.json").read_text())
                metadata = schema["properties"]["execution_metadata"]
                self.assertNotIn("supporting_code", metadata["required"])
                helpers = metadata["properties"]["supporting_code"]
                self.assertEqual(helpers["type"], "array")
                self.assertEqual(helpers["items"]["type"], "string")
                self.assertTrue(helpers["uniqueItems"])


class TestExecutionIntegrity(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.task = root / "tasks" / "replay_case"
        self.workspace = root / "workspace"
        (self.task / "grader").mkdir(parents=True)
        (self.task / "data").mkdir()
        (self.task / "data" / "measurement.txt").write_text("12")
        self.metrics = {"value": 24, "decision": "TEST_CONTEXT", "missing": None}
        self.solution = {
            "task_id": self.task.name, "metrics": self.metrics,
            "execution_metadata": {"script_path": "run.py"},
        }
        (self.task / "grader" / "ground_truth.json").write_text(json.dumps({
            "task_id": self.task.name, "tier": "A", "domain": "D1", "expected_metrics": self.metrics,
        }))
        (self.task / "solution_schema.json").write_text(json.dumps({
            "type": "object", "required": ["task_id", "metrics", "execution_metadata"],
            "properties": {"metrics": {"type": "object", "required": list(self.metrics)}},
        }))
        init_task_workspace(self.task.name, self.workspace, repo_root=root)
        self.write_submitted_outputs()

    def write_submitted_outputs(self):
        (self.workspace / "solution.json").write_text(json.dumps(self.solution))
        (self.workspace / "script_metrics.json").write_text(json.dumps(self.metrics))

    def write_script(self, contents, script="run.py"):
        (self.workspace / script).write_text(contents)

    def valid_python(self):
        return f"""
import json
from pathlib import Path
assert not Path('solution.json').exists()
assert not Path('script_metrics.json').exists()
assert not Path('grader').exists()
solution = {self.solution!r}
solution['metrics']['value'] = 2 * int(Path('data/measurement.txt').read_text())
Path('solution.json').write_text(json.dumps(solution))
Path('script_metrics.json').write_text(json.dumps(solution['metrics']))
"""

    def test_replay_uses_task_inputs_and_keeps_agent_artifacts(self):
        self.write_script(self.valid_python())
        (self.workspace / "data" / "measurement.txt").write_text("99")
        report = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertEqual(report["final_score"], 100.0)
        self.assertEqual(report["details"]["replay_status"], "completed")
        self.assertEqual((self.workspace / "data" / "measurement.txt").read_text(), "99")
        self.assertEqual(json.loads((self.workspace / "solution.json").read_text()), self.solution)

    def test_replay_copies_declared_code_and_requires_its_declaration(self):
        helper = "scripts/estimand.py"
        (self.workspace / helper).parent.mkdir()
        self.write_script("def double(x): return 2 * x\n", helper)
        program = self.valid_python().replace("2 * int(Path('data/measurement.txt').read_text())",
                                              "double(int(Path('data/measurement.txt').read_text()))")
        self.write_script("from scripts.estimand import double\n" + program)
        without_declaration = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertIn("ModuleNotFoundError", without_declaration["details"]["script_stderr"])
        self.solution["execution_metadata"]["supporting_code"] = [helper]
        self.write_submitted_outputs()
        with_declaration = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertEqual(with_declaration["final_score"], 100.)
        self.assertEqual(with_declaration["details"]["supporting_code"], [helper])

    def test_replay_rejects_code_lists_containing_inputs_or_duplicates(self):
        self.write_script(self.valid_python())
        for paths in (["data/measurement.txt"], ["./run.py"], "helper.py"):
            with self.subTest(paths=paths):
                self.solution["execution_metadata"]["supporting_code"] = paths
                self.write_submitted_outputs()
                report = grade_workspace(self.task, self.workspace, execute_script=True)
                self.assertIn("ANALYSIS_REPLAY_FAILED", report["hard_gates_triggered"])
                self.assertNotIn("script_returncode", report["details"])

    def test_noop_and_missing_or_invalid_fresh_artifacts_get_zero(self):
        for script in [
            "pass",
            self.valid_python().replace("Path('script_metrics.json').write_text(json.dumps(solution['metrics']))", ""),
            self.valid_python() + "\nPath('solution.json').write_text('{}')",
            self.valid_python() + "\nPath('script_metrics.json').write_text('{invalid')",
            "raise SystemExit(3)",
        ]:
            with self.subTest(script=script):
                self.write_script(script)
                report = grade_workspace(self.task, self.workspace, execute_script=True)
                self.assertEqual(report["final_score"], 0.0)
                self.assertEqual(report["hard_gates_triggered"], ["ANALYSIS_REPLAY_FAILED"])
                self.assertEqual(json.loads((self.workspace / "diagnostics.json").read_text()), report)

    def test_replay_rejects_submitted_claims_that_differ_from_fresh_results(self):
        self.write_script(self.valid_python())
        self.solution["metrics"] = {**self.metrics, "value": 80, "decision": "DIFFERENT"}
        self.write_submitted_outputs()
        report = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertIn("HALLUCINATED_METRIC", report["hard_gates_triggered"])
        self.assertEqual({entry["metric"] for entry in report["details"]["hallucination_mismatches"]},
                         {"value", "decision"})
        self.assertTrue(all(entry["claims"] == "submitted" for entry in report["details"]["hallucination_mismatches"]))

    def test_replay_rejects_missing_and_changed_computed_metrics(self):
        self.write_script(self.valid_python() +
                          "\nPath('script_metrics.json').write_text(json.dumps({'value': 1, 'decision': 'TEST_CONTEXT'}))")
        report = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertIn("HALLUCINATED_METRIC", report["hard_gates_triggered"])
        self.assertEqual({entry["metric"] for entry in report["details"]["hallucination_mismatches"]},
                         {"value", "missing"})

    def test_static_audit_does_not_execute_analysis(self):
        self.write_script("raise SystemExit(3)")
        report = grade_workspace(self.task, self.workspace, execute_script=False)
        self.assertEqual(report["final_score"], 100.0)
        self.assertEqual(report["details"]["grading_mode"], "static")

    def test_r_replay_uses_rscript_and_timeout_is_reported(self):
        self.solution["execution_metadata"]["script_path"] = "run.R"
        self.write_submitted_outputs()
        self.write_script("stop('R execution fixture')", script="run.R")
        with patch("harness.scorers.regulatory_grader.shutil.which", return_value="/test/Rscript"):
            with patch("harness.scorers.regulatory_grader.subprocess.run") as run:
                run.side_effect = subprocess.TimeoutExpired(["/test/Rscript"], 120)
                report = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertEqual(run.call_args.args[0][:2], ["/test/Rscript", "--vanilla"])
        self.assertEqual(report["hard_gates_triggered"], ["ANALYSIS_REPLAY_FAILED"])
        self.assertIn("timed out", report["details"]["error"])

    def test_unsupported_language_is_not_scored_as_executed(self):
        self.solution["execution_metadata"]["script_path"] = "run.txt"
        self.write_submitted_outputs()
        self.write_script("analysis", script="run.txt")
        report = grade_workspace(self.task, self.workspace, execute_script=True)
        self.assertEqual(report["final_score"], 0.0)
        self.assertEqual(report["hard_gates_triggered"], ["ANALYSIS_REPLAY_FAILED"])

    def test_export_rejects_existing_content_without_deleting_it(self):
        original = (self.workspace / "solution.json").read_bytes()
        with self.assertRaises(FileExistsError):
            init_task_workspace(self.task.name, self.workspace, repo_root=self.task.parent.parent)
        self.assertEqual((self.workspace / "solution.json").read_bytes(), original)
