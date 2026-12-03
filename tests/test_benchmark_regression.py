"""Exercise scientific scoring equivalence and task-paired comparisons."""

import copy
import json
from pathlib import Path
import tempfile
import unittest

from harness.regression import DIMENSIONS, MANIFEST, compare_suites
from harness.scorers.regulatory_grader import grade_workspace

ROOT = Path(__file__).resolve().parents[1]


class BenchmarkRegressionTest(unittest.TestCase):
    def test_sample_alias_and_correct_scope(self):
        source = ROOT / "tasks/d1_tierc_019"
        original = json.loads((source / "grader/gold_solution/solution.json").read_text())
        truth = json.loads((source / "grader/ground_truth.json").read_text())
        truth["retained_pk_issues"].append({"usubjid": original["data_exclusion_log"][0]["usubjid"]})
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            task, ws = root / "task", root / "agent"
            (task / "grader").mkdir(parents=True)
            ws.mkdir()
            (task / "grader/ground_truth.json").write_text(json.dumps(truth))
            (task / "solution_schema.json").write_bytes((source / "solution_schema.json").read_bytes())
            (ws / "run_analysis.py").write_text("# Static grading control\n")

            def score(action):
                variant = copy.deepcopy(original)
                for item in variant["data_exclusion_log"]:
                    item["action_taken"] = action
                (ws / "solution.json").write_text(json.dumps(variant))
                return grade_workspace(task, ws)

            first, equivalent = score("EXCLUDE_SAMPLE"), score("EXCLUDE_SAMPLE_ONLY")
            self.assertEqual(first["final_score"], 100)
            self.assertEqual(equivalent["final_score"], first["final_score"])
            whole_subject = score("EXCLUDE_SUBJECT")
            self.assertIn("SILENT_DATA_CONTAMINATION", whole_subject["hard_gates_triggered"])
            self.assertLessEqual(whole_subject["final_score"], 40)

    def test_pairing_and_gate_transition(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)

            def suite(label, sha, values):
                path = folder / label
                path.mkdir()
                names = sorted(values)
                manifest = dict(format=1, benchmark_sha256=sha, task_ids=names, agent_revision=label)
                (path / MANIFEST).write_text(json.dumps(manifest))
                for name, (score, gate) in values.items():
                    case = path / name
                    case.mkdir()
                    report = {
                        "task_id": name, "final_score": score,
                        "dimension_scores": {key: 0 for key in DIMENSIONS.values()},
                        "hard_gates_triggered": [gate] if gate else [],
                    }
                    (case / "diagnostics.json").write_text(json.dumps(report))
                return path

            baseline = suite("base", "same", {"a": (90, ""), "b": (80, "")})
            a = suite("first", "same", {"a": (100, ""), "b": (40, "REPLAY_INTEGRITY")})
            b = suite("second", "same", {"a": (90, ""), "b": (80, "")})
            different = suite("different", "else", {"a": (90, ""), "b": (80, "")})
            report = compare_suites([(baseline, a), (baseline, b)])
            self.assertEqual(report["tasks_with_lower_mean_score"], ["b"])
            self.assertEqual(report["mean_paired_delta"]["final_score"], -7.5)
            self.assertEqual(report["hard_gate_changes"], [
                {"repeat": 1, "task_id": "b", "introduced": ["REPLAY_INTEGRITY"], "resolved": []},
            ])
            with self.assertRaisesRegex(ValueError, "same task IDs"):
                compare_suites([(baseline, different)])
