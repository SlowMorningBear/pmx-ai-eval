"""Check the frozen model-selection contract and prospective outcome isolation."""

from collections import Counter
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from harness.model_selection_pilot import STUDIES, _forecast_errors, grade, prepare


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


class ModelSelectionPilotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.root = Path(scratch.name)
        for case in STUDIES:
            prepare(case, cls.root / case)

    def test_all_four_models_select_from_validation_and_preserve_supported_query_scope(self):
        decisions = {
            "IV_308": ("selection", "ONE_COMP", 7),
            "IV_516": ("selection", "TWO_COMP", 7),
            "PD_214": ("comparison", "turnover", 24),
            "PD_693": ("comparison", "direct", 24),
        }
        for case, (decision, expected_model, supported) in decisions.items():
            with self.subTest(case=case):
                public, evaluator = self.root / case / "public", self.root / case / "evaluator"
                solution = _read(evaluator / "reference.json")
                outcomes = _read(evaluator / "forecast_outcomes.json")
                self.assertEqual(solution[decision][0]["selected_model"], expected_model)
                self.assertEqual(sum(row[outcomes["prediction"]] is not None for row in solution["forecasts"]),
                                 supported)
                self.assertTrue(all("outcomes" not in file.name and "reference" not in file.name
                                    for file in public.iterdir()))
                errors = _forecast_errors(solution, outcomes)
                self.assertEqual(errors["evaluated_n"], supported)
                self.assertEqual(errors["expected_n"], supported)
                self.assertLess(errors["rmse_observed_minus_predicted"], .045)

    def test_reference_preserves_phase_and_lab_evidence(self):
        base = self.root / "PD_214" / "evaluator"
        result = _read(base / "reference.json")
        expected = {"eligible": 85, "unqualified_assay": 8, "unverified_driver": 6,
                    "unreleased_sample": 4, "unverified_clock": 4}
        self.assertEqual(Counter(row["disposition"] for row in result["source_rows"]), expected)
        self.assertFalse(result["comparison"][0]["direct_lag_signature"])
        by_phase = {(r["model"], r["phase"]): r for r in result["diagnostics"] if r["occasion_id"] == "V95"}
        self.assertGreater(by_phase["direct", "rising"]["mean_log_residual"], .10)
        self.assertTrue(-.05 < by_phase["direct", "recovery"]["mean_log_residual"] < 0)

    def test_changed_public_inputs_and_reference_cannot_reach_replay(self):
        with TemporaryDirectory() as directory:
            case = Path(directory) / "modified"
            shutil.copytree(self.root / "IV_516", case)
            prompt = case / "public" / "prompt.md"
            original = prompt.read_bytes()
            prompt.write_bytes(original + b"\nEdited.\n")
            with self.assertRaisesRegex(ValueError, "inputs differ"):
                grade(case, case / "agent")
            prompt.write_bytes(original)
            path = case / "evaluator" / "reference.json"
            path.write_text("{}", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "evaluator files differ"):
                grade(case, case / "agent")

    def test_outcome_coverage_exposes_absent_and_duplicate_forecasts(self):
        evaluator = self.root / "IV_308" / "evaluator"
        solution = _read(evaluator / "reference.json")
        outcomes = _read(evaluator / "forecast_outcomes.json")
        solution["forecasts"].pop(0)
        solution["forecasts"].append(solution["forecasts"][0])
        errors = _forecast_errors(solution, outcomes)
        self.assertEqual(errors["expected_n"], 7)
        self.assertEqual(errors["evaluated_n"], 5)


if __name__ == "__main__":
    unittest.main()
