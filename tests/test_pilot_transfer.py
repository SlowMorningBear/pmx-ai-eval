"""Test source-specific changes and a verified baseline script that fails to adapt."""

from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from harness.pilot_transfer import _dossier_checks, grade, prepare
from harness.interaction_dossier import score_solution
from synthetic_factory.pilot_transfers import TRANSFERS


def reference(path, label):
    return json.loads((path / label / "evaluator/reference.json").read_text())


class PilotTransferTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.root = Path(scratch.name)
        for name in TRANSFERS:
            prepare(name, cls.root / name)

    def test_crossover_loss_preserves_forecast_scope_and_audits_failed_assays(self):
        path = self.root / "incomplete_crossover"
        before, after = [reference(path, label) for label in ("baseline", "variant")]
        old = {item["sample_id"]: item["disposition"] for item in before["expected"]["samples"]}
        changed = [r for r in after["expected"]["samples"] if old[r["sample_id"]] != r["disposition"]]
        self.assertGreaterEqual(len(changed), 24)
        self.assertTrue(all(row["disposition"] == "QC_FAIL" for row in changed))
        self.assertEqual(before["forecast_truth"], after["forecast_truth"])
        self.assertEqual(len(after["forecast_truth"]), 60)
        base_effects, varied_effects = [
            {r["contrast_id"]: r["ratio"] for r in result["expected"]["contrasts"]}
            for result in (before, after)
        ]
        self.assertEqual(base_effects["G1_REFERENCE"], varied_effects["G1_REFERENCE"])
        self.assertNotEqual(base_effects["G2_REFERENCE"], varied_effects["G2_REFERENCE"])

    def test_uncertainty_check_catches_a_frozen_interval_with_same_point_estimate(self):
        path = self.root / "bridge_uncertainty"
        before, after = [reference(path, label) for label in ("baseline", "variant")]
        old, changed = before["expected"], after["expected"]
        checks, _ = _dossier_checks("bridge_uncertainty", old, changed, score_solution(changed, after))
        self.assertTrue(all(checks.values()))
        frozen = deepcopy(changed)
        saved, = [row for row in old["contrasts"] if row["contrast_id"] == "G1_REFERENCE"]
        current, = [row for row in frozen["contrasts"] if row["contrast_id"] == "G1_REFERENCE"]
        current.update(lower90=saved["lower90"], upper90=saved["upper90"])
        checks, _ = _dossier_checks("bridge_uncertainty", old, frozen, score_solution(frozen, after))
        self.assertTrue(checks["stable_effect_estimates"])
        self.assertFalse(checks["g1_interval_widens"])

    def test_verified_original_script_can_fail_changed_forecast_scope(self):
        path = self.root / "infusion_confirmed"
        expected = reference(path, "baseline")
        with TemporaryDirectory() as directory:
            candidate = Path(directory)
            serialized = json.dumps(expected)
            (candidate / "solution.json").write_text(serialized)
            script = f"from pathlib import Path\nPath('solution.json').write_text({serialized!r})\n"
            (candidate / "analysis.py").write_text(script)
            result = grade(path, candidate)
            self.assertEqual(result["baseline_score"], 100)
            self.assertEqual(result["status"], "completed")
            self.assertTrue(result["checks"]["stable_fits_diagnostics_and_source_decisions"])
            self.assertFalse(result["checks"]["supported_forecasts_and_values"])
            self.assertFalse(result["passed_all_checks"])


if __name__ == "__main__":
    unittest.main()
