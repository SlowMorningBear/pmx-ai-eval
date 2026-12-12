"""Decision boundaries and frozen simulation consistency tests."""

import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

from synthetic_factory.trial_simulation import rejection_table, select_trial, simulate_trials


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "docs/coverage/reviews/trials"


class TrialSimulation(unittest.TestCase):
    def test_priority_and_absolute_filters(self):
        n = 120
        # Reference only, lower qualifying challenger, safety veto, all fail.
        response = np.array([[48, 48, 48], [20, 48, 90], [20, 48, 90], [47, 47, 47]])
        toxicity = np.array([[30, 30, 30], [0, 30, 0], [0, 31, 0], [0, 0, 0]])
        decision = select_trial(response, toxicity, n, rejection_table(n, 3))
        np.testing.assert_array_equal(decision, [0, 1, 2, 3])

    def test_improvement_boundary_and_multiplicity(self):
        # Isolate the inclusive 10-point boundary from the significance criterion.
        r = np.array([[70, 85], [70, 84]])
        t = np.zeros_like(r)
        reject = np.ones((151, 151), bool)
        np.testing.assert_array_equal(select_trial(r, t, 150, reject), [1, 0])
        reject[70, 85] = False
        self.assertEqual(select_trial(r, t, 150, reject)[0], 0)
        one = rejection_table(120, 2)
        two = rejection_table(120, 3)
        self.assertTrue(np.all(~two | one))
        self.assertTrue(np.any(one & ~two))
        self.assertFalse(one[0, 0])

    def test_suppression_distinct_from_no_selection(self):
        reasons = ["OUTCOME_LINK_UNSUPPORTED"]
        self.assertEqual(simulate_trials("d8_tierc_199", {}, {"reasons": reasons}, 0),
                         {"reasons": reasons, "scenarios": None})

    def test_replicate_checks(self):
        spec = importlib.util.spec_from_file_location("compare_trials", REVIEW / "compare.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        rows = module.comparisons()
        self.assertEqual(len({tuple(r[:4]) for r in rows}), 134)
        self.assertTrue(all(r[-2] <= r[-1] for r in rows))

    def test_simulated_inputs_and_dropout(self):
        frozen = json.loads((REVIEW / "simulation.json").read_text())
        independent = json.loads((REVIEW / "blind/independent.json").read_text())
        support = json.loads((REVIEW / "qualification.json").read_text())
        for name in frozen:
            pools = {int(k): v for k, v in independent[name]["donors"].items()}
            result = simulate_trials(name, pools, support[name], 0, trials=501, batch=250)
            for mode, metrics in result["scenarios"].items():
                if mode != "null":
                    self.assertAlmostEqual(sum(v[0] for k, v in metrics.items() if k.startswith("select_")), 1.)
            if name.endswith("200"):
                baseline = result["scenarios"]["uncertain"]
                stress = result["scenarios"]["stress"]
                for arm in ("100", "150"):
                    self.assertEqual(baseline["latent_"+arm], stress["latent_"+arm])
                    self.assertLess(baseline["loss16_"+arm][0], stress["loss16_"+arm][0])
                    self.assertGreaterEqual(baseline["response_"+arm][0], stress["response_"+arm][0])
                    self.assertLessEqual(baseline["toxicity_"+arm][0], stress["toxicity_"+arm][0])
