"""Control fixtures for the candidate D8 precision policy."""

import copy
import importlib.util
import json
import math
from pathlib import Path
import unittest

from synthetic_factory.trial_controls import compare_trial_runs, rate_matches, selection_matches


REVIEW = Path(__file__).resolve().parents[1] / "docs/coverage/reviews/trials"


class TrialControls(unittest.TestCase):
    def test_alternatives_and_source_changes(self):
        spec = importlib.util.spec_from_file_location("score_controls", REVIEW / "score_controls.py")
        runner = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(runner)
        results = runner.evaluate_controls()
        for task, checks in results.items():
            self.assertEqual(checks["independent"], [])
            self.assertEqual(checks["stability"], [])
            altered = checks["break_dependence"]
            self.assertEqual(altered["reasons"], ["OUTCOME_LINK_UNSUPPORTED"])
            self.assertEqual(altered["exposure"], checks["baseline"])
            if task.endswith("200"):
                fallback = checks["inflate_validation"]
                self.assertEqual(fallback["reasons"], ["BRIDGE_UNSUPPORTED"])
                self.assertEqual(fallback["exposure"][0]["count"], 632)
                self.assertEqual(fallback["exposure"][1]["provenance"], "UNSUPPORTED")
                self.assertIsNone(fallback["exposure"][1]["mean_auc"])
                self.assertEqual([r["count"] for r in checks["baseline"]], [606, 606])

    def test_selection_boundary(self):
        def accepts(n):
            p = n/20000
            return selection_matches(n, math.sqrt(p*(1-p)/20000), 10000)
        self.assertTrue(accepts(10449))
        self.assertFalse(accepts(10450))
        self.assertFalse(selection_matches(10000, .0005, 10000))
        self.assertFalse(selection_matches(True, 0., 0))
        self.assertFalse(selection_matches(0, float("nan"), 0))

    def test_rate_and_precision_boundary(self):
        limit = 4.5*math.sqrt(2)*.001+.0001
        self.assertTrue(rate_matches(.25+limit-1e-9, .001, .25, .001))
        self.assertFalse(rate_matches(.25+limit+1e-9, .001, .25, .001))
        self.assertFalse(rate_matches(.25, .00116001, .25, .001))
        self.assertFalse(rate_matches(-.01, .001, -.01, .001))
        self.assertTrue(rate_matches(-.01, .001, -.01, .001, paired=True))

    def test_totals_and_changed_paired_claims(self):
        run = json.loads((REVIEW / "simulation.json").read_text())["d8_tierc_200"]["0"]
        base = run["scenarios"]
        pairs = {k: v+v for k, v in run["paired_changes"].items()}
        self.assertFalse(compare_trial_runs(base, base, pairs))
        self.assertTrue(compare_trial_runs(base, None, pairs))
        bad = copy.deepcopy(base)
        p = bad["fixed"]["select_100"][0]+1/20000
        bad["fixed"]["select_100"] = [p, math.sqrt(p*(1-p)/20000)]
        self.assertEqual(compare_trial_runs(base, bad, pairs), ["fixed/total"])
        pairs["select_NONE"][0] += .00001
        self.assertIn("stress/select_NONE/paired", compare_trial_runs(base, base, pairs))
