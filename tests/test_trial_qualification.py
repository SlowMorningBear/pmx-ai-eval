"""Staged D8 evidence checks against a separately sealed calculation."""

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from synthetic_factory.trial_panels import write_panels
from synthetic_factory.trial_qualification import check_bridge, check_outcome, qualify_trial


REVIEW = Path(__file__).resolve().parents[1] / "docs/coverage/reviews/trials"
ORAL = "d8_tierc_200"
IV = "d8_tierc_199"


class TrialQualification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name)
        cls.blind = json.loads((REVIEW / "blind/independent.json").read_text())
        for task in (IV, ORAL):
            write_panels(cls.root/task, task)
        cls.directory = cls.root / ORAL / "data/trial"
        cls.data = pd.read_csv(cls.directory / "crossover.csv")
        cls.source = json.loads((cls.directory / "crossover_source.json").read_text())
        cls.donors = cls.blind[ORAL]["donors"]["100"]

    def test_source_reconstruction(self):
        spec = importlib.util.spec_from_file_location("observed", REVIEW / "observed.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for task in [IV, ORAL]:
            _, roster = module.observed(REVIEW.parents[3] / "tasks" / task)
            for dose, mapping in self.blind[task]["donors"].items():
                cohort = roster[(roster.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN")
                                & (roster.level == int(dose)) & (roster.auc > 0)
                                & ((roster.PRESCRIBED_DOSE_MG-roster.level).abs() <= .01)
                                & ((roster.ADMINISTERED_DOSE_MG-roster.PRESCRIBED_DOSE_MG).abs() <= .01)]
                self.assertEqual(set(cohort.USUBJID), set(mapping))
                np.testing.assert_allclose(cohort.auc, cohort.USUBJID.map(mapping), rtol=1e-10)

    def test_independent_panels(self):
        for task in (IV, ORAL):
            expected = self.blind[task]
            maps = {int(k): v for k, v in expected["donors"].items()}
            result = qualify_trial(self.root/task, task, maps)
            self.assertEqual(result["reasons"], [])
            for name, other in [("dependence", "score"), ("expected", "mean"), ("se", "se")]:
                self.assertAlmostEqual(result["outcome"][name], expected["outcome"][other], places=12)
            self.assertAlmostEqual(max(r["max_cell_error"] for r in result["outcome"]["levels"]),
                                   expected["outcome"]["max_error"], places=12)
        for name in ("slope", "slope_se", "coverage", "rmse", "fraction", "residual_sd", "bias"):
            other = {"residual_sd": "sd", "bias": "validation_mean"}.get(name, name)
            self.assertAlmostEqual(result["bridge"][name], expected["bridge"][other], places=12)
        for name in ("kept", "excluded"):
            self.assertEqual(result["bridge"][name], sorted(expected["bridge"][name]))

    def test_independent_endpoints_fail_even_with_matching_margins(self):
        panel = pd.read_csv(self.directory / "outcomes.csv.gz")
        for _, arm in panel.groupby("auc_h_ng_ml"):
            # Preserve both marginal counts and replace the overlap by the product of rates.
            total = int(arm.toxicity.sum())
            both = round(total*arm.response.mean())
            rows = list(arm[arm.response == 1].index[:both]) + list(arm[arm.response == 0].index[:total-both])
            panel.loc[arm.index, "toxicity"] = 0
            panel.loc[rows, "toxicity"] = 1
        result = check_outcome(panel, ORAL, 12000)
        self.assertLess(max(r["max_cell_error"] for r in result["levels"]), .025)
        self.assertFalse(result["passed"])

    def test_bridge_validation_never_refits_or_expands_support(self):
        bad = self.data.copy()
        bad.loc[bad.split == "validation", "test_auc_h_ng_ml"] *= 1.5
        result = check_bridge(bad, self.source, self.donors)
        self.assertFalse(result["passed"])
        self.assertAlmostEqual(result["slope"], self.blind[ORAL]["bridge"]["slope"], places=12)
        self.assertEqual(result["kept"], sorted(self.blind[ORAL]["bridge"]["kept"]))
        outside = {key: 1e6 for key in self.donors}
        self.assertFalse(check_bridge(self.data, self.source, outside)["passed"])
        self.assertFalse(check_bridge(self.data, dict(self.source, lloq_ng_ml=5), self.donors)["passed"])

    def test_missing_sources_and_insufficient_support(self):
        self.assertEqual(qualify_trial(self.root, ORAL, {})["reasons"],
                         ["INSUFFICIENT_ARM_SUPPORT", "BRIDGE_UNSUPPORTED", "OUTCOME_LINK_UNSUPPORTED"])
        self.assertEqual(qualify_trial(self.root/IV, IV, {})["reasons"], ["INSUFFICIENT_ARM_SUPPORT"])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data/trial"
            path.mkdir(parents=True)
            for name in ("crossover.csv", "crossover_source.json"):
                (path/name).write_bytes((self.directory/name).read_bytes())
            result = qualify_trial(tmp, ORAL, {100: self.donors})
            self.assertEqual(result["reasons"], ["OUTCOME_LINK_UNSUPPORTED"])
            self.assertTrue(result["bridge"]["passed"])
