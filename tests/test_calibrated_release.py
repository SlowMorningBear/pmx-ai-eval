"""Regression checks for mechanistic calibration and operational source handling."""

import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy.linalg import expm

from synthetic_factory.core_simulators.clinical_events import actual_dose_matrix
from synthetic_factory.core_simulators.mechanistic_models import simulate_mechanism_ipred
from synthetic_factory.reference_exposure import assemble_analysis, standardize_records


class TestCalibratedRelease(unittest.TestCase):
    def test_exact_finite_infusion_matches_matrix_solution(self):
        times = np.array([0., .25, .93, 1., 1.012, 4., 24.])
        cl, v, dose = 8., 31., 100.
        q, v2 = 1.8 * cl, 2.2 * v
        matrix = np.array([[-(cl + q) / v, q / v2], [q / v, -q / v2]])
        vector = np.array([dose, 0.])
        expected = np.array([
            (expm(matrix * max(t - 1., 0)) @ np.linalg.solve(
                matrix, (expm(matrix * min(t, 1.)) - np.eye(2)) @ vector
            ))[0] / v * 1000. for t in times
        ])
        actual = simulate_mechanism_ipred("2cpt_iv_infusion", times, np.array([dose]),
                                         np.array([cl]), np.array([v]), np.array([1.]))
        np.testing.assert_allclose(actual[0], expected, atol=1e-9, rtol=1e-10)

    def test_dose_edits_precede_mechanistic_nonlinear_simulation(self):
        planned = np.full(32, 100.0)
        actual = actual_dose_matrix(planned, 3, "C", 17611)
        self.assertGreater(int(np.count_nonzero(actual != 100.0)), 0)
        np.testing.assert_array_equal(actual, actual_dose_matrix(planned, 3, "C", 17611))
        times = np.array([0., 4., 24.])
        params = [np.array([value]) for value in (5., 50., 1.3)]
        full = simulate_mechanism_ipred("mm_nonlinear_saturation", times, np.array([100.]), *params)
        half = simulate_mechanism_ipred("mm_nonlinear_saturation", times, np.array([50.]), *params)
        self.assertNotAlmostEqual(float(half[0, -1]), float(full[0, -1] / 2), places=4)

    def test_release_source_actions_exclude_only_confirmed_samples(self):
        root = Path(__file__).resolve().parents[1]
        catalog = json.loads((root / "catalog.json").read_text())
        if catalog["version"] != "2.1.0":
            self.skipTest("Requires a built calibrated release")
        task = root / "tasks" / "d1_tierc_019"
        plan = json.loads((task / "docs/analysis_plan.json").read_text())
        raw = standardize_records(pd.read_csv(task / plan["primary_data"]))
        files = [pd.read_csv(task / "data" / name) for name in
                 ("assignment.csv", "administration.csv", "sample_adjudication.csv")]
        joined, profiles, _, counts = assemble_analysis(raw, *files, plan)
        self.assertEqual(counts["n_confirmed_samples_excluded"], len(files[-1]))
        self.assertGreater(len(files[-1]), 0)
        self.assertEqual(len(joined), int(raw["EVID"].eq(0).sum()))
        for subject in files[-1]["USUBJID"]:
            self.assertTrue(joined.loc[joined["USUBJID"].eq(subject), "SAMPLE_DISPOSITION"].eq("RETAIN").any())
            self.assertIn(subject, profiles["USUBJID"].values)
        decisions = set(files[-1][["USUBJID", "PERIOD", "NOMTIME"]].itertuples(index=False, name=None))
        solution = json.loads((task / "grader/gold_solution/solution.json").read_text())
        for finding in solution["pk_tail_review"]["findings"]:
            for clock in ("earlier_nominal_h", "later_nominal_h"):
                source_key = (finding["usubjid"], finding["period"], finding[clock])
                self.assertNotIn(source_key, decisions)
        self.assertGreater(counts["n_documented_dose_modifications"], 0)
        self.assertGreater(counts["n_assigned_treatment_discrepancies"], 0)
