import unittest

import pandas as pd

from synthetic_factory.ada_landmarks import ada_landmark_evidence


class AdaLandmarkTest(unittest.TestCase):
    def test_exact_visit_and_known_negative_baseline_define_denominator(self):
        assignment = pd.DataFrame(
            [(subject, period, "RANDOMIZED", "REFERENCE") for subject in "ABCD" for period in (1, 2, 3)],
            columns=["USUBJID", "PERIOD", "ANALYSIS_COHORT", "ASSIGNED_TREATMENT"],
        )
        observations = pd.DataFrame([
            ("A", 1, 0, 0, 0, "RETAIN"), ("B", 1, 0, 0, 0, "RETAIN"),
            ("C", 1, 0, 0, 1, "RETAIN"), ("D", 1, 0, 0, 0, "RETAIN"),
            ("A", 2, 336, 0, 1, "RETAIN"), ("B", 2, 336, 0, 0, "RETAIN"),
            ("B", 2, 336, 0, 1, "RETAIN"), ("C", 2, 336, 0, 1, "RETAIN"),
            ("D", 2, 336, 0, 1, "SOURCE_CONFIRMED_EXCLUDE"),
            ("D", 2, 504, 0, 1, "RETAIN"), ("A", 3, 336, 0, 0, "RETAIN"),
        ], columns=["USUBJID", "PERIOD", "NOMTIME", "EVID", "ADA_STATUS", "SAMPLE_DISPOSITION"])
        result = ada_landmark_evidence(observations, assignment, {"task_id": "d6_tierc_153", "exposure_window_h": 336})
        early, final = result["ada_landmark_sensitivity"]
        self.assertEqual(early["n_baseline_negative"], 3)
        self.assertEqual(early["n_baseline_negative_followup_discordant"], 1)
        self.assertEqual(early["n_baseline_negative_followup_missing"], 1)
        self.assertEqual(early["n_baseline_negative_with_binary_followup"], 1)
        self.assertEqual(early["observed_positive_pct"], 100.)
        self.assertAlmostEqual(early["lower_positive_pct"], 100 / 3)
        self.assertEqual(early["upper_positive_pct"], 100.)
        self.assertEqual(final["observed_positive_pct"], 0.)
        self.assertAlmostEqual(final["upper_positive_pct"], 200 / 3)
