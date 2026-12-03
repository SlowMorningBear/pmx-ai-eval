"""Independent fixtures for repairs to the published PK scoring contract."""

import unittest

import numpy as np
import pandas as pd

from synthetic_factory.build_release import _schema
from synthetic_factory.clinical_records import OPERATIONS_DESCRIPTIONS
from synthetic_factory.diagnostic_challenge import _d7_prediction, _d7_two_compartment, diagnostic_challenge_plan
from synthetic_factory.reference_workflow import calculate_metrics


class PKContractRepairTest(unittest.TestCase):
    def test_ada_deduplicates_subjects_and_separates_analysis_populations(self):
        joined = pd.DataFrame({
            "PERIOD": [2, 3, 2, 2, 1, 3],
            "NOMTIME": [0., 0., 0., 0., 0., 0.],
            "USUBJID": ["primary", "primary", "explore", "wrong-sample", "baseline", "dose"],
            "EVID": [0, 0, 0, 0, 0, 1],
            "ANALYSIS_COHORT": ["RANDOMIZED", "RANDOMIZED", "EXPLORATORY_LEAD_IN",
                                "RANDOMIZED", "RANDOMIZED", "RANDOMIZED"],
            "SAMPLE_DISPOSITION": ["RETAIN", "RETAIN", "RETAIN", "SOURCE_CONFIRMED_EXCLUDE", "RETAIN", "RETAIN"],
            "ADA_STATUS": [1, 1, 1, 1, 1, 1],
            "DV": [9., 5., 100., 500., 2., np.nan],
        })
        primary = pd.DataFrame({"PERIOD": [1], "AMT": [100.], "AUC_FIXED": [30.], "CMAX": [7.]})
        result, _ = calculate_metrics(joined, primary, primary, {"domain": "D6"})
        self.assertEqual(result["n_observed_postbaseline_ada_subjects"], 1)
        self.assertEqual(result["n_exploratory_postbaseline_ada_subjects"], 1)
        self.assertEqual(result["gmean_cycle2_predose_ng_ml"], 9.)

    def test_attainment_interval_bounds_are_scored_scalars(self):
        primary = pd.DataFrame({
            "USUBJID": ["a", "b"], "PERIOD": [1, 1], "AMT": [100., 100.],
            "PRESCRIBED_DOSE_MG": [100., 100.], "AUC_FIXED": [30000., 100.],
        })
        result, _ = calculate_metrics(None, primary, primary, {
            "domain": "D8", "mechanism": "auto_induction_td_cl", "scenario": {},
        })
        self.assertEqual(result["candidate_1_observed_attainment_pct"], 50.)
        self.assertAlmostEqual(result["candidate_1_cohort_exact_ci95_lower_pct"], 100 * (1 - np.sqrt(.975)))
        self.assertAlmostEqual(result["candidate_1_cohort_exact_ci95_upper_pct"], 100 * np.sqrt(.975))
        self.assertGreater(result["candidate_1_virtual_wilson_ci95_upper_pct"],
                           result["candidate_1_virtual_wilson_ci95_lower_pct"])
        self.assertIsNone(result["candidate_2_cohort_exact_ci95_upper_pct"])
        self.assertIsNone(result["candidate_2_virtual_wilson_ci95_lower_pct"])

    def test_additive_pulse_and_public_codes(self):
        times = np.array([1., 5., 8.])
        prior = _d7_two_compartment(times, 100., 6., 50., 1., .6, 1.2, 0.)
        predicted = _d7_prediction(times, 100., [6., 50., 1.], "ehc_double_peak")
        np.testing.assert_allclose(predicted[:2], prior[:2])
        self.assertGreater(predicted[-1], prior[-1])
        plan = diagnostic_challenge_plan("ehc_double_peak")
        self.assertIn("full modeled initial gut input", plan["candidate"]["secondary_input_rule"])
        self.assertIn("0.01 times LLOQ", plan["holdout_score"])
        schema = _schema({
            "task_id": "d5_fixture", "metrics": {"decision": "EXPOSURE_RATIOS_ONLY"},
            "operations_review": dict.fromkeys(OPERATIONS_DESCRIPTIONS, 0),
        }, "A", release_contract=True)
        fields = schema["properties"]
        self.assertIn("DDI_ESTIMATION_ONLY", fields["metrics"]["properties"]["decision"]["enum"])
        self.assertIn("INSUFFICIENT_PAIRED_EVIDENCE", fields["metrics"]["properties"]["decision"]["enum"])
        self.assertIn("Delivered EVID=0 observation rows", fields["operations_review"]["properties"][
            "n_assigned_treatment_discrepancies"
        ]["description"])
