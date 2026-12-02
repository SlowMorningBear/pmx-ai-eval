"""Regression checks for external PK comparison eligibility."""

import math
import unittest

import pandas as pd

from synthetic_factory.external_pk_validation import compare, distribution, match_sample


class ExternalPKValidationTest(unittest.TestCase):
    def test_sampling_does_not_extrapolate_or_bridge_large_gaps(self):
        profile = pd.Series([16., 4.], index=[0., 2.])
        self.assertAlmostEqual(match_sample(profile, 1., (0.01, 2.)), 8.)
        self.assertTrue(math.isnan(match_sample(profile, 1., (0.01, 1.))))
        self.assertTrue(math.isnan(match_sample(profile, 3., (0.01, 2.))))

    def test_external_evidence_scope(self):
        clinical = distribution(pd.Series([1.] * 12))
        supported = distribution(pd.Series([3.] * 12))
        sparse = distribution(pd.Series([3.] * 9 + [float("nan")] * 3))
        self.assertEqual(compare(clinical, sparse, "oral_shape")["median_status"], "INSUFFICIENT_SAMPLING_OR_N")
        self.assertEqual(compare(clinical, supported, "oral_shape")["median_status"], "OUTSIDE_PILOT_MEDIAN_BAND")
        self.assertEqual(compare(clinical, supported, "iv_shape")["median_status"], "DESCRIPTIVE_COMPARISON")
        self.assertFalse(compare(clinical, supported, "oral_shape")["both_tails_n_ge_20"])
