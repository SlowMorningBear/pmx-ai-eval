"""Verify parameter recovery, patient-held-out predictions, and identifiability."""

from dataclasses import replace
import unittest

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import ndtr

from synthetic_factory.poppk_prototype import (
    Parameters,
    SIMULATION_TRUTH,
    fit_poppk,
    generate_study,
    run_pilot,
    subject_log_likelihood,
)


class TestPopPKPrototype(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.study = generate_study()
        cls.report, cls.predictions = run_pilot(cls.study)

    def test_recovery_and_independent_fit(self):
        fit = self.report["rich_design"]
        self.assertEqual(fit["status"], "FITTED")
        self.assertGreaterEqual(fit["converged_starts"], 2)
        objectives = [value for value in fit["negative_log_likelihood_by_start"] if value is not None]
        self.assertLess(max(objectives) - min(objectives), 1e-7)
        for name, estimate in fit["estimates"].items():
            with self.subTest(parameter=name):
                truth = getattr(SIMULATION_TRUTH, name)
                self.assertLess(abs(estimate / truth - 1.), .10)
                self.assertGreater(fit["approximate_standard_errors"][name], 0.)
        independent = self.report["independent_verification"]
        self.assertTrue(independent["passed"])
        self.assertLess(independent["max_absolute_subject_log_likelihood_difference_at_primary_fit"], 1e-5)
        self.assertLess(independent["max_relative_estimate_difference"], 1e-4)

    def test_seeded_patient_split_and_no_holdout_updating(self):
        regenerated = generate_study(self.study.seed)
        pd.testing.assert_frame_equal(regenerated.longitudinal, self.study.longitudinal)
        pd.testing.assert_frame_equal(regenerated.time_zero_only, self.study.time_zero_only)
        rich = self.study.longitudinal
        train = rich.loc[rich.partition.eq("train")]
        holdout = rich.loc[rich.partition.eq("holdout")]
        self.assertEqual(self.report["training_n_patients"], 96)
        self.assertEqual(holdout.subject_id.nunique(), 24)
        self.assertTrue(set(train.subject_id).isdisjoint(holdout.subject_id))
        self.assertEqual(set(holdout.subject_id), set(self.predictions.subject_id))
        mixed = self.report["holdout"]["mixed_effects"]
        fixed = self.report["holdout"]["fixed_effects"]
        self.assertLess(mixed["mean_patient_negative_log_likelihood"], fixed["mean_patient_negative_log_likelihood"])
        self.assertTrue(self.predictions.pi90_lower_mg_l.lt(self.predictions.pi90_upper_mg_l).all())

        changed = rich.copy()
        changed.loc[changed.partition.eq("holdout"), "concentration_mg_l"] *= 3.
        changed_report, changed_predictions = run_pilot(replace(self.study, longitudinal=changed), verify=False)
        self.assertEqual(self.report["rich_design"], changed_report["rich_design"])
        pd.testing.assert_frame_equal(
            self.predictions.drop(columns="observed_concentration_mg_l"),
            changed_predictions.drop(columns="observed_concentration_mg_l"),
        )
        self.assertNotEqual(
            mixed["mean_patient_negative_log_likelihood"],
            changed_report["holdout"]["mixed_effects"]["mean_patient_negative_log_likelihood"],
        )

    def test_time_zero_likelihood_has_no_clearance_information(self):
        time_zero = self.study.time_zero_only.loc[self.study.time_zero_only.partition.eq("train")]
        fit = fit_poppk(time_zero)
        self.assertEqual(fit["status"], "ELIMINATION_NOT_IDENTIFIABLE")
        self.assertIsNone(fit["estimates"]["typical_cl_l_h"])
        self.assertIsNone(fit["estimates"]["omega_cl_log_sd"])
        volume = fit["estimates"]["volume_l"]
        residual_sd = fit["estimates"]["residual_log_sd"]
        z = (np.log(time_zero.concentration_mg_l) - np.log(time_zero.dose_mg / volume)) / residual_sd
        direct = -.5 * z**2 - np.log(residual_sd) - .5 * np.log(2. * np.pi)
        for cl, omega in [(1., .11), (11., .69)]:
            with self.subTest(cl=cl, omega=omega):
                parameters = Parameters(cl, volume, omega, residual_sd)
                likelihood = subject_log_likelihood(time_zero, parameters, independent=True)
                np.testing.assert_allclose(likelihood, direct, atol=1e-12, rtol=0.)
        self.assertLess(self.report["time_zero_only_design"]["absolute_log_likelihood_difference"], 1e-12)

    def test_predictive_tail_probability_at_last_sample(self):
        parameters = Parameters(**self.report["rich_design"]["estimates"])
        row = self.predictions.loc[self.predictions.time_h.eq(12.)].iloc[0]
        for limit, expected in [(row.pi90_lower_mg_l, .05), (row.pi90_upper_mg_l, .95)]:
            def predictive_cdf_integrand(z):
                clearance = parameters.typical_cl_l_h * np.exp(parameters.omega_cl_log_sd * z)
                log_mean = np.log(row.dose_mg / parameters.volume_l) - clearance / parameters.volume_l * row.time_h
                z_residual = (np.log(limit) - log_mean) / parameters.residual_log_sd
                return ndtr(z_residual) * np.exp(-.5 * z**2) / np.sqrt(2. * np.pi)

            actual, _ = quad(predictive_cdf_integrand, -12., 12., epsabs=1e-11)
            self.assertAlmostEqual(actual, expected, delta=1e-6)


if __name__ == "__main__":
    unittest.main()
