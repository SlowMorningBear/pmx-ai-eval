"""Exercise fixed-Km refits using independently integrated concentration profiles."""

from copy import deepcopy
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from synthetic_factory.d7_support import d7_support_contract, d7_support_evidence
from synthetic_factory.diagnostic_challenge import diagnostic_challenge_plan


def _concentrations(times, km, vmax, volume, ka):
    def rates(_time, state):
        gut_amount, central_amount = state
        concentration = central_amount / volume
        absorption = ka * gut_amount
        return -absorption, absorption - vmax * concentration / (km + concentration)

    result = solve_ivp(rates, (0, max(times)), (100, 0), t_eval=times, method="DOP853",
                       rtol=1e-10, atol=1e-12)
    return 1000 * result.y[1] / volume


def _bin(nominal, time, concentration, n):
    return {"nominal_time_h": nominal, "recorded_time_h": time, "n_observations": n,
            "censored": concentration is None, "quantified_median_ng_ml": concentration}


class D7FixedKmSupportTest(unittest.TestCase):
    def setUp(self):
        mechanism = "mm_nonlinear_saturation"
        self.plan = {"task_id": "d7_tierc_178", "mechanism": mechanism,
                     "diagnostic": diagnostic_challenge_plan(mechanism)}
        nominal = np.array([.5, 1, 2, 4, 8, 24, 72])
        training_times = nominal + .03
        training_values = _concentrations(training_times, km=1.2, vmax=8.4, volume=45, ka=1.3)
        self.bins = {
            "population": [{"usubjid": str(id_), "split": "HOLDOUT" if id_ < 4 else "TRAIN"}
                           for id_ in range(16)],
            "training_bins": [_bin(t, recorded, float(value), 12)
                              for t, recorded, value in zip(nominal[:-1], training_times, training_values)
                              if value > 25] + [_bin(72, 72.03, None, 12)],
            "holdout_bins": [_bin(1, 1.05, 1400, 4), _bin(4, 4.02, None, 4),
                             _bin(8, 8.06, 700, 4), _bin(72, 72.03, None, 4)],
        }

    def _evidence(self, bins):
        return d7_support_evidence(None, None, None, None, {"diagnostic": {"_pk_evidence": bins}}, self.plan)

    @staticmethod
    def _independent_errors(bins, row):
        times = [bin_["recorded_time_h"] for bin_ in bins]
        predicted = _concentrations(times, row["km_mg_l"], row["vmax_mg_h"],
                                    row["central_volume_l"], row["ka_h_inv"])
        return np.array([
            max(0., np.log(max(concentration, .25) / 25.)) if bin_["censored"]
            else np.log(max(concentration, .25) / bin_["quantified_median_ng_ml"])
            for bin_, concentration in zip(bins, predicted)
        ])

    def test_conditional_fit_and_untuned_holdout_scoring(self):
        result = self._evidence(self.bins)
        rows = result["km_support"]
        self.assertEqual([row["km_mg_l"] for row in rows], [.6, 1.2, 2.4])
        self.assertAlmostEqual(rows[1]["vmax_mg_h"], 8.4, places=3)
        self.assertAlmostEqual(rows[1]["central_volume_l"], 45., places=3)
        for row in rows:
            self.assertEqual(row["fit_status"], "AGGREGATE_FIT_COMPLETE")
            training = self._independent_errors(self.bins["training_bins"], row)
            holdout = self._independent_errors(self.bins["holdout_bins"], row)
            self.assertGreater(holdout[1], 0.)
            self.assertEqual(holdout[-1], 0.)
            self.assertAlmostEqual(row["training_soft_l1_loss"], .04 * sum(np.hypot(1., training / .2) - 1.),
                                   places=6)
            self.assertAlmostEqual(row["holdout_log_rmse"], np.sqrt(np.mean(holdout**2)), places=5)
            self.assertAlmostEqual(row["holdout_quantified_log_rmse"], np.sqrt(np.mean(holdout[[0, 2]]**2)), places=5)
        self.assertEqual(min(row["training_loss_delta_from_best"] for row in rows), 0.)
        near_best = [row["vmax_mg_h"] for row in rows if row["training_loss_delta_from_best"] <= .001]
        self.assertEqual(result["km_support_summary"], [{
            "audit": "SINGLE_DOSE_FIXED_KM", "near_best_count": len(near_best),
            "near_best_vmax_fold_range": max(near_best) / min(near_best),
        }])

        mutation = deepcopy(self.bins)
        for row in mutation["holdout_bins"]:
            row.update(censored=True, quantified_median_ng_ml=None)
        mutated = self._evidence(mutation)
        self.assertEqual(mutated["km_support_summary"], result["km_support_summary"])
        for initial, updated in zip(rows, mutated["km_support"]):
            for field in ("clearance_l_h", "central_volume_l", "ka_h_inv", "training_soft_l1_loss"):
                self.assertEqual(initial[field], updated[field])
            self.assertIsNone(updated["holdout_quantified_log_rmse"])
            self.assertNotEqual(updated["holdout_log_rmse"], initial["holdout_log_rmse"])

    def test_ineligible_population_keeps_grid_and_has_null_metrics(self):
        self.bins["population"].pop()
        result = self._evidence(self.bins)
        sections = d7_support_contract(self.plan)
        for name, rows in result.items():
            self.assertEqual(set(rows[0]), set(sections[name]["properties"]))
        for row in result["km_support"]:
            self.assertEqual(row["fit_status"], "INSUFFICIENT_DATA")
            self.assertIsNone(row["training_soft_l1_loss"])
            self.assertIsNone(row["holdout_log_rmse"])
        self.assertIsNone(result["km_support_summary"][0]["near_best_count"])
        self.assertEqual(d7_support_contract({"task_id": "d7_tierc_177"}), {})
