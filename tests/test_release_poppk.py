"""Validation of the release oral PopPK substudies and private holdout separation."""

from io import StringIO
import json
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal
from scipy.integrate import quad, solve_ivp
from scipy.special import roots_legendre
from scipy.stats import norm

from synthetic_factory.release_poppk import (
    _POPPK_CASES,
    _poppk_concentration,
    _poppk_marginal,
    _poppk_prepare,
    _poppk_profile_arrays,
    build_poppk_substudy,
    evaluate_poppk_substudy,
)


_COVARIATE = {
    "cl_over_f_l_h": 6.3, "v_over_f_l": 38., "ka_h_inv": 1.24,
    "weight_exponent": .72, "renal_exponent": .47,
    "eta_cl_log_sd": .21, "residual_log_sd": .105,
}
_LAG = {
    "cl_over_f_l_h": 5.8, "vc_over_f_l": 22., "vp_over_f_l": 29., "q_over_f_l_h": 5.8,
    "ka_h_inv": 1.42, "lag_h": .54, "eta_cl_log_sd": .21, "residual_log_sd": .105,
}


class ReleasePoppkTests(unittest.TestCase):
    def test_oral_two_compartment_curve_matches_amount_odes(self):
        p = _LAG
        dose, eta = 100., .18
        time = np.array([.2, .54, .55, .72, 1.9, 9., 27., 40.])
        elapsed = time[time > p["lag_h"]] - p["lag_h"]
        ka = p["ka_h_inv"]
        cl = p["cl_over_f_l_h"] * np.exp(eta)

        def rhs(_, state):
            depot, central, peripheral = state
            central_conc, peripheral_conc = central / p["vc_over_f_l"], peripheral / p["vp_over_f_l"]
            exchange = p["q_over_f_l_h"] * (central_conc - peripheral_conc)
            return [-ka * depot, ka * depot - cl * central_conc - exchange, exchange]

        solution = solve_ivp(rhs, [0., elapsed[-1]], [dose, 0., 0.], t_eval=elapsed, atol=1e-11, rtol=1e-11)
        expected = np.r_[0., 0., solution.y[1] / p["vc_over_f_l"]]
        actual = _poppk_concentration(p, dose, time, 70., 90., eta, False)
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-11)

    def test_joint_subject_marginal_matches_direct_integration_with_censoring(self):
        plan, tables = build_poppk_substudy("d2_tiera_036", "A")
        observations, _ = _poppk_prepare(plan, tables, "primary")
        censored_subject = observations.loc[observations.blq, "subject_id"].iloc[0]
        profile = observations.loc[observations.subject_id.eq(censored_subject)]
        p = _COVARIATE

        def log_density(z):
            eta = z * p["eta_cl_log_sd"]
            total = norm.logpdf(z)
            for sample in profile.itertuples(index=False):
                c = _poppk_concentration(p, sample.dose, sample.time, sample.weight, sample.renal, eta, True)
                location = np.log(c + plan["analysis"]["assay_floor_mg_l"])
                if sample.blq:
                    total += norm.logcdf(np.log(sample.lloq), loc=location, scale=p["residual_log_sd"])
                else:
                    total += norm.logpdf(np.log(sample.conc), loc=location, scale=p["residual_log_sd"])
            return total

        offset = max(map(log_density, np.linspace(-9., 9., 49)))
        integral, _ = quad(lambda z: np.exp(log_density(z) - offset), -11., 11., epsabs=1e-10)
        actual = _poppk_marginal(plan, _poppk_profile_arrays(profile), p, roots_legendre(56))[0]
        self.assertAlmostEqual(actual, np.log(integral) + offset, places=7)

    def test_all_six_source_contracts_support_distinct_subject_holdouts(self):
        for task, (family, tier) in _POPPK_CASES.items():
            with self.subTest(task=task):
                plan, tables = build_poppk_substudy(task, tier)
                self.assertEqual(plan["family"], family)
                self.assertEqual(set(plan["source_files"]), set(tables))
                for filename, frame in tables.items():
                    buffer = StringIO()
                    frame.to_csv(buffer, index=False, float_format="%.17g")
                    tables[filename] = pd.read_csv(StringIO(buffer.getvalue()))
                primary, audit = _poppk_prepare(plan, tables, "primary")
                split_sets = primary.groupby("partition").subject_id.apply(set)
                self.assertTrue(split_sets["train"])
                self.assertTrue(split_sets["holdout"])
                self.assertFalse(split_sets["train"] & split_sets["holdout"])
                self.assertTrue(primary.loc[primary.partition.eq("train")].blq.any())
                if tier == "A":
                    self.assertEqual(audit, [])
                else:
                    self.assertTrue(any(code == "MISSING_ASSAY_RESULT" for _, code, _ in audit))
                    self.assertTrue(any(code == "EXCLUDED_ASSAY_REVIEW_FAILURE" for _, code, _ in audit))
                if tier == "C":
                    alternate, clock_audit = _poppk_prepare(plan, tables, "alternate")
                    self.assertEqual(set(primary.sample_id), set(alternate.sample_id))
                    self.assertTrue(any(code == "APPLIED_ALTERNATE_CLOCK" for _, code, _ in clock_audit))
                    self.assertFalse(primary.set_index("sample_id").time.equals(alternate.set_index("sample_id").time))
                if tier in {"B", "C"}:
                    subjects, *_ = tables.values()
                    subjects.loc[subjects.index[0], "dose_unit"] = "unknown"
                    with self.assertRaisesRegex(ValueError, "PopPK dose unit"):
                        _poppk_prepare(plan, tables, "primary")

    def test_predictions_do_not_update_against_held_out_concentrations(self):
        plan, tables = build_poppk_substudy("d2_tierc_056", "C")
        changed = {name: frame.copy() for name, frame in tables.items()}
        registry = changed["poppk_subjects.csv"]
        ids = set(registry.loc[registry.partition.eq("holdout"), "subject_id"])
        samples = changed["poppk_samples.csv"]
        samples.loc[samples.subject_id.isin(ids) & samples.assay_status.eq("Q"), "concentration_value"] *= 1.12
        trained = []

        def capture(_, design):
            trained.append(design.copy())
            return _COVARIATE, {}, {}, "MODEL_FITTED", "NOT_AVAILABLE"

        with patch("synthetic_factory.release_poppk._poppk_fit", side_effect=capture):
            original = evaluate_poppk_substudy(plan, tables)
            perturbed = evaluate_poppk_substudy(plan, changed)
        assert_frame_equal(trained[0], trained[2])
        assert_frame_equal(trained[1], trained[3])

        def sample_predictions(run):
            return [row for row in run["model_prediction"] if row["stratum"].startswith("sample:")]

        self.assertEqual(sample_predictions(original), sample_predictions(perturbed))
        self.assertNotEqual(original["model_prediction"], perturbed["model_prediction"])

    def test_insufficient_design_reports_null_estimates(self):
        plan, tables = build_poppk_substudy("d2_tiera_037", "A")
        plan["analysis"]["training_support"]["minimum_subjects"] = 200
        result = evaluate_poppk_substudy(plan, tables)
        scope = {row["item"]: row for row in result["model_scope"]}
        fit = {row["term"]: row for row in result["model_fit"]}
        self.assertEqual(scope["fit_status"]["code"], "INSUFFICIENT_TRAINING_DESIGN")
        self.assertIsNone(fit["cl_over_f_l_h"]["estimate"])
        self.assertEqual(fit["vp_over_f_l"]["estimate"], 29.)
        self.assertIsNone(fit["vp_over_f_l"]["standard_error"])

    def test_delayed_absorption_fit_recovers_distribution_and_lag(self):
        plan, tables = build_poppk_substudy("d2_tiera_037", "A")
        result = evaluate_poppk_substudy(plan, tables)
        json.dumps(result, allow_nan=False)
        fit = {row["term"]: row for row in result["model_fit"]}
        scope = {row["item"]: row["code"] for row in result["model_scope"]}
        self.assertEqual(scope["fit_status"], "MODEL_FITTED")
        self.assertEqual(scope["observed_information"], "INTERIOR_POSITIVE_INFORMATION")
        self.assertAlmostEqual(fit["lag_h"]["estimate"], _LAG["lag_h"], delta=.035)
        self.assertAlmostEqual(fit["q_over_f_l_h"]["estimate"], _LAG["q_over_f_l_h"], delta=1.5)
        self.assertGreater(fit["eta_cl_log_sd"]["estimate"], .1)
        self.assertGreater(fit["lag_h"]["standard_error"], 0.)
        self.assertLess(fit["integration_max_abs_subject_loglik_error"]["estimate"], 1e-6)
        self.assertAlmostEqual(fit["start_1_negative_log_likelihood"]["estimate"],
                               fit["start_2_negative_log_likelihood"]["estimate"], places=4)


if __name__ == "__main__":
    unittest.main()
