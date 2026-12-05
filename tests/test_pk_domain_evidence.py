"""Verify keyed evidence against the prespecified PK analysis rules."""

import json
from hashlib import sha256
import unittest
from unittest.mock import patch

import jsonschema
import numpy as np
import pandas as pd
from scipy.stats import t

from synthetic_factory.diagnostic_challenge import evaluate_diagnostic_challenge
from synthetic_factory.pk_domain_evidence import pk_evidence, pk_evidence_contract
from synthetic_factory.reference_exposure import summarize_exposure
from synthetic_factory.reference_workflow import _crossover_summary


class PkDomainEvidenceTest(unittest.TestCase):
    def assert_contract(self, plan, evidence):
        contract = pk_evidence_contract(plan)
        self.assertEqual(set(contract), set(evidence))
        for name, table in contract.items():
            fields = table["properties"]
            schema = {"type": "array", "items": {"type": "object", "properties": fields,
                                                "required": list(fields), "additionalProperties": False}}
            rows = evidence[name]
            jsonschema.validate(rows, schema)
            self.assertEqual(len(rows), len({tuple(row[key] for key in table["keys"]) for row in rows}))
        json.dumps(evidence, allow_nan=False)

    def test_nca_keeps_endpoint_populations_and_uses_retained_terminal_samples(self):
        plan = {"domain": "D1", "exposure_window_h": 8}
        samples = {
            "A": [(1, 100), (4, 50), (8, 20), (12, 9), (12, 11), (16, 5)],
            "B": [(1, 75), (4, 9)],
            "C": [(1, 95), (4, 50), (8, 20), (12, 10), (16, 5)],
            "D": [],
            "E": [(1, 100), (4, 5), (8, 10), (12, 20), (16, 40)],
            "F": [(1, 100), (4, 94), (8, 89), (12, 85), (16, 81)],
        }
        joined = pd.DataFrame([
            {"USUBJID": subject, "PERIOD": 1, "TIME": time, "DV": value, "BLOQ": 0, "SAMPLE_DISPOSITION": "RETAIN"}
            for subject, observations in samples.items() for time, value in observations
        ] + [{"USUBJID": "A", "PERIOD": 1, "TIME": 24, "DV": 140, "BLOQ": 0,
              "SAMPLE_DISPOSITION": "SOURCE_CONFIRMED_EXCLUDE"}])
        profiles = pd.DataFrame([
            {"USUBJID": subject, "PERIOD": 1, "AMT": 100, **summarize_exposure(group, 8, False)}
            for subject, group in joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN")].groupby("USUBJID")
        ])
        primary = profiles.loc[profiles["USUBJID"].ne("C")]
        assignment = pd.DataFrame({"USUBJID": list(samples), "PERIOD": 1})
        evidence = pk_evidence(joined, profiles, primary, assignment, {}, plan)
        self.assert_contract(plan, evidence)
        a, b, c, d, e, f = evidence["population"]
        self.assertTrue(a["aucinf_reliable"])
        self.assertTrue(b["auclast_eligible"])
        self.assertFalse(b["auc_window_eligible"])
        self.assertFalse(c["cmax_eligible"])
        self.assertFalse(d["in_primary_population"])
        self.assertFalse(e["aucinf_reliable"])
        self.assertFalse(f["aucinf_reliable"])
        self.assertEqual(evidence["subject_exposure"][2]["cmax_ng_ml"], 95)
        self.assertIsNone(evidence["subject_exposure"][3]["auclast_h_ng_ml"])
        terminal = evidence["terminal_diagnostics"][0]
        self.assertEqual(terminal["tmax_h"], 1)
        self.assertEqual(terminal["last_auc_time_h"], 16)
        self.assertEqual(terminal["n_terminal_points"], 3)
        self.assertAlmostEqual(terminal["terminal_r_squared"], 1)
        self.assertAlmostEqual(terminal["lambda_z_per_h"], np.log(2) / 4)
        self.assertAlmostEqual(evidence["terminal_diagnostics"][4]["terminal_r_squared"], 1)
        self.assertIsNone(evidence["terminal_diagnostics"][4]["lambda_z_per_h"])
        self.assertGreater(evidence["terminal_diagnostics"][5]["extrapolated_fraction"], .2)

    def test_crossover_respects_ddi_and_be_pair_rules_and_uncertainty(self):
        plan = {"domain": "D5", "dose_comparison": "DDI", "reference_treatment": "ALONE", "test_treatment": "WITH"}
        rows = []
        for usubjid, seq, ratio in [("A", "RT", 2.), ("B", "RT", 2.2), ("C", "TR", 1.4), ("D", "TR", 1.6)]:
            for period, role in enumerate(seq, 1):
                rows.append({
                    "USUBJID": usubjid, "PERIOD": period, "SEQUENCE": seq, "COHORT": "RANDOMIZED",
                    "TRT": "WITH" if role == "T" else "ALONE", "AMT": 100, "PRESCRIBED_DOSE_MG": 100,
                    "PREDOSE": 12 if usubjid == "A" and period == 1 else 0,
                    "AUCLAST": 100 * ratio if role == "T" else 100, "AUC_FIXED": 95, "CMAX": 100,
                })
        profiles = pd.DataFrame(rows)
        assignment = profiles.rename(columns={"COHORT": "ANALYSIS_COHORT"})
        metrics, diagnostics = _crossover_summary(profiles, plan)
        evidence = pk_evidence(None, profiles, profiles, assignment, diagnostics, plan)
        self.assert_contract(plan, evidence)
        self.assertEqual(metrics["decision"], "EXPOSURE_RATIOS_ONLY")
        self.assertEqual(evidence["subject_exposure"][0]["treatment_role"], "R")
        self.assertEqual(evidence["subject_exposure"][1]["treatment_role"], "T")
        self.assertTrue(evidence["population"][0]["included_in_primary_pairs"])
        auc = evidence["crossover_model"][0]
        logs = np.log([[2, 2.2], [1.4, 1.6]])
        variance = ((logs - logs.mean(axis=1, keepdims=True)) ** 2).sum() / 2
        effect = logs.mean()
        critical = t.ppf(.95, 2) * np.sqrt(variance) / 2
        self.assertEqual(auc["residual_df"], 2)
        self.assertAlmostEqual(auc["gmr"], np.exp(effect))
        self.assertAlmostEqual(auc["ci90_lower"], np.exp(effect - critical))
        self.assertAlmostEqual(auc["ci90_upper"], np.exp(effect + critical))
        self.assertAlmostEqual(auc["period2_vs_period1_ratio"], np.exp(np.diff(logs.mean(axis=1))[0] / -2))
        self.assertAlmostEqual(auc["within_subject_cv"], np.sqrt(np.expm1(variance / 2)))

        be = {**plan, "dose_comparison": "BE"}
        metrics, diagnostics = _crossover_summary(profiles, be)
        evidence = pk_evidence(None, profiles, profiles, assignment, diagnostics, be)
        self.assert_contract(be, evidence)
        self.assertEqual(metrics["decision"], "INSUFFICIENT_PAIRED_EVIDENCE")
        self.assertFalse(evidence["population"][0]["period_1_eligible"])
        self.assertTrue(evidence["population"][0]["period_2_eligible"])
        self.assertFalse(evidence["population"][0]["included_in_primary_pairs"])
        self.assertEqual(evidence["crossover_model"][0]["n_rt"], 1)
        self.assertIsNone(evidence["crossover_model"][0]["ci90_lower"])

    def test_diagnostic_split_and_signed_residuals_come_from_same_fit(self):
        mechanism = "auto_induction_td_cl"
        plan = {"domain": "D7", "mechanism": mechanism}
        subjects = [f"P{i:02}" for i in range(20)]
        holdout = set(sorted(subjects, key=lambda s: sha256(s.encode()).digest())[:5])
        rows = []
        for subject in [*subjects, "WRONG_DOSE"]:
            base = {"USUBJID": subject, "PERIOD": 1, "WT": 70}
            rows.append({**base, "EVID": 1, "TIME": 0., "NOMTIME": 0., "BLOQ": 0, "DV": np.nan,
                         "AMT": 80 if subject == "WRONG_DOSE" else 100})
            for time, concentration in [(1., 900), (4., 640), (8., 330), (16., 110), (24., 0)]:
                rows.append({**base, "EVID": 0, "TIME": time, "NOMTIME": time, "AMT": 0,
                             "BLOQ": int(concentration == 0), "DV": concentration * (2 if subject in holdout else 1)})
        data = pd.DataFrame(rows)
        fit = evaluate_diagnostic_challenge(data, mechanism, include_evidence=True)
        evidence = pk_evidence(None, None, None, None, {"diagnostic": fit}, plan)
        self.assert_contract(plan, evidence)
        self.assertEqual(fit["fit_status"], "AGGREGATE_FIT_COMPLETE")
        self.assertEqual({r["usubjid"] for r in evidence["population"] if r["split"] == "HOLDOUT"}, holdout)
        self.assertEqual(len(evidence["population"]), 20)
        self.assertEqual(evidence["training_bins"][0]["n_observations"], 15)
        self.assertTrue(evidence["training_bins"][-1]["censored"])
        self.assertIsNone(evidence["training_bins"][-1]["quantified_median_ng_ml"])
        self.assertTrue(all(row["candidate_log_residual"] < 0 for row in evidence["holdout_bins"] if not row["censored"]))
        self.assertEqual(evidence["residual_direction"][0]["direction"], "ALL_UNDERPREDICTED")
        self.assertAlmostEqual(
            np.sqrt(np.mean([row["candidate_log_residual"] ** 2 for row in evidence["holdout_bins"]])),
            fit["heldout_candidate_log_rmse"],
        )
        self.assertEqual(
            {key: value for key, value in fit.items() if key != "_pk_evidence"},
            evaluate_diagnostic_challenge(data, mechanism),
        )

    def test_diagnostic_retains_bins_and_null_residuals_when_fit_unavailable(self):
        plan = {"domain": "D7", "mechanism": "auto_induction_td_cl"}
        rows = [
            {"USUBJID": str(subject), "PERIOD": 1, "WT": 70, "TIME": time, "NOMTIME": time,
             "EVID": int(not time), "AMT": 100 if not time else 0, "DV": 100 if time else np.nan, "BLOQ": 0}
            for subject in range(16) for time in range(4)
        ]
        data = pd.DataFrame(rows)
        with patch("synthetic_factory.diagnostic_challenge._d7_fit", return_value=None):
            stopped = evaluate_diagnostic_challenge(data, plan["mechanism"], include_evidence=True)
        short = evaluate_diagnostic_challenge(data.loc[data["USUBJID"].ne("15")], plan["mechanism"], include_evidence=True)
        self.assertEqual(stopped["fit_status"], "OPTIMIZER_DID_NOT_COMPLETE")
        self.assertEqual(short["fit_status"], "INSUFFICIENT_DATA")
        for diagnostic in (stopped, short):
            evidence = pk_evidence(None, None, None, None, {"diagnostic": diagnostic}, plan)
            self.assert_contract(plan, evidence)
            self.assertEqual(len(evidence["training_bins"]), 3)
            self.assertEqual(len(evidence["holdout_bins"]), 3)
            self.assertTrue(all(row["candidate_log_residual"] is None for row in evidence["holdout_bins"]))
            self.assertEqual(evidence["residual_direction"][0]["direction"], "NOT_EVALUABLE")


if __name__ == "__main__":
    unittest.main()
