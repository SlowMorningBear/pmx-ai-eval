"""Cross-check the domain evidence against study metrics and source data."""

import json
from pathlib import Path
import unittest

from jsonschema import Draft202012Validator
import numpy as np
import pandas as pd

from synthetic_factory.domain_evidence import domain_evidence, domain_evidence_contract
from synthetic_factory.reference_exposure import assemble_analysis, standardize_records
from synthetic_factory.reference_workflow import calculate_metrics


TASKS = Path(__file__).resolve().parents[1] / "tasks"


class DomainEvidenceTest(unittest.TestCase):
    def evidence(self, task_id):
        task = TASKS / task_id
        plan = json.loads((task / "docs/analysis_plan.json").read_text())
        assignment = pd.read_csv(task / "data/assignment.csv")
        doses = pd.read_csv(task / "data/administration.csv")
        resolution = pd.read_csv(task / "data/sample_adjudication.csv")
        data = standardize_records(pd.read_csv(task / plan["primary_data"], low_memory=False))
        joined, profiles, primary, _ = assemble_analysis(data, assignment, doses, resolution, plan)
        metrics, diagnostics = calculate_metrics(joined, profiles, primary, plan)
        evidence = domain_evidence(joined, profiles, primary, assignment, diagnostics, plan)

        contract = domain_evidence_contract(plan)
        self.assertEqual(evidence.keys(), contract.keys())
        json.dumps(evidence, allow_nan=False)
        for name, spec in contract.items():
            properties = spec["properties"]
            self.assertLessEqual(len(properties), 10)
            rows = evidence[name]
            validator = Draft202012Validator({
                "type": "array", "items": {
                    "type": "object", "properties": properties, "required": list(properties),
                    "additionalProperties": False,
                },
            })
            validator.validate(rows)
            self.assertEqual(len({tuple(row[key] for key in spec["keys"]) for row in rows}), len(rows))
        return evidence, metrics, joined

    def test_covariate_screen_requires_full_design_rank(self):
        n = 12
        weight = np.linspace(50, 95, n)
        renal = np.linspace(80, 100, n) + np.resize([-5, 5], n)
        dose = 120
        profiles = pd.DataFrame({
            "PERIOD": 1, "AMT": dose, "WT": weight, "CRCL": renal,
            "AUC_FIXED": dose * np.exp(4 + .8 * np.log(weight / 70) - .4 * np.log(renal / 90)),
        })
        plan = {"domain": "D2"}
        row = domain_evidence(None, profiles, profiles, None, {}, plan)["covariate_screen_fit"][0]
        self.assertEqual(row["subjects"], n)
        self.assertEqual(row["design_rank"], 3)
        self.assertAlmostEqual(row["crcl_coefficient"], -.4)
        self.assertAlmostEqual(row["weight_coefficient"], .8)
        self.assertAlmostEqual(row["residual_log_rmse"], 0.)
        profiles["CRCL"] = 90
        row = domain_evidence(None, profiles, profiles, None, {}, plan)["covariate_screen_fit"][0]
        self.assertEqual(row["design_rank"], 2)
        self.assertIsNone(row["crcl_coefficient"])
        self.assertIsNone(row["log_weight_crcl_correlation"])

    def test_pd_rows_reproduce_pair_count_change_and_timing(self):
        for task in ("d3_classic_061", "d3_tierc_085"):
            with self.subTest(task=task):
                evidence, metrics, _ = self.evidence(task)
                pairs = evidence["pd_subject_pairs"]
                changes = [row["change_from_baseline"] for row in pairs if row["change_from_baseline"] is not None]
                lags = [row["extremum_minus_tmax_h"] for row in pairs if row["extremum_minus_tmax_h"] is not None]
                self.assertEqual(len(changes), metrics["n_paired_baseline_and_postdose"])
                self.assertAlmostEqual(np.median(changes), metrics["median_change_from_pd_baseline"], places=5)
                self.assertAlmostEqual(np.median(lags), metrics["median_pd_extremum_minus_pk_tmax_h"], places=5)

    def test_organ_and_pediatric_strata_use_distinct_labels(self):
        evidence, metrics, _ = self.evidence("d4_tierb_098")
        strata = {row["stratum"]: row for row in evidence["special_population_exposure"]}
        self.assertEqual(set(strata), {"NORMAL", "MILD", "MODERATE", "SEVERE"})
        self.assertEqual(strata["NORMAL"]["ratio_to_reference"], 1.)
        self.assertEqual(strata["MILD"]["ratio_to_reference"], metrics["mild_to_normal_auc_window_per_mg_ratio"])

        evidence, metrics, _ = self.evidence("d4_tiera_092")
        strata = {row["stratum"]: row for row in evidence["special_population_exposure"]}
        self.assertEqual(strata.pop("ADULT_REF")["evaluable_subjects"], metrics["n_adult_evaluable"])
        self.assertIn("ADOLESCENT", strata)
        self.assertEqual(sum(row["evaluable_subjects"] for row in strata.values()), metrics["n_pediatric_evaluable"])

    def test_ada_evidence_points_to_retained_positive_rows(self):
        evidence, metrics, joined = self.evidence("d6_tierb_142")
        ada = evidence["postbaseline_ada_subjects"]
        source = joined.set_index("SOURCE_ROW")
        for row in ada:
            record = source.loc[row["first_positive_source_row"]]
            self.assertEqual(record["USUBJID"], row["usubjid"])
            self.assertEqual(record["ANALYSIS_COHORT"], row["cohort"])
            self.assertEqual(record["SAMPLE_DISPOSITION"], "RETAIN")
            self.assertEqual(record["ADA_STATUS"], 1)
            self.assertGreater(record["PERIOD"], 1)
        self.assertEqual(sum(row["cohort"] == "RANDOMIZED" for row in ada), metrics["n_observed_postbaseline_ada_subjects"])
        self.assertEqual(sum(row["cohort"] == "EXPLORATORY_LEAD_IN" for row in ada),
                         metrics["n_exploratory_postbaseline_ada_subjects"])
        grouped = evidence["onco_cohort_exposure"]
        cohorts = {row["cohort"] for row in grouped}
        self.assertEqual(cohorts, {"RANDOMIZED", "EXPLORATORY_LEAD_IN"})

    def test_candidate_support_preserves_units_and_exploratory_scaling(self):
        evidence, metrics, _ = self.evidence("d8_tiera_183")
        support = evidence["scenario_dose_support"]
        self.assertEqual([row["dose_level"] for row in support], [7.5, 11., 14.])
        self.assertTrue(all(row["dose_basis"] == "mg/kg" for row in support))
        for i, row in enumerate(support, 1):
            self.assertEqual(row["eligible_subjects"], metrics[f"candidate_{i}_observed_subjects"])

        evidence, _, _ = self.evidence("d8_tierb_186")
        base, unsupported = evidence["scenario_dose_support"]
        self.assertEqual(unsupported["evidence_source"], "UNSUPPORTED_DOSE")
        self.assertFalse(unsupported["meets_attainment_criterion"])
        self.assertEqual(unsupported["eligible_subjects"], 0)
        self.assertEqual(
            base["assigned_subjects"],
            base["missing_window_auc_subjects"] + base["dose_deviation_subjects"] + base["eligible_subjects"],
        )
        sensitivity, = evidence["scenario_scaling_sensitivity"]
        self.assertEqual(sensitivity["dose_level"], unsupported["dose_level"])
        self.assertEqual(sensitivity["base_dose_level"], base["dose_level"])
        self.assertEqual(sensitivity["source_subjects"], base["eligible_subjects"])
