"""Confirm the decision-sensitivity contracts against the delivered study records."""

import copy
import json
from pathlib import Path
import unittest

from jsonschema import Draft202012Validator
import pandas as pd

from harness.scorers.evidence import _score_rows
from synthetic_factory.decision_sensitivity import decision_sensitivity_contract, decision_sensitivity_evidence
from synthetic_factory.reference_exposure import assemble_analysis, standardize_records
from synthetic_factory.reference_workflow import calculate_metrics


TASKS = Path(__file__).resolve().parents[1] / "tasks"


class DecisionSensitivityTest(unittest.TestCase):
    def evidence(self, task_id):
        task = TASKS / task_id
        plan = json.loads((task / "docs/analysis_plan.json").read_text())
        assignment = pd.read_csv(task / "data/assignment.csv")
        doses = pd.read_csv(task / "data/administration.csv")
        resolution = pd.read_csv(task / "data/sample_adjudication.csv")
        records = standardize_records(pd.read_csv(task / plan["primary_data"], low_memory=False))
        joined, profiles, primary, _ = assemble_analysis(records, assignment, doses, resolution, plan)
        metrics, diagnostics = calculate_metrics(joined, profiles, primary, plan)
        evidence = decision_sensitivity_evidence(joined, profiles, primary, assignment, diagnostics, plan)
        contract = decision_sensitivity_contract(plan)
        self.assertEqual(evidence.keys(), contract.keys())
        json.dumps(evidence, allow_nan=False)
        for name, spec in contract.items():
            fields = spec["properties"]
            Draft202012Validator({
                "type": "array", "items": {
                    "type": "object", "properties": fields, "required": list(fields), "additionalProperties": False,
                },
            }).validate(evidence[name])
        return metrics, evidence, contract

    def test_missing_renal_auc_in_both_strata_widens_the_ratio(self):
        metrics, evidence, _ = self.evidence("d4_tierc_108")
        severe = next(row for row in evidence["renal_missingness_bounds"] if row["stratum"] == "SEVERE")
        self.assertEqual(severe["missing_auc_subjects"], 3)
        self.assertEqual(severe["reference_missing_auc_subjects"], 0)
        self.assertAlmostEqual(severe["ratio_upper"] / severe["ratio_lower"], 2 ** .6)

        metrics, evidence, _ = self.evidence("d4_tierc_110")
        mild, moderate, severe = evidence["renal_missingness_bounds"]
        self.assertEqual(mild["direction_stability"], "EQUALITY_WITHIN_BOUNDS")
        self.assertEqual(severe["reference_missing_auc_subjects"], 1)
        self.assertEqual(severe["missing_auc_subjects"], 2)
        self.assertAlmostEqual(severe["ratio_upper"] / severe["ratio_lower"], 2 ** .6)
        self.assertAlmostEqual(
            (severe["ratio_upper"] * severe["ratio_lower"]) ** .5,
            metrics["severe_to_normal_auc_window_per_mg_ratio"],
            places=6,
        )
        for row in (mild, moderate, severe):
            self.assertEqual(row["clinical_decision_scope"], metrics["dose_decision"])

    def test_pessimistic_joint_scenario_removes_observed_exercise_dose(self):
        metrics, evidence, contract = self.evidence("d8_tierc_199")
        highest_dose = evidence["attainment_joint_bounds"][-1]
        self.assertGreater(highest_dose["pessimistic_attainment_pct"], 90)
        self.assertLess(highest_dose["pessimistic_exact_lower_pct"], 90)
        decision, = evidence["attainment_decision_stability"]
        self.assertEqual(decision["primary_selected_dose"], metrics["selected_scenario_dose"])
        self.assertEqual(decision["optimistic_selected_dose"], metrics["selected_scenario_dose"])
        self.assertIsNone(decision["pessimistic_selected_dose"])
        self.assertEqual(decision["decision_stability"], "SENSITIVE_TO_ASSUMPTIONS")

        name = "attainment_decision_stability"
        group = {"id": name, "rows": evidence[name], **contract[name]}
        altered = copy.deepcopy(evidence[name])
        altered[0]["decision_stability"] = "STABLE_SUPPORTED_DOSE"
        self.assertEqual(_score_rows(group, evidence[name])[0], 1)
        self.assertEqual(_score_rows(group, altered)[0], 0)

    def test_candidate_without_an_assigned_cohort_keeps_null_bounds(self):
        metrics, evidence, _ = self.evidence("d8_tierc_200")
        observed, unassigned = evidence["attainment_joint_bounds"]
        self.assertEqual(observed["dose_matched_subjects"], 746)
        self.assertEqual(observed["missing_auc_subjects"], 114)
        self.assertEqual(unassigned["dose_level"], 150.)
        self.assertEqual(unassigned["direct_support"], "NO_ASSIGNED_COHORT")
        for bound in ("pessimistic", "optimistic"):
            self.assertIsNone(unassigned[f"{bound}_attainment_pct"])
            self.assertIsNone(unassigned[f"{bound}_exact_lower_pct"])
        decision, = evidence["attainment_decision_stability"]
        self.assertIsNone(metrics["selected_scenario_dose"])
        self.assertIsNone(decision["optimistic_selected_dose"])
        self.assertEqual(decision["decision_stability"], "STABLE_NO_SUPPORTED_DOSE")
