"""Check the crossover variance audit against an independent fixed-subject fit."""

import json
from pathlib import Path
import unittest

import jsonschema
import numpy as np
import pandas as pd
from scipy.stats import t

from harness.scorers.evidence import _score_rows
from synthetic_factory.crossover_robustness import crossover_robustness_contract, crossover_robustness_evidence
from synthetic_factory.reference_exposure import assemble_analysis, standardize_records


_TASKS = Path(__file__).resolve().parents[1] / "tasks"


def _crossover_source(task_id):
    task = _TASKS / task_id
    plan = json.loads((task / "docs" / "analysis_plan.json").read_text())
    raw = standardize_records(pd.read_csv(task / plan["primary_data"]))
    assignment, administration, adjudication = (
        pd.read_csv(task / "data" / f"{name}.csv")
        for name in ("assignment", "administration", "sample_adjudication")
    )
    joined, _, primary, _ = assemble_analysis(raw, assignment, administration, adjudication, plan)
    return plan, assignment, joined, primary


def _fixed_subject_inference(periods, endpoint, test_treatment):
    subjects = pd.get_dummies(periods["USUBJID"], dtype=float).to_numpy()
    design = np.column_stack((subjects, periods["PERIOD"].eq(2), periods["TRT"].eq(test_treatment)))
    values = np.log(periods[endpoint].to_numpy())
    coefficients, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
    degrees = len(values) - rank
    residual = values - design @ coefficients
    variance = residual @ residual / degrees
    se = np.sqrt(variance * np.linalg.inv(design.T @ design)[-1, -1])
    effect = coefficients[-1]
    radius = t.ppf(.95, degrees) * se
    return degrees, 2 * variance, se, np.exp(effect + np.array([-radius, radius]))


class CrossoverRobustnessTests(unittest.TestCase):
    def assert_matches_contract(self, contract, evidence):
        self.assertEqual(evidence.keys(), contract.keys())
        for name, group in contract.items():
            rows = evidence[name]
            fields = group["properties"]
            schema = {"type": "object", "properties": fields, "required": list(fields),
                      "additionalProperties": False}
            jsonschema.validate(rows, {"type": "array", "items": schema})
            self.assertEqual(len(rows), len({tuple(row[key] for key in group["keys"]) for row in rows}))

    def test_intervals_and_variance_equal_fixed_subject_fit(self):
        for task_id in ("d5_classic_111", "d5_tierb_121", "d5_tierc_128", "d5_tierc_132"):
            with self.subTest(task_id=task_id):
                plan, assignment, joined, primary = _crossover_source(task_id)
                evidence = crossover_robustness_evidence(primary, assignment, plan, joined=joined)
                self.assert_matches_contract(crossover_robustness_contract(plan), evidence)
                eligible = primary.loc[
                    primary["COHORT"].eq("RANDOMIZED") & primary["AMT"].eq(primary["PRESCRIBED_DOSE_MG"])
                    & primary["AUC_FIXED"].gt(0) & primary["AUCLAST"].gt(0) & primary["CMAX"].gt(0)
                ]
                if plan["dose_comparison"] == "BE":
                    eligible = eligible.loc[eligible["PREDOSE"] <= .05 * eligible["CMAX"]]
                observed = eligible.loc[eligible.groupby("USUBJID")["PERIOD"].transform("size").eq(2)]
                for interval in evidence["crossover_interval_audit"]:
                    scenario = interval["scenario"]
                    fit = observed
                    if scenario != "OBSERVED":
                        members = {r["usubjid"] for r in evidence["crossover_sensitivity_pairs"]
                                   if r[f"in_{scenario.lower()}"]}
                        fit = observed.loc[observed["USUBJID"].isin(members)]
                    df, variance, se, bounds = _fixed_subject_inference(fit, interval["endpoint"], plan["test_treatment"])
                    self.assertEqual(interval["n_finite_pairs"], len(fit) // 2)
                    self.assertEqual(interval["residual_df"], df)
                    self.assertAlmostEqual(interval["pooled_log_contrast_variance"], variance)
                    self.assertAlmostEqual(interval["log_treatment_se"], se)
                    np.testing.assert_allclose([interval["ci90_lower"], interval["ci90_upper"]], bounds)

    def test_challenge_membership_and_assignment_denominator_mutation(self):
        for case, pair_counts in ((128, (24, 23, 23, 22)), (132, (23, 21, 22, 20))):
            with self.subTest(case=case):
                plan, assignment, joined, primary = _crossover_source(f"d5_tierc_{case}")
                evidence = crossover_robustness_evidence(primary, assignment, plan, joined=joined)
                pairs = evidence["crossover_sensitivity_pairs"]
                self.assertEqual(len(pairs), 29)
                self.assertEqual(tuple(sum(row[key] for row in pairs) for key in (
                    "in_observed", "in_no_order_inversions", "in_no_elevated_predose", "in_neither_flag",
                )), pair_counts)

                reference = [row for row in evidence["crossover_interval_audit"] if row["scenario"] == "OBSERVED"]
                counts = [row["n_randomized"] for row in evidence["crossover_sequence_summary"]
                          if row["scenario"] == "OBSERVED" and row["endpoint"] == "AUCLAST"]
                mutated = [
                    {**row, "log_treatment_se": float(np.sqrt(row["pooled_log_contrast_variance"]
                                                              * sum(1 / count for count in counts)) / 2)}
                    for row in reference
                ]
                group = {**crossover_robustness_contract(plan)["crossover_interval_audit"],
                         "id": "crossover_interval_audit", "rows": reference}
                self.assertEqual(_score_rows(group, reference)[0], 1)
                credit, report = _score_rows(group, mutated)
                self.assertEqual(credit, 0)
                self.assertEqual(report["field_mismatch_counts"], {"log_treatment_se": 2})

    def test_unobserved_or_nonfinite_endpoints_remove_the_complete_pair(self):
        plan, assignment, joined, primary = _crossover_source("d5_classic_111")
        missing = primary.iloc[0]["USUBJID"]
        invalid = primary.loc[primary["USUBJID"].ne(missing), "USUBJID"].iloc[0]
        primary = primary.loc[~(primary["USUBJID"].eq(missing) & primary["PERIOD"].eq(2))].copy()
        primary.loc[primary["USUBJID"].eq(invalid) & primary["PERIOD"].eq(2), "CMAX"] = np.inf
        evidence = crossover_robustness_evidence(primary, assignment, plan, joined=joined)
        self.assertEqual({row["n_finite_pairs"] for row in evidence["crossover_interval_audit"]}, {30})
        for endpoint in ("AUCLAST", "CMAX"):
            summaries = [row for row in evidence["crossover_sequence_summary"] if row["endpoint"] == endpoint]
            self.assertEqual(sum(row["n_randomized"] for row in summaries), 32)
            self.assertEqual(sum(row["n_finite_pairs"] for row in summaries), 30)


if __name__ == "__main__":
    unittest.main()
