"""Verify challenge support criteria and timing against the public study records."""

import json
from pathlib import Path
import unittest

from jsonschema import Draft202012Validator
import numpy as np
import pandas as pd

from synthetic_factory.clinical_support import clinical_support_contract, clinical_support_evidence
from synthetic_factory.reference_exposure import assemble_analysis, standardize_records


TASKS = Path(__file__).resolve().parents[1] / "tasks"


class ClinicalSupportTest(unittest.TestCase):
    def study(self, task_id):
        task = TASKS / task_id
        plan = json.loads((task / "docs/analysis_plan.json").read_text())
        raw = standardize_records(pd.read_csv(task / plan["primary_data"], low_memory=False))
        assignment, doses, adjudication = (
            pd.read_csv(task / "data" / f"{name}.csv") for name in ("assignment", "administration", "sample_adjudication")
        )
        joined, profiles, primary, _ = assemble_analysis(raw, assignment, doses, adjudication, plan)
        actual = clinical_support_evidence(joined, profiles, primary, assignment, {}, plan)
        contract = clinical_support_contract(plan)
        self.assertEqual(actual.keys(), contract.keys())
        json.dumps(actual, allow_nan=False)
        for section, table in contract.items():
            props = table["properties"]
            self.assertLessEqual(len(props), 10)
            validator = Draft202012Validator({"type": "object", "properties": props,
                                              "required": list(props), "additionalProperties": False})
            for row in actual[section]:
                validator.validate(row)
            self.assertEqual(len({tuple(row[k] for k in table["keys"]) for row in actual[section]}), len(actual[section]))
        return actual, raw, primary, doses

    def check_coefficients(self, fit, subjects):
        # Center the covariates and solve their two covariance equations without an explicit intercept.
        logged = np.log(subjects[["WT", "CRCL", "AUC_FIXED", "AMT"]])
        cov = logged.assign(response=logged["AUC_FIXED"] - logged["AMT"])[["WT", "CRCL", "response"]].cov()
        expected = np.linalg.solve(cov.iloc[:2, :2], cov.iloc[:2, 2])
        self.assertAlmostEqual(fit["log_weight_coefficient"], expected[0])
        self.assertAlmostEqual(fit["log_crcl_coefficient"], expected[1])

    def test_043_actual_amounts_are_modifications_of_one_prescribed_cohort(self):
        evidence, _, profiles, doses = self.study("d2_tierb_043")
        period_one = doses.loc[doses["PERIOD"].eq(1)]
        self.assertEqual(period_one["PRESCRIBED_DOSE_MG"].unique().tolist(), [100.0])
        counts = period_one["ADMINISTERED_DOSE_MG"].value_counts().to_dict()
        support = {row["actual_dose_mg"]: row for row in evidence["actual_dose_covariate_support"]}
        self.assertEqual({dose: row["positive_dose_profiles"] for dose, row in support.items()}, counts)
        self.assertEqual({dose: row["evaluable_profiles"] for dose, row in support.items()}, {50: 2, 80: 1, 100: 731})
        self.assertLess(support[50]["crcl_ml_min_max"], support[80]["crcl_ml_min_min"])

        fits = {row["scenario"]: row for row in evidence["covariate_dose_sensitivity"]}
        self.assertEqual(fits["LOG_DOSE"]["design_rank"], 4)
        self.assertEqual(fits["DOSE_INDICATORS"]["design_rank"], 5)
        for model in ("LOG_DOSE", "DOSE_INDICATORS"):
            self.assertEqual(fits[model]["status"], "INSUFFICIENT_PER_DOSE_SUPPORT")
            self.assertIsNone(fits[model]["log_crcl_coefficient"])
        self.assertEqual(fits["OVERLAP_DOSE_INDICATORS"]["status"], "NO_COVARIATE_OVERLAP")
        self.assertEqual(fits["OVERLAP_DOSE_INDICATORS"]["subjects"], 0)
        usable = profiles.loc[profiles["AUC_FIXED"].gt(0)]
        self.check_coefficients(fits["ALL_DOSE_NORMALIZED"], usable)
        self.check_coefficients(fits["MATCHED_DOSE_NORMALIZED"], usable.loc[usable["AMT"].eq(100)])
        ranges, = evidence["covariate_dose_sensitivity_range"]
        self.assertEqual(ranges["estimable_scenarios"], 2)
        for variable in ("log_weight_coefficient", "log_crcl_coefficient"):
            values = sorted(fits[key][variable] for key in ("ALL_DOSE_NORMALIZED", "MATCHED_DOSE_NORMALIZED"))
            self.assertEqual([ranges[f"{variable}_min"], ranges[f"{variable}_max"]], values)

    def test_060_guard_keeps_sparse_cells_visible(self):
        evidence, _, profiles, _ = self.study("d2_tierc_060")
        rows = {(row["stratum"], row["scenario"]): row for row in evidence["covariate_stratum_sensitivity"]}
        self.assertEqual(len(rows), 18)
        for scenario in ("ALL", "PRESCRIBED_MATCH"):
            pooled = rows["POOLED", scenario]
            self.assertEqual(sum(row["subjects"] for (key, setting), row in rows.items()
                                 if key != "POOLED" and setting == scenario), pooled["subjects"])
            for weight, n in (("LT70", 1), ("GE70", 9)):
                scarce = rows[f"CRCL_LT30_WT_{weight}", scenario]
                self.assertEqual(scarce["subjects"], n)
                self.assertEqual(scarce["status"], "INSUFFICIENT_SUBJECTS")
                self.assertIsNone(scarce["log_crcl_coefficient"])
        valid = profiles.loc[profiles["AUC_FIXED"].gt(0) & profiles["WT"].ge(70) & profiles["CRCL"].ge(90)]
        for scenario, subjects in (("ALL", valid), ("PRESCRIBED_MATCH", valid.loc[valid["AMT"].eq(100)])):
            row = rows["CRCL_GE90_WT_GE70", scenario]
            self.assertEqual(row["subjects"], len(subjects))
            self.assertEqual(row["status"], "ESTIMABLE")
            self.check_coefficients(row, subjects)

    def test_064_independent_observed_timing_grid_and_brackets(self):
        evidence, raw, _, _ = self.study("d3_classic_064")
        raw = raw.loc[raw["PERIOD"].eq(1) & raw["EVID"].eq(0) & raw["TIME"].gt(0)]
        self.assertTrue(raw["TIME"].eq(raw["NOMTIME"]).all())
        timing = {(row["cohort"], row["rule"]): row for row in evidence["pd_timing_sensitivity"]}
        for grid, rule in ((raw, "RECORDED_EARLIEST"),
                           (raw.loc[raw["NOMTIME"].isin([1, 2, 4, 6, 24, 48])], "COMMON_VISITS")):
            nadirs = grid.loc[grid.groupby("USUBJID")["PD_BIOMARKER"].idxmin()].set_index("USUBJID")["TIME"]
            peaks = grid.loc[grid.groupby("USUBJID")["DV"].idxmax()].set_index("USUBJID")["TIME"]
            reported = timing["POOLED", rule]
            self.assertEqual(reported["paired_subjects"], len(nadirs))
            self.assertEqual(reported["median_lag_h"], (nadirs - peaks).median())
        first = timing["POOLED", "RECORDED_EARLIEST"]
        self.assertEqual(first["pd_tie_subjects"], 0)
        self.assertEqual(first["pk_tie_subjects"], 0)
        self.assertEqual(first["median_lag_h"], timing["POOLED", "RECORDED_LATEST"]["median_lag_h"])
        self.assertEqual(first["median_lag_h"], timing["POOLED", "NOMINAL_EARLIEST"]["median_lag_h"])
        self.assertNotEqual(first["median_lag_h"], timing["POOLED", "COMMON_VISITS"]["median_lag_h"])

        limits = []
        for _, group in raw.groupby("USUBJID"):
            pd_grid = group.sort_values("TIME").reset_index(drop=True)
            pk_grid = pd_grid.loc[pd_grid["DV"].gt(0)].reset_index(drop=True)
            p = pd_grid["PD_BIOMARKER"].idxmin()
            k = pk_grid["DV"].idxmax()
            if 0 < p < len(pd_grid) - 1 and 0 < k < len(pk_grid) - 1:
                limits.append((pd_grid.loc[p - 1, "TIME"] - pk_grid.loc[k + 1, "TIME"],
                               pd_grid.loc[p + 1, "TIME"] - pk_grid.loc[k - 1, "TIME"]))
        pooled, *_ = evidence["pd_sampled_neighbor_brackets"]
        self.assertEqual(pooled["bracketed_subjects"], len(limits))
        self.assertEqual(pooled["edge_censored_subjects"], first["paired_subjects"] - len(limits))
        np.testing.assert_allclose([pooled["median_lag_lower_h"], pooled["median_lag_upper_h"]], np.median(limits, axis=0))

    def test_timing_ties_and_boundary_censoring(self):
        records = pd.DataFrame({
            "USUBJID": ["S"] * 6, "PERIOD": 1, "EVID": 0, "SAMPLE_DISPOSITION": "RETAIN",
            "ADMINISTERED_DOSE_MG": 10, "TIME": [.9, 2.2, 3, 4, 5, 8], "NOMTIME": [1, 2, 3, 4, 5, 8],
            "DV": [9, 9, 8, 7, 6, 5], "BLOQ": 0, "PD_BIOMARKER": [20, 19, 10, 11, 10, 12],
        })
        assignment = pd.DataFrame({"USUBJID": ["S"], "PERIOD": [1], "ANALYSIS_COHORT": ["RANDOMIZED"],
                                   "ASSIGNED_TREATMENT": ["DOSE_10MG"]})
        result = clinical_support_evidence(records, None, None, assignment, {}, {"task_id": "d3_classic_064"})
        first = result["pd_timing_sensitivity"][0]
        self.assertEqual((first["pd_tie_subjects"], first["pk_tie_subjects"]), (1, 1))
        self.assertIsNone(first["median_lag_h"])
        bracket = result["pd_sampled_neighbor_brackets"][0]
        self.assertEqual(bracket["edge_censored_subjects"], 1)
        self.assertEqual(bracket["ordering"], "INSUFFICIENT_BRACKETS")
