"""Check that the D7 fixed-dose cohort uses the administration ledger."""

import unittest

import pandas as pd

from synthetic_factory.reference_exposure import assemble_analysis
from synthetic_factory.reference_workflow import calculate_metrics


class D7DoseEligibilityTest(unittest.TestCase):
    def test_actual_period_dose_filters_only_diagnostic_model_cohort(self):
        administrations = pd.DataFrame(
            [(subject, 1, 100.) for subject in ("a", "b", "c", "d")]
            + [("reduced", 1, 50.), ("reduced", 2, 100.), ("near", 1, 99.99)],
            columns=["USUBJID", "PERIOD", "ADMINISTERED_DOSE_MG"],
        ).assign(PRESCRIBED_DOSE_MG=100., DOSE_START_H=0.)
        assignment = administrations[["USUBJID", "PERIOD"]].assign(
            ASSIGNED_TREATMENT="REFERENCE", SEQUENCE="CYCLE", ANALYSIS_COHORT="PK_COHORT",
        )
        subject_periods = administrations[["USUBJID", "PERIOD"]].itertuples(index=False, name=None)
        data = pd.DataFrame(
            [(subject, period, 1., 60., 0) for subject, period in subject_periods]
            + [("reduced", 1, 2., None, 1), ("reduced", 1, 3., None, 1)],
            columns=["USUBJID", "PERIOD", "NOMTIME", "DV", "BLOQ"],
        ).assign(EVID=0, TRT="REFERENCE", WT=70.)
        data["TIME"] = data["NOMTIME"]
        adjudication = pd.DataFrame({
            "USUBJID": ["reduced"], "PERIOD": [1], "NOMTIME": [3.], "DECISION": ["EXCLUDE_SAMPLE"],
        })
        plan = {"domain": "D7", "mechanism": "2cpt_oral_tlag", "regimen": "isolated_dose", "exposure_window_h": 24.}

        joined, profiles, primary, accounting = assemble_analysis(data, assignment, administrations, adjudication, plan)
        metrics, details = calculate_metrics(joined, profiles, primary, plan)

        self.assertEqual(metrics["training_subject_count"], 3)
        self.assertEqual(metrics["holdout_subject_count"], 1)
        self.assertEqual(details["diagnostic"]["period1_postdose_observations"], 7)
        self.assertEqual(details["diagnostic"]["period1_postdose_blq_observations"], 1)
        self.assertEqual(accounting["n_documented_dose_modifications"], 2)
        self.assertEqual(accounting["n_confirmed_samples_excluded"], 1)
        self.assertEqual(accounting["n_primary_evaluable_first_period_cmax"], 6)
