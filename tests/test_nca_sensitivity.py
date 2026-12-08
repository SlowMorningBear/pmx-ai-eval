"""Check the D1 chronology and terminal-window contracts on independent examples."""

import json
import math
import unittest

import jsonschema
import pandas as pd
from pandas.testing import assert_frame_equal

from synthetic_factory.nca_sensitivity import nca_sensitivity_contract, nca_sensitivity_evidence


def _nca_test_samples(observations, **overrides):
    return [
        {
            "USUBJID": "A", "PERIOD": 1, "EVID": 0, "BLOQ": 0,
            "ANALYSIS_COHORT": "PK", "ADMINISTERED_DOSE_MG": 100,
            "SOURCE_ROW": row, "SAMPLE_DISPOSITION": "RETAIN",
            "NOMTIME": nominal, "TIME": time, "DV": value, **overrides,
        }
        for row, (nominal, time, value) in enumerate(observations, 2)
    ]


class NcaSensitivityTest(unittest.TestCase):
    def _evaluate(self, task, samples):
        plan = {"task_id": task, "exposure_window_h": 24, "lloq_ng_ml": .5}
        data = pd.DataFrame(samples)
        before = data.copy(deep=True)
        evidence = nca_sensitivity_evidence(data, None, None, None, None, plan)
        assert_frame_equal(data, before)
        contract = nca_sensitivity_contract(plan)
        self.assertEqual(set(contract), set(evidence))
        for name, rows in evidence.items():
            fields = contract[name]["properties"]
            keys = contract[name]["keys"]
            schema = {"type": "object", "properties": fields, "required": list(fields), "additionalProperties": False}
            for row in rows:
                jsonschema.validate(row, schema)
            self.assertEqual(len(rows), len({tuple(row[key] for key in keys) for row in rows}))
        json.dumps(evidence, allow_nan=False)
        return evidence

    def test_clock_reorders_observed_times_without_reattaching_concentrations_or_imputing_schedule(self):
        samples = _nca_test_samples([
            (0, 0, 0), (1, 1, 100), (2, 6, 80), (4, 4, 30), (6, 5, 20),
            (8, 8, 22), (12, 12, 12), (24, 25, 4),
        ], PERIOD=2)
        samples += _nca_test_samples([(3, 3, 300)], PERIOD=2, SOURCE_ROW=10,
                                     SAMPLE_DISPOSITION="SOURCE_CONFIRMED_EXCLUDE")
        samples += _nca_test_samples([(28, 28, float("nan"))], PERIOD=2, SOURCE_ROW=11, BLOQ=1)
        samples += _nca_test_samples([(1, 1, 50), (2, 2, 25)], USUBJID="UNCHANGED")
        samples += _nca_test_samples([(1, 2, 50), (2, 1, 25)], USUBJID="NO_DOSE", ADMINISTERED_DOSE_MG=0)
        samples += _nca_test_samples([(1, 2, 50), (2, 1, 25)], USUBJID="LEAD_IN",
                                     ANALYSIS_COHORT="EXPLORATORY_LEAD_IN")
        evidence = self._evaluate("d1_tierc_020", samples)
        provenance = evidence["nca_clock_provenance"]
        self.assertEqual([(r["source_row"], r["clock_donor_source_row"], r["nominal_order_h"]) for r in provenance],
                         [(4, 5, 4), (5, 6, 5), (6, 4, 6)])
        self.assertEqual({r["disposition"] for r in provenance}, {"RETAIN_UNRESOLVED"})
        recorded, alternate = evidence["nca_chronology_estimates"]
        self.assertEqual((recorded["period"], recorded["clock"], alternate["clock"]), (2, "RECORDED", "NOMINAL_ORDER"))
        self.assertEqual((recorded["late_peak_h"], recorded["late_peak_ng_ml"], recorded["rebound_ratio"]), (6, 80, 4))
        self.assertEqual(alternate["peak_status"], "NO_BRACKETED_SECOND_PEAK")
        self.assertIsNone(alternate["late_peak_h"])
        recorded_area = 10 / math.log(1.5) + 50 + 2 * 58 / math.log(80 / 22) + 4 * 10 / math.log(22 / 12)
        alternate_area = (50 / math.log(80 / 30) + 10 / math.log(1.5) + 2 * 21
                          + 4 * 10 / math.log(22 / 12))
        self.assertAlmostEqual(recorded["auc4_to_12_h_ng_ml"], recorded_area)
        self.assertAlmostEqual(alternate["auc4_to_12_h_ng_ml"], alternate_area)
        [bounds] = evidence["nca_chronology_bounds"]
        self.assertTrue(bounds["peak_status_changes"])
        self.assertEqual(bounds["n_auc4_to_12_scenarios"], 2)
        self.assertAlmostEqual(bounds["auc4_to_12_lower_h_ng_ml"], min(recorded_area, alternate_area))
        self.assertAlmostEqual(bounds["auc4_to_12_upper_h_ng_ml"], max(recorded_area, alternate_area))

    def test_last_four_window_can_fail_although_last_three_are_reliable(self):
        samples = _nca_test_samples([(0, 0, 0), (1, 1, 128), (2, 2, 8), (3, 3, 16), (4, 4, 8), (5, 5, 4)])
        samples += _nca_test_samples([(6, 6, float("nan"))], SOURCE_ROW=8, BLOQ=1)
        evidence = self._evaluate("d1_tierc_024", samples)
        three, four, three_alternate, four_alternate = evidence["nca_terminal_window_estimates"]
        self.assertEqual(evidence["nca_clock_provenance"], [])
        self.assertEqual(three, {**three_alternate, "clock": "RECORDED"})
        self.assertEqual(four, {**four_alternate, "clock": "RECORDED"})
        self.assertEqual((three["n_points"], three["terminal_start_h"], three["terminal_end_h"]), (3, 3, 5))
        self.assertEqual((four["n_points"], four["terminal_start_h"], four["terminal_end_h"]), (4, 2, 5))
        self.assertEqual(three["fit_status"], "RELIABLE")
        self.assertEqual(four["fit_status"], "POOR_FIT")
        self.assertAlmostEqual(three["slope_log_conc_per_h"], -math.log(2))
        self.assertAlmostEqual(three["r_squared"], 1)
        observed_auc = 64 + 120 / math.log(16) + 12 + 12 / math.log(2)
        expected_total = observed_auc + 4 / math.log(2)
        self.assertAlmostEqual(three["aucinf_h_ng_ml"], expected_total)
        self.assertIsNone(four["aucinf_h_ng_ml"])
        [bounds] = evidence["nca_terminal_window_bounds"]
        self.assertTrue(bounds["recorded_three_reliable"])
        self.assertEqual(bounds["n_eligibility_changes"], 2)
        self.assertEqual(bounds["n_aucinf_scenarios"], 2)
        self.assertAlmostEqual(bounds["aucinf_lower_h_ng_ml"], expected_total)
        self.assertAlmostEqual(bounds["aucinf_upper_h_ng_ml"], expected_total)


if __name__ == "__main__":
    unittest.main()
