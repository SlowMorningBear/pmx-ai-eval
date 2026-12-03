import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from synthetic_factory.external_pk_validation import (
    IV_60MIN_METRICS,
    IV_MATCH,
    TAIL_MIN_N,
    compare,
    iv_metrics,
    mab_metrics,
    minimum_tail_sample_size,
    nimotuzumab,
    pilot_expansion_gate,
    schnider_propofol_60min,
    tail_decile_joint_probability,
)

ROOT = Path(__file__).resolve().parent.parent


class ExternalPkValidationTest(unittest.TestCase):
    def test_exact_multinomial_tail_gate_is_100(self):
        self.assertEqual(TAIL_MIN_N, 100)
        self.assertEqual(minimum_tail_sample_size(5, 0.10, 0.95), 100)
        self.assertLess(tail_decile_joint_probability(99, 5, 0.10), 0.95)
        self.assertGreaterEqual(tail_decile_joint_probability(100, 5, 0.10), 0.95)
        self.assertLess(tail_decile_joint_probability(20, 5, 0.10), 0.01)

    def test_low_coverage_or_small_n_is_not_passed_as_descriptive(self):
        clinical = {"n_total": 29, "n_evaluable": 19, "p10": 0.002, "p50": 0.003, "p90": 0.004}
        synthetic = {"n_total": 36, "n_evaluable": 36, "p10": 0.4, "p50": 0.5, "p90": 0.6}
        result = compare(clinical, synthetic, "infusion_duration_differs")
        self.assertEqual(result["median_status"], "INSUFFICIENT_SAMPLING_OR_N")
        self.assertTrue(np.isnan(result["synthetic_to_clinical_p50"]))
        self.assertFalse(result["both_tails_n_ge_100"])
        self.assertTrue(np.isnan(result["synthetic_to_clinical_p90_p10_spread"]))

    def test_supported_non_shape_metric_is_descriptive_and_requires_n_100_for_tails(self):
        clinical_99 = {"n_total": 99, "n_evaluable": 99, "p10": 0.01, "p50": 0.02, "p90": 0.03}
        synthetic_100 = {"n_total": 100, "n_evaluable": 100, "p10": 0.6, "p50": 0.7, "p90": 0.8}
        res_99 = compare(clinical_99, synthetic_100, "bolus_carryover_and_drug_class")
        self.assertEqual(res_99["median_status"], "DESCRIPTIVE_COMPARISON")
        self.assertFalse(res_99["both_tails_n_ge_100"])
        self.assertTrue(np.isnan(res_99["synthetic_to_clinical_p90_p10_spread"]))

        clinical_100 = {"n_total": 100, "n_evaluable": 100, "p10": 0.01, "p50": 0.02, "p90": 0.03}
        res_100 = compare(clinical_100, synthetic_100, "bolus_carryover_and_drug_class")
        self.assertEqual(res_100["median_status"], "DESCRIPTIVE_COMPARISON")
        self.assertTrue(res_100["both_tails_n_ge_100"])
        self.assertAlmostEqual(res_100["synthetic_to_clinical_p90_p10_spread"], (0.8 / 0.6) / (0.03 / 0.01))

    def test_mab_retention_is_descriptive(self):
        clinical = {"n_total": 12, "n_evaluable": 12, "p10": 0.08, "p50": 0.22, "p90": 0.46}
        synthetic = {"n_total": 54, "n_evaluable": 54, "p10": 0.23, "p50": 0.30, "p90": 0.43}
        result = compare(clinical, synthetic, "mab_dose_regimen_and_sampling_differ")
        self.assertEqual(result["median_status"], "DESCRIPTIVE_COMPARISON")
        self.assertFalse(result["both_tails_n_ge_100"])

    def test_schnider_deduplication_and_60min_metrics(self):
        studies = pd.DataFrame([
            {"ID": 1, "Dose": "1 + 1.5"},
            {"ID": 2, "Dose": "1 + 3"},
            {"ID": 3, "Dose": "2 + 21"},
            {"ID": 4, "Dose": "2 + 12"},
        ])
        studies = studies.assign(**{
            "Route": "IV", "Infusion duration [min]": "0.33 + 60", "Dose Unit": "mg/kg",
            "Times of Administration": "0 + 60", "Times Unit": "min",
        })
        profiles = pd.DataFrame([
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 59.5, "Avg": 0.1},
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 120.0, "Avg": 2.0},
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 150.0, "Avg": 0.4},
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 180.0, "Avg": 0.2},
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 240.0, "Avg": 0.1},
            {"ID": 1, "Study": "Schnider 1998", "Grouping": "ID1a", "AvgType": "individual", "Time": 300.0, "Avg": 0.05},
            {"ID": 2, "Study": "Schnider 1998", "Grouping": "ID1b", "AvgType": "individual", "Time": 120.0, "Avg": 5.0},
            {"ID": 3, "Study": "Schnider 1998", "Grouping": "ID2a", "AvgType": "individual", "Time": 120.0, "Avg": 5.0},
            {"ID": 4, "Study": "Schnider 1998", "Grouping": "ID2b", "AvgType": "individual", "Time": 120.0, "Avg": 5.0},
        ]).assign(TimeUnit="min")
        df, audit = schnider_propofol_60min({"Studies": studies, "PK-Profiles": profiles})
        self.assertEqual(audit["selected_subjects"], 1)
        self.assertEqual(audit["excluded_sessions_inconsistent_infusion_dose"], ["ID2a"])
        self.assertAlmostEqual(audit["pre_infusion_observed_concentration_over_c_eoi_p50"], 0.05)
        self.assertAlmostEqual(df["c30min_over_c_eoi"].iloc[0], 0.2)
        self.assertAlmostEqual(df["c60min_over_c_eoi"].iloc[0], 0.1)
        self.assertAlmostEqual(df["c120min_over_c_eoi"].iloc[0], 0.05)
        self.assertAlmostEqual(df["c180min_over_c_eoi"].iloc[0], 0.025)

    def test_nimotuzumab_parser_and_mab_metrics(self):
        frame = pd.DataFrame([
            {"ID": 1, "TIME": 0.0, "TAD": 0.0, "EVID": 1, "OCC": 1, "DV": 0.0, "DOS": 100, "AMT": 100, "RATE": 200},
            {"ID": 1, "TIME": 1.0, "TAD": 1.0, "EVID": 0, "OCC": 1, "DV": np.log(50.0), "DOS": 100},
            {"ID": 1, "TIME": 72.0, "TAD": 72.0, "EVID": 0, "OCC": 1, "DV": np.log(25.0), "DOS": 100},
            {"ID": 1, "TIME": 168.0, "TAD": 168.0, "EVID": 0, "OCC": 1, "DV": np.log(10.0), "DOS": 100},
            {"ID": 1, "TIME": 1512.0, "TAD": 1.0, "EVID": 0, "OCC": 10, "DV": np.log(60.0), "DOS": 100},
            {"ID": 1, "TIME": 2016.0, "TAD": 504.0, "EVID": 0, "OCC": 10, "DV": np.log(6.0), "DOS": 100},
        ])
        out, audit = nimotuzumab(frame)
        self.assertEqual(audit["selected_subjects"], 1)
        self.assertAlmostEqual(audit["occ10_over_occ1_cmax_p50"], 1.2)
        self.assertAlmostEqual(out["RICH"]["cmax_per_mg"].iloc[0], 500.0)
        self.assertAlmostEqual(out["RICH"]["c168_over_cmax"].iloc[0], 0.2)
        self.assertTrue(np.isnan(out["RICH"]["auc_0_168_per_mg"].iloc[0]))
        self.assertNotIn("c504_over_cmax", out["RICH"])
        self.assertEqual(audit["occ10_day21_observed_subjects_not_compared"], 1)
        self.assertEqual(audit["first_infusion_hours_median"], .5)

    def test_fixed_window_auc_has_no_extrapolation_and_trims_end(self):
        half_life = 82.
        end = 164.
        c_end = 100. * 2 ** (-end / half_life)
        series = pd.Series(
            [0., 100., c_end, c_end * 2 ** (-16. / half_life)], index=[0., 1., 165., 181.],
        )
        self.assertTrue(np.isnan(mab_metrics(series, 100, "RICH")["auc_0_168_per_mg"]))
        series.loc[179.] = c_end * 2 ** (-14. / half_life)
        wanted_auc = 50. + 100. * (-np.expm1(-167 * np.log(2) / half_life)) / (np.log(2) / half_life)
        self.assertAlmostEqual(mab_metrics(series, 100, "RICH")["auc_0_168_per_mg"], wanted_auc / 100.)
        self.assertTrue(np.isnan(mab_metrics(series.drop(0.), 100, "RICH")["auc_0_168_per_mg"]))
        self.assertTrue(np.isnan(mab_metrics(series, 100, "SPARSE")["auc_0_168_per_mg"]))

    def test_sample_support_alone_does_not_open_expansion_gate(self):
        supported = pd.DataFrame([{
            "both_tails_n_ge_100": True, "external_n_evaluable": 100, "synthetic_n_evaluable": 110,
        }])
        gate = pilot_expansion_gate(supported)
        self.assertEqual(gate["n_comparisons_meeting_tail_gate"], 1)
        self.assertEqual(gate["max_synthetic_evaluable_n"], 110)
        self.assertFalse(gate["pilot_expansion_allowed"])

    def test_committed_v22_artifacts_and_pilot_gate(self):
        base = ROOT / "docs" / "calibration" / "external_v22"
        audit = json.loads((base / "source_audit.json").read_text())
        comparisons = pd.read_csv(base / "comparisons.csv")
        gate = audit["pilot_expansion_gate"]
        self.assertEqual(gate["tail_min_n"], 100)
        self.assertEqual(gate["n_comparisons_total"], len(comparisons))
        self.assertEqual(gate["n_comparisons_meeting_tail_gate"], 0)
        self.assertFalse(gate["pilot_expansion_allowed"])
        self.assertEqual(gate["decision"], "HOLD_AT_3_BASELINE_CASES")
        self.assertEqual(
            set(comparisons["external_source"].unique()),
            {"theophylline", "remifentanil", "schnider_propofol_60min", "nimotuzumab"},
        )
        self.assertFalse(comparisons["both_tails_n_ge_100"].any())


if __name__ == "__main__":
    unittest.main()
