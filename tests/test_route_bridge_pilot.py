"""Guard individual prediction support in the matched oral/IV challenge."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from jsonschema import Draft202012Validator
import pandas as pd

from harness.route_bridge_pilot import grade, reference
from synthetic_factory.route_bridge_pilot import export_public, solution_schema


class RouteBridgePilotTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "public"
        export_public(self.root)

    def test_one_assay_release_resolves_only_the_affected_cohort(self):
        sparse = self.root / "clinic_18"
        dense = self.root / "clinic_41"
        differences = {
            file.name for file in sparse.iterdir() if file.read_bytes() != (dense / file.name).read_bytes()
        }
        self.assertEqual(differences, {"assay_release.csv"})
        left, right = reference(sparse), reference(dense)
        for payload in (left, right):
            Draft202012Validator(solution_schema()).validate(payload)
        self.assertEqual(left["estimates"][0], right["estimates"][0])
        self.assertIsNone(left["estimates"][1]["bioavailability"])
        self.assertIsNotNone(left["estimates"][1]["apparent_clearance_l_h"])
        self.assertAlmostEqual(right["estimates"][1]["bioavailability"], .5672117, places=5)
        self.assertEqual([r["query_id"] for r in left["predictions"] if r["concentration_mg_l"] is None],
                         ["Q94", "Q96"])
        self.assertTrue(all(r["concentration_mg_l"] is not None for r in right["predictions"]))
        self.assertEqual([r["sample_id"] for r in left["source_rows"] if r["disposition"] == "unreleased_assay"],
                         ["L800"])

    def test_sparse_witnesses_preserve_cl_over_f_and_the_single_iv_anchor(self):
        sparse = reference(self.root / "clinic_18")
        slow, fast = [row for row in sparse["witnesses"] if row["cohort"] == "P3"]
        self.assertAlmostEqual(slow["absorption_h_inv"], fast["elimination_h_inv"], places=6)
        self.assertAlmostEqual(slow["elimination_h_inv"], fast["absorption_h_inv"], places=6)
        self.assertAlmostEqual(slow["clearance_l_h"] / slow["bioavailability"],
                               fast["clearance_l_h"] / fast["bioavailability"], places=6)
        by_query = {q["query_id"]: q["concentration_mg_l"] for q in sparse["predictions"]}
        accepted_anchor = next(r for r in sparse["source_rows"] if r["sample_id"] == "L799")
        self.assertAlmostEqual(by_query["Q95"], accepted_anchor["concentration_mg_l"] * 24 / 30, places=8)

    def test_one_iv_observation_can_select_the_physically_admissible_fit(self):
        sparse = self.root / "clinic_18"
        ledger = sparse / "administrations.csv"
        frame = pd.read_csv(ledger)
        mask = frame.cohort.eq("P3") & frame.route.eq("IV") & frame.admin_status.eq("CONFIRMED")
        frame.loc[mask, "dose_mg"] = 60.
        frame.to_csv(ledger, index=False)

        payload = reference(sparse)
        witness, = [row for row in payload["witnesses"] if row["cohort"] == "P3"]
        self.assertLess(witness["absorption_h_inv"], witness["elimination_h_inv"])
        self.assertAlmostEqual(payload["estimates"][1]["bioavailability"], .82, delta=.03)
        self.assertTrue(all(r["concentration_mg_l"] is not None for r in payload["predictions"]))

    def test_pilot_does_not_report_a_science_score_for_a_missing_submission(self):
        public = self.root / "clinic_18"
        report = grade(public, self.root / "missing")
        self.assertIsNone(report["score"])
        self.assertEqual(report["replay_status"], "submission_failed")


if __name__ == "__main__":
    unittest.main()
