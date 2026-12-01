"""Regression tests for unresolved PK rows and their evidence contract."""

from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

import pandas as pd

from harness.cli import init_task_workspace
from harness.scorers.tail_review import score_tail_review
from synthetic_factory.defect_injectors.retained_tail_issues import RAW_COLUMNS, inject_retained_tail_issues
from synthetic_factory.tail_review import review_pk_tails


def _profile(subject, concentrations, times=(0, 1, 2, 4, 8, 12, 24)):
    return pd.DataFrame({
        "USUBJID": subject, "ID": int(subject[1:]), "PERIOD": 1,
        "NOMTIME": [0., 1., 2., 4., 8., 12., 24.], "TIME": list(map(float, times)),
        "EVID": 0, "BLOQ": 0, "DV": list(map(float, concentrations)),
    })


class TestRetainedPkReview(unittest.TestCase):
    def test_rise_and_reversed_time_keep_primary_values(self):
        data = pd.concat([
            _profile("S1", [0, 110, 70, 35, 56, 14, 6]),
            _profile("S2", [0, 120, 72, 35, 24, 11, 5], times=(0, 1, 2, 4, 12, 8, 24)),
        ], ignore_index=True)
        snapshot = data.copy(deep=True)
        review = review_pk_tails(data, .5)
        self.assertEqual(
            {(x["usubjid"], x["signal"], x["earlier_nominal_h"], x["later_nominal_h"]) for x in review["findings"]},
            {("S1", "POST_PEAK_RISE", 4., 8.), ("S2", "SAMPLE_ORDER_INVERSION", 8., 12.),
             ("S2", "POST_PEAK_RISE", 12., 8.)},
        )
        self.assertEqual(review["sensitivity"]["n_profiles"], 2)
        self.assertLess(review["sensitivity"]["capped_tail_auc_gmean_h_ng_ml"],
                        review["sensitivity"]["observed_tail_auc_gmean_h_ng_ml"])
        pd.testing.assert_frame_equal(data, snapshot)

        perfect, _ = score_tail_review(review, review, set(), [{"usubjid": "S1"}])
        self.assertEqual(perfect, 12.0)
        flagged_for_deletion, _ = score_tail_review(review, review, {"S1"}, [{"usubjid": "S1"}])
        self.assertLessEqual(flagged_for_deletion, 4.0)
        wrong = deepcopy(review)
        wrong["findings"][0]["later_nominal_h"] += 1
        wrong["sensitivity"]["n_profiles"] += 1
        scored, detail = score_tail_review(review, wrong, set(), [])
        self.assertLess(scored, 12.0)
        self.assertEqual(detail["correct_location_and_disposition_count"], 2)
        self.assertFalse(detail["sensitivity_checks"]["n_profiles"])

    def test_injection_reproducible_preserves_records_and_censoring(self):
        data = pd.concat([
            _profile(f"S{i}", [0, 110, 70, 46, 30, 14, 4])
            for i in range(1, 121)
        ], ignore_index=True)
        raw = data.rename(columns={v: k for k, v in RAW_COLUMNS.items()})
        raw["CONC_ng_mL"] = raw["CONC_ng_mL"].map(lambda x: f"{x:.3f}")
        excluded = [{"usubjid": "S5"}]
        n = {}
        for tier, table in (("B", data), ("C", raw)):
            args = dict(tier=tier, seed=202601, lloq=.5, reconciliation_manifest=excluded)
            changed, manifest = inject_retained_tail_issues(table, **args)
            again, another_manifest = inject_retained_tail_issues(table, **args)
            pd.testing.assert_frame_equal(changed, again)
            self.assertEqual(manifest, another_manifest)
            self.assertTrue(manifest)
            self.assertNotIn("S5", {m["usubjid"] for m in manifest})
            affected_columns = ["DV", "TIME"] if tier == "B" else ["CONC_ng_mL", "Act_Time_hr"]
            pd.testing.assert_frame_equal(table.drop(columns=affected_columns), changed.drop(columns=affected_columns))
            self.assertTrue(all(m["disposition"] == "retain_as_reported_unresolved" for m in manifest))
            self.assertFalse(changed.equals(table))
            n[tier] = len(manifest)
        self.assertGreater(n["C"], n["B"])

    def test_released_task_exports_contract_without_private_provenance(self):
        root = Path(__file__).resolve().parents[1]
        task = root / "tasks" / "d1_tierc_019"
        truth = json.loads((task / "grader" / "ground_truth.json").read_text())
        self.assertTrue(truth["retained_pk_issues"])
        with tempfile.TemporaryDirectory() as temp:
            exported = init_task_workspace(task.name, Path(temp) / "case", repo_root=root)
            schema = json.loads((exported / "solution_schema.json").read_text())
            self.assertIn("pk_tail_review", schema["required"])
            self.assertTrue((exported / "docs" / "retained_pk_review.md").is_file())
            self.assertFalse((exported / "grader").exists())


if __name__ == "__main__":
    unittest.main()
