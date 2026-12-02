"""Independent checks of the versioned source-ledger pilot."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from harness.cli import init_task_workspace
from harness.scorers.regulatory_grader import grade_workspace
from synthetic_factory.operational_pilot import PILOT_CASES, build_operational_pilot
from synthetic_factory.verify_release import _vectorized_observed_exposure

ROOT = Path(__file__).resolve().parent.parent


class TestOperationalPilot(unittest.TestCase):
    def test_sources_membership_and_grading(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            bundle = root / "bundle"
            results = build_operational_pilot(ROOT, bundle)
            self.assertEqual(len(results), len(PILOT_CASES))
            for case in results:
                name = case["task_id"]
                with self.subTest(case=name):
                    task = bundle / "tasks" / name
                    workspace = init_task_workspace(name, root / name, bundle)
                    self.assertFalse((workspace / "grader").exists())
                    public = workspace / "data"
                    gold = task / "grader" / "gold_solution"

                    def load(folder, filename):
                        return pd.read_csv(folder / filename)

                    initial = load(public, "lab_results.csv")
                    failed = set(initial.loc[(initial["batch_id"] == "LB-112") &
                                             (initial["result_type"] == "INITIAL"), "specimen_id"])
                    pending = set(initial.loc[initial["batch_id"] == "LB-113", "specimen_id"])
                    recovered = dict(initial.loc[(initial["result_type"] == "RETEST") & (initial["approved"] == 1),
                                                 ["specimen_id", "result_id"]].itertuples(index=False, name=None))
                    self.assertGreaterEqual(len(failed), 4)
                    linked = load(public, "specimens.csv").merge(load(public, "assignment.csv"), on="dose_event_id")
                    self.assertGreater(linked.loc[linked["specimen_id"].isin(failed), "site_id"].nunique(), 1)

                    collection = load(public, "collection_records.csv")
                    verified = collection.loc[collection["source"].eq("SIGNED_COLLECTION_LOG"), "specimen_id"]
                    sites = linked.loc[linked["specimen_id"].isin(verified), "site_id"]
                    self.assertGreaterEqual(len(sites), 3)
                    self.assertEqual(sites.nunique(), 1)
                    conflicting = collection.loc[collection["source"].eq("SIGNED_NURSING_LOG"), "specimen_id"].item()

                    trace = load(gold, "specimen_disposition.csv").set_index("specimen_id")
                    identity = set(load(public, "specimen_adjudication.csv")["specimen_id"])
                    exclusions = set(trace.index[~trace["primary_included"]])
                    self.assertEqual(exclusions, (failed - recovered.keys()) | identity)
                    self.assertEqual(trace.loc[list(recovered), "selected_result_id"].to_dict(), recovered)
                    self.assertEqual(set(trace.index[trace["unresolved_specimen"]]), pending | {conflicting})

                    dose_source = load(public, "dose_records.csv")
                    signed = dose_source.loc[dose_source["verified"].eq(1)].groupby("dose_event_id")
                    clock_conflict = signed["start_study_h"].nunique().loc[lambda x: x > 1].index
                    amount_conflict = signed["amount_mg"].nunique().loc[lambda x: x > 1].index
                    dose = load(gold, "dose_disposition.csv").set_index("dose_event_id")
                    self.assertEqual(set(dose.index[dose["dose_mg"].isna()]), set(amount_conflict))
                    self.assertEqual(set(dose.index[dose["dose_study_h"].isna()]), set(clock_conflict))
                    exposure = load(gold, "subject_period_exposure.csv").set_index("dose_event_id")
                    self.assertTrue(exposure.loc[clock_conflict, "auc"].isna().all())
                    self.assertTrue(exposure.loc[amount_conflict, "cmax"].notna().all())

                    sample = trace.loc[trace["primary_included"]].reset_index().merge(
                        linked[["specimen_id", "usubjid", "period"]], on="specimen_id", validate="one_to_one",
                    ).merge(initial, left_on="selected_result_id", right_on="result_id", validate="one_to_one")
                    reported = collection.set_index("record_id")["collection_study_h"]
                    clock = sample["sample_clock_source_id"].map(reported)
                    elapsed = (clock - sample["dose_event_id"].map(dose["dose_study_h"])).round(6)
                    np.testing.assert_allclose(elapsed, sample["TIME"], atol=1e-6, equal_nan=True)
                    observed = pd.DataFrame({
                        "USUBJID": sample["usubjid"], "PERIOD": sample["period"], "EVID": 0, "TIME": elapsed,
                        "DV": sample["concentration_ng_ml"].where(sample["blq"].eq(0)), "BLOQ": sample["blq"],
                    })
                    plan = json.loads((workspace / "docs" / "pilot_plan.json").read_text())
                    expected = exposure.loc[exposure["period"].eq(1)].set_index(["usubjid", "period"])
                    primary = _vectorized_observed_exposure(observed, plan["window_h"], [1]).reindex(expected.index)
                    sensitivity = _vectorized_observed_exposure(
                        observed.loc[~sample["unresolved_specimen"]], plan["window_h"], [1],
                    ).reindex(expected.index)
                    np.testing.assert_allclose(primary["AUC_FIXED"], expected["auc"], atol=1e-7, equal_nan=True)
                    np.testing.assert_allclose(primary["CMAX"], expected["cmax"], atol=1e-7, equal_nan=True)
                    np.testing.assert_allclose(sensitivity["AUC_FIXED"], expected["auc_sensitivity"], atol=1e-7, equal_nan=True)

                    if name == "pilot_d5_tierc_127":
                        for artifact in ("run_analysis.py", "solution.json", "script_metrics.json"):
                            (workspace / artifact).write_bytes((gold / artifact).read_bytes())
                        passed = grade_workspace(task, workspace, execute_script=True)
                        self.assertEqual(passed["final_score"], 100)
                        path = workspace / "solution.json"
                        candidate = json.loads(path.read_text())
                        for action in candidate["record_actions"]:
                            action["source_record_id"] = "WRONG-SOURCE"
                        path.write_text(json.dumps(candidate))
                        failed_grade = grade_workspace(task, workspace)
                        self.assertEqual(failed_grade["details"]["operations_review"]["source_record_action_f1"], 0)
                        self.assertIn("SILENT_DATA_CONTAMINATION", failed_grade["hard_gates_triggered"])


if __name__ == "__main__":
    unittest.main()
