from collections import defaultdict
import csv
import json
from math import log, sqrt
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
import unittest

from harness.catalog_transfer import GOLD, ROOT, prepare


def _read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


class ModeledTransferTest(unittest.TestCase):
    def prepare(self, task_id, variant=None):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle = Path(directory.name) / "bundle"
        manifest = prepare(ROOT, task_id, bundle)
        if variant is None:
            variant, = manifest["variants"]
        detail = manifest["variants"][variant]
        self.assertEqual(detail["reference_score"], 100.)
        revised = bundle / "evaluator" / variant
        result = _read_json(revised / GOLD / "solution.json")["benchmark_evidence"]
        return bundle / "baseline", revised, result

    def test_poppk_recomputes_subject_rmse_from_rescaled_validation_samples(self):
        original, revised, evidence = self.prepare("d2_tierc_056")
        source = "data/model/poppk_samples.csv"
        before = {row["sample_id"]: row for row in _read_csv(original / source)}
        after = {row["sample_id"]: row for row in _read_csv(revised / source)}
        self.assertEqual(before.keys(), after.keys())
        subjects = {row["subject_id"]: row for row in _read_csv(revised / "data/model/poppk_subjects.csv")}
        changed = [sample for sample in after if before[sample] != after[sample]]
        self.assertTrue(changed)
        for sample in changed:
            row = after[sample]
            self.assertEqual(subjects[row["subject_id"]]["partition"], "holdout")
            self.assertEqual(row["assay_status"], "Q")
            self.assertAlmostEqual(float(row["concentration_value"]), 1.30 * float(before[sample]["concentration_value"]))
            self.assertEqual(row, {**before[sample], "concentration_value": row["concentration_value"]})

        unit_map = _read_json(revised / "docs/model_plan.json")["analysis"]["units"]["concentration"]
        for scenario in ("primary", "alternate"):
            predictions = [row for row in evidence["model_prediction"] if row["scenario"] == scenario]
            squared = defaultdict(list)
            for row in predictions:
                if row["metric"] != "population_mean_mg_l":
                    continue
                record = after[row["stratum"].removeprefix("sample:")]
                if record["assay_status"] == "Q":
                    observed = float(record["concentration_value"]) * unit_map[record["concentration_unit"]]
                    squared[record["subject_id"]].append(log(observed / row["value"]) ** 2)
            expected = mean(sqrt(mean(errors)) for errors in squared.values())
            actual, = [row["value"] for row in predictions
                       if row["metric"] == "mean_subject_log_rmse" and row["stratum"] == "all"]
            self.assertAlmostEqual(expected, actual, places=11)

    def test_qsp_revised_calibration_leaves_one_quantified_time_for_downstream_endpoint(self):
        _, revised, evidence = self.prepare("d3_tierc_082", "qsp_calibration_sample_loss")
        plan = _read_json(revised / "docs/model_plan.json")
        holdout = {(row["schedule_id"], row["time"]) for row in plan["prediction_targets"]}
        times = {float(row["time"]) for row in _read_csv(revised / "data/model/qsp_calibration.csv")
                 if row["schedule_id"] in plan["calibration_schedules"] and row["endpoint"] == "downstream_ratio"
                 and row["status"] == "QUANTIFIED" and float(row["time"]) > 0.
                 and (row["schedule_id"], float(row["time"])) not in holdout}
        self.assertEqual(len(times), 1)
        self.assertEqual(evidence["model_scope"][0]["profile_assessment"], "INSUFFICIENT_CALIBRATION")
        predictions = evidence["model_prediction"]
        self.assertEqual({(row["schedule_id"], row["time"]) for row in predictions}, holdout)
        self.assertEqual(len(predictions), len(holdout) * len(plan["prediction_endpoints"]))
        for row in predictions:
            self.assertTrue(all(row[field] is None for field in ("estimate", "support_min", "support_max")))

    def test_partial_loss_matches_the_sealed_decisions_by_key(self):
        from docs.coverage.reviews.qsp.compare import HERE, reconcile
        for code in ("082", "085"):
            _, revised, evidence = self.prepare("d3_tierc_" + code, "qsp_late_loss")
            cutoff = 10 if code == "082" else 13
            self.assertTrue(all(float(r["time"]) <= cutoff or r["status"] == "NOT_COLLECTED"
                                for r in _read_csv(revised / "data/model/qsp_calibration.csv")))
            reconcile(evidence, _read_json(HERE / (code + "-reduced.json")))

    def test_pbpk_restored_projection_accounts_for_dose_and_conserves_mass(self):
        _, revised, evidence = self.prepare("d7_tierc_179")
        scenario = "HOLDOUT_02"
        doses = [(float(row["actual_time_h"]), float(row["dose_mg"]))
                 for row in _read_csv(revised / "data/model/pbpk_events.csv")
                 if row["scenario_id"] == scenario and row["event_type"] == "DOSE" and row["record_status"] == "ACCEPTED"]
        self.assertEqual(len(doses), 3)
        projection = [row for row in evidence["model_prediction"] if row["scenario_id"] == scenario]
        self.assertEqual(len(projection), 21)
        for row in projection:
            dose = sum(amount for time, amount in doses if time <= row["time_h"])
            mass = sum(row[field] for field in ("gut_mg", "blood_mg", "liver_mg", "muscle_mg", "metabolized_mg", "fecal_mg"))
            self.assertEqual(dose, row["dose_to_date_mg"])
            self.assertAlmostEqual(dose, mass, places=5)
            self.assertLessEqual(row["plasma_lower_mg_l"], row["plasma_upper_mg_l"])
