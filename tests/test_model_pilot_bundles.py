"""Check isolation, expected-result schemas, and source replay of model pilot exports."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from jsonschema import Draft202012Validator
import pandas as pd

from synthetic_factory.mechanistic_prototypes import evaluate_mechanistic_prototype
from synthetic_factory.model_pilot_bundles import export_model_pilot
from synthetic_factory.poppk_prototype import fit_poppk


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


class ModelPilotBundleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.destination = Path(tmp.name) / "pilot"
        export_model_pilot(cls.destination)

    def test_public_contract_does_not_disclose_expected_result(self):
        public = self.destination / "public"
        grader = self.destination / "grader"
        case_ids = {f"model_{family}_{variant:02}" for family in ("poppk", "pbpk", "qsp") for variant in (1, 2)}
        self.assertEqual({path.name for path in public.iterdir()}, case_ids)
        for case_id in case_ids:
            with self.subTest(case=case_id):
                public_case = public / case_id
                grader_case = grader / case_id
                expected_public_files = {"prompt.md", "plan.json", "calibration.csv", "solution.schema.json"}
                if "poppk" in case_id:
                    expected_public_files.add("holdout_design.csv")
                self.assertEqual({path.name for path in public_case.iterdir()}, expected_public_files)

                manifest = _json(grader_case / "manifest.json")
                reference = _json(grader_case / "reference.json")
                schema = _json(public_case / "solution.schema.json")
                solution = reference["expected_solution"]
                self.assertTrue(Draft202012Validator(schema).is_valid(solution))
                self.assertEqual(manifest["expected_status"], solution["status"])
                for folder, field in ((public_case, "public_files_sha256"), (grader_case, "grader_files_sha256")):
                    checksums = manifest[field]
                    self.assertEqual(set(checksums), {path.name for path in folder.iterdir()} - {"manifest.json"})
                    for filename, checksum in checksums.items():
                        self.assertEqual(sha256((folder / filename).read_bytes()).hexdigest(), checksum)

                plan = _json(public_case / "plan.json")
                self.assertEqual(plan["case_id"], case_id)
                for evidence in ("private_evidence", "simulation_truth", "noise_free_targets", "limitation_code"):
                    self.assertNotIn(evidence, json.dumps(plan))

    def test_mechanistic_cases_replay_from_the_exported_plan_and_calibration(self):
        missing_by_case = {
            "model_pbpk_02": "holdout.tissues.adipose.partition_tissue_to_blood",
            "model_qsp_02": "exposure_driver.half_life_h",
        }
        for family in ("pbpk", "qsp"):
            for variant in (1, 2):
                case_id = f"model_{family}_{variant:02}"
                with self.subTest(case=case_id):
                    public = self.destination / "public" / case_id
                    grader = self.destination / "grader" / case_id
                    plan = dict(_json(public / "plan.json"), limitation_code="not_scored")
                    calibration = pd.read_csv(public / "calibration.csv", float_precision="round_trip")
                    replay = evaluate_mechanistic_prototype(plan, calibration)
                    expected = _json(grader / "reference.json")["expected_solution"]
                    for field in ("status", "missing_inputs", "fitted_parameters", "fit_diagnostics", "summary"):
                        self.assertEqual(replay[field], expected[field])
                    if variant == 2:
                        self.assertEqual(replay["missing_inputs"], [missing_by_case[case_id]])
                        self.assertIsNone(expected["heldout_prediction"])
                        schema = _json(public / "solution.schema.json")
                        invented_solution = dict(expected, heldout_prediction=[{"time_h": 0}])
                        self.assertFalse(Draft202012Validator(schema).is_valid(invented_solution))

    def test_poppk_holdout_is_blinded_and_split_by_patient(self):
        for variant in (1, 2):
            case_id = f"model_poppk_{variant:02}"
            with self.subTest(case=case_id):
                public = self.destination / "public" / case_id
                grader = self.destination / "grader" / case_id
                train = pd.read_csv(public / "calibration.csv", float_precision="round_trip")
                design = pd.read_csv(public / "holdout_design.csv", float_precision="round_trip")
                holdout = pd.read_csv(grader / "holdout_observations.csv", float_precision="round_trip")
                self.assertEqual(list(design), ["subject_id", "dose_mg", "time_h"])
                self.assertTrue(set(train.subject_id).isdisjoint(design.subject_id))
                pd.testing.assert_frame_equal(design, holdout.drop(columns="concentration_mg_l"))
                expected = _json(grader / "reference.json")["expected_solution"]
                replay = fit_poppk(train)
                self.assertEqual(expected["fitted_parameters"], replay["estimates"])
                if variant == 1:
                    predicted = pd.DataFrame(expected["heldout_prediction"])
                    pd.testing.assert_frame_equal(design, predicted[list(design)], check_dtype=False)
                else:
                    self.assertEqual(expected["status"], replay["status"])
                    self.assertEqual(expected["status"], "ELIMINATION_NOT_IDENTIFIABLE")
                    self.assertTrue(train.time_h.eq(0).all())
                    self.assertTrue(design.time_h.gt(0).all())
                    self.assertIsNone(expected["heldout_prediction"])
