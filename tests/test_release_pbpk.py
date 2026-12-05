"""Independent source, mass-ledger, and forward-prediction checks for PBPK release tasks."""

from __future__ import annotations

from io import StringIO
import json
from pathlib import Path
import unittest

from jsonschema import Draft202012Validator
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from synthetic_factory.release_pbpk import build_pbpk_substudy, evaluate_pbpk_substudy


_PBPK_TEST_IDS = {
    "d7_tiera_160": (18.0, 0.45), "d7_tiera_164": (6.1, 4.4, 0.032),
    "d7_tierb_165": (16.5, 0.62), "d7_tierb_169": (7.2, 3.7, 0.023),
    "d7_tierc_179": (5.9, 4.8, 0.026), "d7_tierc_180": (16.0, 0.69),
}


def _pbpk_test_sources(tables, scenario):
    def accepted(filename):
        rows = tables[filename]
        return rows[(rows.scenario_id == scenario) & (rows.record_status == "ACCEPTED")]

    phys = accepted("pbpk_physiology.csv").set_index("parameter").value.to_dict()
    events = accepted("pbpk_events.csv")
    doses = list(events.loc[events.event_type == "DOSE", ["actual_time_h", "dose_mg"]].itertuples(index=False, name=None))
    meals = list(events.loc[events.event_type == "MEAL", "actual_time_h"])
    return phys, doses, meals


def _pbpk_test_reference(phys, doses, meals, times, parameters):
    """Integrate concentrations and flux ledgers with an independent explicit solver."""
    is_induction = len(parameters) == 3
    v_liver, v_blood, v_muscle = [phys[f"{bed}_volume_l"] for bed in ("liver", "blood", "muscle")]
    state = np.zeros(10)
    state[5] = 1.0
    trajectories = {}

    def derivative(_, values):
        plasma, hepatic, muscle, gut, _, enzyme, *_ = values
        liver_venous = hepatic / phys["liver_partition"]
        muscle_venous = muscle / phys["muscle_partition"]
        plasma_to_liver = (plasma - liver_venous) * phys["liver_flow_l_h"]
        plasma_to_muscle = (plasma - muscle_venous) * phys["muscle_flow_l_h"]
        portal_absorption = gut * phys["absorption_h_inv"]
        gut_loss = gut * phys["intestinal_loss_h_inv"]
        if is_induction:
            cl, emax, turnover = parameters
            hepatic_removal = cl * enzyme * liver_venous
            synthesis = 1. + emax * liver_venous / (phys["induction_ec50_mg_l"] + liver_venous)
            biliary_removal = 0.0
            enzyme_change = turnover * (synthesis - enzyme)
        else:
            cl, fraction = parameters
            hepatic_removal = cl * liver_venous
            enzyme_change = 0.0
            biliary_removal = fraction * hepatic_removal
        return [-(plasma_to_liver + plasma_to_muscle) / v_blood,
                (plasma_to_liver + portal_absorption - hepatic_removal) / v_liver,
                plasma_to_muscle / v_muscle, -portal_absorption - gut_loss, biliary_removal,
                enzyme_change, hepatic_removal - biliary_removal, gut_loss, plasma, hepatic]

    stop = max(times)
    # End each integration at a reporting time as well as at a source event.
    # Dense interpolation across stiff transients can differ between SciPy builds.
    events = sorted({0.0, stop, *times, *(time for time, _ in doses if time <= stop),
                     *(time for time in meals if time <= stop)})
    for i, left in enumerate(events):
        state[3] += sum(amount for time, amount in doses if time == left)
        for _ in range(meals.count(left)):
            sent = state[4] * phys["meal_emptying_fraction"]
            reaches_gut = sent * phys["return_fraction"]
            state[4] -= sent
            state[3] += reaches_gut
            state[7] += sent - reaches_gut
        if left in times:
            trajectories[left] = state.copy()
        if i + 1 == len(events):
            break
        right = events[i + 1]
        result = solve_ivp(derivative, (left, right), state, t_eval=[right], method="DOP853",
                           rtol=2e-10, atol=1e-12)
        if not result.success:
            raise RuntimeError(result.message)
        state = result.y[:, -1].copy()
    results = np.array([trajectories[time] for time in times])
    ledger = results[:, [3, 4, 6, 7]].sum(axis=1) + results[:, :3] @ [v_blood, v_liver, v_muscle]
    return results, ledger


class ReleasePBPKTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = {}
        for task_id in _PBPK_TEST_IDS:
            tier = task_id.split("_")[1][-1].upper()
            plan, tables = build_pbpk_substudy(task_id, tier)
            persisted = {name: pd.read_csv(StringIO(table.to_csv(index=False))) for name, table in tables.items()}
            cls.cases[task_id] = plan, persisted, evaluate_pbpk_substudy(plan, persisted)

    def test_every_inventory_slot_has_a_keyed_public_contract_and_unseen_targets(self):
        root = Path(__file__).resolve().parents[1]
        inventory = pd.read_csv(root / "docs/calibration/v3_upgrade_inventory.csv")
        selected = inventory.loc[inventory.conversion_family.fillna("").str.startswith("pbpk_")]
        self.assertEqual(set(selected.task_id), set(self.cases))
        for item in selected.itertuples():
            with self.subTest(item.task_id):
                plan, tables, result = self.cases[item.task_id]
                self.assertEqual(plan["family"], item.conversion_family)
                self.assertEqual(plan["tier"], item.tier)
                self.assertEqual(set(plan["source_files"]), set(tables))
                measured = tables["pbpk_observations.csv"]
                self.assertEqual(set(measured.scenario_id), {"CALIBRATION"})
                source_status = set(measured.record_status)
                self.assertEqual("SUPERSEDED" in source_status, item.tier in {"B", "C"})
                self.assertEqual("NOT_QUANTIFIABLE" in source_status, item.tier == "C")
                self.assertEqual(result["model_fit"][0]["calibration_rows"], int((measured.record_status == "ACCEPTED").sum()))
                self.assertLess(result["model_fit"][0]["log_rmse"], 0.1)
                self.assertLess(result["model_fit"][0]["max_training_mass_residual_mg"], 3e-6)
                json.dumps(result, allow_nan=False)
                for name, section in plan["model_sections"].items():
                    properties = section["properties"]
                    validator = Draft202012Validator({"type": "object", "properties": properties,
                                                      "required": list(properties), "additionalProperties": False})
                    for row in result[name]:
                        validator.validate(row)
                    keys = [tuple(row[field] for field in section["keys"]) for row in result[name]]
                    self.assertEqual(len(keys), len(set(keys)))

    def test_independent_solver_and_withheld_truth_for_all_primary_holdouts(self):
        for task_id, (plan, tables, result) in self.cases.items():
            with self.subTest(task_id):
                rows = [r for r in result["model_prediction"] if r["scenario_id"] == "HOLDOUT_01"]
                times = [r["time_h"] for r in rows]
                fit = result["model_fit"][0]
                parameters = [fit[key] for key in plan["fit"]["parameter_names"]]
                if task_id == "d7_tiera_160":
                    train_physiology, *_ = _pbpk_test_sources(tables, "CALIBRATION")
                    parameters[1] /= train_physiology["meal_emptying_fraction"]
                phys, doses, meals = _pbpk_test_sources(tables, "HOLDOUT_01")
                pred, ledger = _pbpk_test_reference(phys, doses, meals, times, parameters)
                truth, _ = _pbpk_test_reference(phys, doses, meals, times, _PBPK_TEST_IDS[task_id])
                calculated_doses = [sum(dose for t, dose in doses if t <= time) for time in times]
                np.testing.assert_allclose(ledger, calculated_doses, atol=1e-7, rtol=0.)
                np.testing.assert_allclose([r["dose_to_date_mg"] for r in rows], calculated_doses, atol=1e-9, rtol=0.)
                columns = {"plasma_mg_l": 0, "hepatic_tissue_mg_l": 1, "gut_mg": 3, "bile_mg": 4, "enzyme_ratio": 5,
                           "metabolized_mg": 6, "fecal_mg": 7, "plasma_auc_mg_h_l": 8, "hepatic_auc_mg_h_l": 9}
                for field, column in columns.items():
                    if field in rows[0]:
                        np.testing.assert_allclose([r[field] for r in rows], pred[:, column], atol=6e-7, rtol=3e-7)
                self.assertLess(max(abs(r["mass_residual_mg"]) for r in rows), 3e-6)
                log_error = np.log(pred[1:, 0] / truth[1:, 0])
                self.assertLess(np.sqrt(np.mean(log_error ** 2)), 0.14)
                if plan["tier"] == "C":
                    self.assertGreater(rows[-1]["flow_auc_effect_mg_h_l"], 0.001)
                    self.assertGreater(rows[-1]["partition_auc_effect_mg_h_l"], 0.001)
                    self.assertGreater(rows[2]["plasma_upper_mg_l"], rows[2]["plasma_lower_mg_l"])
                    self.assertLessEqual(rows[2]["hepatic_lower_mg_l"], rows[2]["hepatic_tissue_mg_l"])
                    self.assertGreaterEqual(rows[2]["hepatic_upper_mg_l"], rows[2]["hepatic_tissue_mg_l"])

    def test_first_meal_product_cannot_separately_identify_recycling_fractions(self):
        plan, tables, result = self.cases["d7_tiera_160"]
        fit = result["model_fit"][0]
        self.assertIsNone(fit["biliary_fraction"])
        self.assertEqual(result["model_scope"][0]["evidence_limit"], "PRODUCT_ONLY_IDENTIFIED")
        phys, doses, meals = _pbpk_test_sources(tables, "CALIBRATION")
        product = fit["first_meal_recycling_product"]
        estimates = []
        for fraction in plan["alternate_calibration_meal_fractions"]:
            pred, _ = _pbpk_test_reference(phys | {"meal_emptying_fraction": fraction}, doses, meals,
                                           [0., 2., 7., 8., 10., 14., 24., 32.],
                                           (fit["total_hepatic_cl_l_h"], product / fraction))
            estimates.append(pred)
        np.testing.assert_allclose(estimates[0][:, 0], estimates[1][:, 0], atol=3e-8, rtol=1e-8)
        self.assertGreater(abs(estimates[0][-1, 4] - estimates[1][-1, 4]), 1.)
        last = result["model_prediction"][-1]
        self.assertGreater(last["plasma_upper_mg_l"], last["plasma_lower_mg_l"])

    def test_suppression_changes_absorption_and_preserves_mass(self):
        _, _, result = self.cases["d7_tierb_165"]
        rows = {(row["scenario_id"], row["time_h"]): row for row in result["model_prediction"]}
        regular, suppressed = (rows[(scenario, 60.)] for scenario in ("HOLDOUT_01", "SUPPRESSED"))
        self.assertGreater(regular["plasma_auc_mg_h_l"], 1.2 * suppressed["plasma_auc_mg_h_l"])
        self.assertGreater(suppressed["fecal_mg"], regular["fecal_mg"])
        for row in rows.values():
            self.assertLess(abs(row["mass_residual_mg"]), 3e-6)
        self.assertAlmostEqual(rows[("HOLDOUT_01", 5.5)]["plasma_mg_l"], rows[("SUPPRESSED", 5.5)]["plasma_mg_l"])

    def test_missing_holdout_evidence_does_not_erase_a_supported_fit(self):
        for task_id, source_issue in (("d7_tierc_179", "physiology.liver_partition"), ("d7_tierc_180", "events.MEAL")):
            with self.subTest(task_id):
                _, _, result = self.cases[task_id]
                self.assertGreater(result["model_fit"][0]["calibration_rows"], 0)
                scopes = {row["scenario_id"]: row for row in result["model_scope"]}
                self.assertEqual(scopes["HOLDOUT_02"]["status"], "PREDICTION_UNSUPPORTED")
                self.assertEqual(scopes["HOLDOUT_02"]["source_issue"], source_issue)
                for row in result["model_prediction"]:
                    if row["scenario_id"] == "HOLDOUT_02":
                        self.assertTrue(all(row[k] is None for k in row.keys() - {"scenario_id", "time_h"}))
                    else:
                        self.assertIsNotNone(row["plasma_mg_l"])
        plan, tables, baseline = self.cases["d7_tiera_164"]
        physiol = tables["pbpk_physiology.csv"]
        changed = tables | {"pbpk_physiology.csv": physiol.loc[~((physiol.scenario_id == "HOLDOUT_01") &
                                                                 (physiol.parameter == "liver_partition"))]}
        result = evaluate_pbpk_substudy(plan, changed)
        self.assertEqual(result["model_fit"], baseline["model_fit"])
        self.assertEqual(result["model_scope"][-1]["status"], "PREDICTION_UNSUPPORTED")
        self.assertTrue(all(row["plasma_mg_l"] is None for row in result["model_prediction"]))


if __name__ == "__main__":
    unittest.main()
