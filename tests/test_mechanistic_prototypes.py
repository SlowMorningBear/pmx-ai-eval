import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.integrate import quad, solve_ivp

from synthetic_factory.mechanistic_prototypes import (
    evaluate_mechanistic_prototype,
    main,
    mechanistic_prototype_cases,
    mechanistic_prototype_inputs,
    mechanistic_prototype_reference,
)


class MechanisticPrototypeTests(unittest.TestCase):
    def test_pbpk_replays_with_an_independent_adaptive_solver(self):
        case_id = "pbpk_perfusion"
        plan, _ = mechanistic_prototype_inputs(case_id)
        reference = mechanistic_prototype_reference(case_id)
        self.assertEqual(reference["status"], "FIT_COMPLETE")
        clearance = reference["fitted_parameters"]["hepatic_clearance_l_h"]
        self.assertAlmostEqual(clearance, 28.0, delta=0.1)
        physiology = plan["holdout"]
        names = ["liver", "muscle", "adipose"]
        tissue = pd.DataFrame(physiology["tissues"])[names]
        volumes = tissue.loc["volume_l"].to_numpy()
        flows = tissue.loc["flow_l_h"].to_numpy()
        partitions = tissue.loc["partition_tissue_to_blood"].to_numpy()
        end = physiology["infusion_end_h"]
        rate = physiology["dose_mg"] / end
        times = np.asarray(plan["holdout_times_h"])

        def rates(_time, state, infusion_rate):
            blood_concentration = state[0] / physiology["blood_volume_l"]
            venous_concentrations = state[1:4] / (volumes * partitions)
            exchange = flows * (blood_concentration - venous_concentrations)
            elimination = clearance * venous_concentrations[0]
            change = np.r_[infusion_rate - exchange.sum(), exchange, elimination, blood_concentration]
            change[1] -= elimination
            return change

        infusion = solve_ivp(rates, (0, end), np.zeros(6), args=(rate,), dense_output=True, rtol=1e-11, atol=1e-12)
        post = solve_ivp(rates, (end, times[-1]), infusion.y[:, -1], args=(0,), dense_output=True, rtol=1e-11, atol=1e-12)
        independent = np.vstack((infusion.sol(times[times <= end]).T, post.sol(times[times > end]).T))
        published = pd.DataFrame(reference["heldout_prediction"])
        columns = ["blood_mg", "liver_mg", "muscle_mg", "adipose_mg", "eliminated_mg", "blood_auc_mg_h_l"]
        np.testing.assert_allclose(published[columns], independent, rtol=2e-9, atol=2e-9)
        self.assertLess(reference["summary"]["max_abs_mass_balance_error_mg"], 1e-9)
        self.assertLess(reference["heldout_evidence"]["rmse_by_endpoint"]["blood_mg_l"], 0.001)
        np.testing.assert_allclose(independent[:, :5].sum(axis=1), np.minimum(rate * times, physiology["dose_mg"]))

    def test_qsp_holdout_replays_with_turnover_convolutions(self):
        case_id = "qsp_biomarker_turnover"
        plan, _ = mechanistic_prototype_inputs(case_id)
        reference = mechanistic_prototype_reference(case_id)
        self.assertEqual(reference["status"], "FIT_COMPLETE")
        fitted = reference["fitted_parameters"]
        upstream = plan["upstream_turnover_h_inv"]
        downstream = fitted["downstream_turnover_h_inv"]
        ic50 = fitted["ic50_mg_l"]
        self.assertAlmostEqual(ic50, 1.1, delta=0.02)
        self.assertAlmostEqual(downstream, 0.07, delta=0.002)
        half_life = plan["exposure_driver"]["half_life_h"]
        volume = plan["exposure_driver"]["volume_l"]
        events = plan["holdout"]["iv_bolus_events"]

        def effect(at):
            concentration = sum(event["dose_mg"] / volume * 2 ** (-(at - event["time_h"]) / half_life)
                                for event in events if event["time_h"] <= at)
            return plan["max_inhibition_fraction"] * concentration / (ic50 + concentration)

        def convolution(at):
            breaks = [event["time_h"] for event in events if 0 < event["time_h"] < at]
            upstream_kernel = lambda s: effect(s) * np.exp(-upstream * (at - s))
            downstream_kernel = lambda s: effect(s) * (np.exp(-downstream * (at - s)) - np.exp(-upstream * (at - s)))
            upstream_response = 100 * (1 - upstream * quad(upstream_kernel, 0, at, points=breaks)[0])
            downstream_response = 100 * (1 - downstream * upstream * quad(downstream_kernel, 0, at, points=breaks)[0]
                                         / (upstream - downstream))
            return [upstream_response, downstream_response]

        independent = np.array([convolution(time) for time in plan["holdout_times_h"]])
        published = pd.DataFrame(reference["heldout_prediction"])
        np.testing.assert_allclose(published[["upstream_pct_baseline", "downstream_pct_baseline"]], independent, atol=1e-6)
        self.assertEqual(reference["summary"]["downstream_sampled_nadir_time_h"], 36)
        self.assertLess(max(reference["heldout_evidence"]["rmse_by_endpoint"].values()), 0.05)

    def test_incomplete_inputs_do_not_emit_projections(self):
        missing_by_case = {"pbpk_missing_partition": "holdout.tissues.adipose.partition_tissue_to_blood",
                           "qsp_missing_exposure": "exposure_driver.half_life_h"}
        self.assertEqual({case["case_id"] for case in mechanistic_prototype_cases() if case["variant"] == "insufficient_input"},
                         set(missing_by_case))
        for case_id, missing in missing_by_case.items():
            with self.subTest(case_id=case_id):
                reference = mechanistic_prototype_reference(case_id)
                pbpk = case_id == "pbpk_missing_partition"
                self.assertEqual(reference["status"], "HOLDOUT_UNSUPPORTED" if pbpk else "INSUFFICIENT_INPUT")
                self.assertEqual(reference["missing_inputs"], [missing])
                for field in ("heldout_prediction", "summary", "heldout_evidence"):
                    self.assertIsNone(reference[field])
                for field in ("fitted_parameters", "fit_diagnostics"):
                    if pbpk:
                        self.assertEqual(reference[field], mechanistic_prototype_reference("pbpk_perfusion")[field])
                    else:
                        self.assertIsNone(reference[field])

    def test_cli_public_files_replay_the_fit(self):
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / "case"
            with patch("sys.argv", ["mechanistic_prototypes", "pbpk_perfusion", str(destination)]):
                main()
            plan = json.loads((destination / "public/plan.json").read_text(encoding="utf-8"))
            calibration = pd.read_csv(destination / "public/calibration.csv")
            reference = json.loads((destination / "grader/reference.json").read_text(encoding="utf-8"))
            self.assertNotIn("generating_parameters", json.dumps(plan))
            self.assertEqual(set(calibration), {"time_h", "endpoint", "value"})
            replay = evaluate_mechanistic_prototype(plan, calibration)
            self.assertEqual(replay["status"], reference["status"])
            for metric, value in replay["summary"].items():
                self.assertAlmostEqual(value, reference["summary"][metric], places=8)


if __name__ == "__main__":
    unittest.main()
