"""Independent checks for the fictional QSP release studies."""

import io
import json
import unittest

import numpy as np
import pandas as pd
from scipy.integrate import odeint
from scipy.stats import norm

from synthetic_factory.build_release import _compose_standalone
from synthetic_factory.release_qsp import (
    _QSP_RELEASE_SLOTS,
    _release_qsp_trajectory,
    build_qsp_substudy,
    evaluate_qsp_substudy,
)


def _independent_trajectory(plan, schedule, times, parameters):
    """Replay the equations with LSODA using a restarted solve at every input or report time."""
    fixed = plan["fixed_parameters"]
    p, q, r = parameters
    signaling = plan["model_id"] == "signaling_feedback"
    state = (1., 1., 1.) if signaling else (1-r, r, 1.)
    result = {}
    knots = sorted({0., *times, *(t for col in ("start", "end") for t in schedule[col] if t <= max(times))})
    for i, time in enumerate(knots):
        if i > 0:
            previous = knots[i-1]
            middle = (previous + time) / 2
            exposure = schedule.loc[schedule["start"].le(middle) & schedule["end"].gt(middle), "level"].sum()
            fractional = exposure / (exposure + fixed["EC50"])

            def derivative(values, _):
                x, y, z = values
                if signaling:
                    stimulus = (1 - fixed["Imax"] * fractional) * (1 + fixed["gain"])
                    return p * (stimulus / (1 + fixed["gain"] * z) - x), q * (x-y), r * (x-z)
                capacity = 1 - (x+y) / fixed["capacity"]
                return (
                    fixed["growth_sensitive"] * x * capacity - p * fractional * x,
                    fixed["growth_less_responsive"] * y * capacity - p * fractional * fixed["relative_kill"] * y,
                    q * ((x + y * fixed["relative_biomarker"]) / (1 - r * (1 - fixed["relative_biomarker"])) - z),
                )

            state = odeint(derivative, state, [previous, time], atol=1e-12, rtol=2e-11, mxstep=1000)[-1]
        result[time] = state[:2] if signaling else [state[0]+state[1], state[2], state[1]/(state[0]+state[1])]
    return np.array([result[t] for t in times])


class TestReleaseQsp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.studies = {}
        for slot, (tier, _) in _QSP_RELEASE_SLOTS.items():
            plan, tables = build_qsp_substudy(slot, tier)
            plan = json.loads(json.dumps(plan, allow_nan=False))
            tables = {name: pd.read_csv(io.StringIO(table.to_csv(index=False))) for name, table in tables.items()}
            cls.studies[slot] = plan, tables, evaluate_qsp_substudy(plan, tables)

    def test_six_distinct_slots_and_source_quality(self):
        self.assertEqual(set(self.studies), {
            "d3_tiera_067", "d3_tiera_070", "d3_tierb_076", "d3_tierb_079", "d3_tierc_082", "d3_tierc_085",
        })
        for plan, tables, result in self.studies.values():
            with self.subTest(task=plan["task_id"]):
                rows = tables["qsp_calibration.csv"]
                actual_statuses = set(rows.status)
                quality = {
                    "A": {"QUANTIFIED"}, "B": {"QUANTIFIED", "NOT_COLLECTED"},
                    "C": {"QUANTIFIED", "NOT_COLLECTED", "BELOW_LIMIT"},
                }
                self.assertEqual(actual_statuses, quality[plan["tier"]])
                self.assertTrue(rows.loc[rows.status.eq("BELOW_LIMIT"), "assay_limit"].gt(0).all())
                self.assertTrue(rows.loc[~rows.status.eq("QUANTIFIED"), "reported_value"].isna().all())
                calibration_keys = set(rows[["schedule_id", "time"]].itertuples(index=False, name=None))
                target_keys = {(target["schedule_id"], target["time"]) for target in plan["prediction_targets"]}
                self.assertTrue(calibration_keys.isdisjoint(target_keys))
                self.assertTrue({s for s, _ in target_keys} & set(plan["calibration_schedules"]))
                self.assertTrue({s for s, _ in target_keys} - set(plan["calibration_schedules"]))
                self.assertEqual(set(result), set(plan["model_sections"]))
                for section, contract in plan["model_sections"].items():
                    self.assertTrue(all(set(row) == set(contract["properties"]) for row in result[section]))
                json.dumps(result, allow_nan=False)
                if plan["tier"] in {"A", "C"}:
                    expected = "PROFILE_INTERIOR_ON_GRID" if plan["tier"] == "A" else "PROFILE_TOUCHES_GRID_BOUND"
                    self.assertEqual(result["model_scope"][0]["profile_assessment"], expected)

    def test_fitted_objective_and_holdouts_replay_with_a_separate_integrator(self):
        for plan, tables, result in self.studies.values():
            with self.subTest(task=plan["task_id"]):
                fit = {r["statistic"]: r for r in result["model_fit"]}
                parameters = [fit[name]["estimate"] for name in plan["parameter_names"]]
                self.assertGreater(fit["supported_grid_points"]["estimate"], 1)
                schedule = tables["qsp_schedule.csv"]
                rows = tables["qsp_calibration.csv"]
                rows = rows.loc[~rows.status.eq("NOT_COLLECTED")]
                objective = 0.
                for name, group in rows.groupby("schedule_id"):
                    times = group.time.to_numpy()
                    indices = group.endpoint.map(plan["calibration_endpoints"].index).to_numpy()
                    y = _independent_trajectory(plan, schedule.loc[schedule.schedule_id.eq(name)], times, parameters)
                    y = y[np.arange(len(indices)), indices]
                    quantified = group.status.eq("QUANTIFIED").to_numpy()
                    objective += np.sum(((y[quantified]-group.reported_value[quantified])/group.measurement_sd[quantified])**2)
                    objective -= 2 * np.sum(norm.logcdf((group.assay_limit[~quantified]-y[~quantified])/group.measurement_sd[~quantified]))
                self.assertAlmostEqual(objective, fit["objective_deviance"]["estimate"], places=4)
                holdout = pd.DataFrame(result["model_prediction"])
                for name, group in holdout.groupby("schedule_id"):
                    times = group.time.to_numpy()
                    indices = group.endpoint.map(plan["prediction_endpoints"].index).to_numpy()
                    y = _independent_trajectory(plan, schedule.loc[schedule.schedule_id.eq(name)], times, parameters)
                    np.testing.assert_allclose(group.estimate, y[np.arange(len(indices)), indices], rtol=2e-6, atol=1e-7)
                    self.assertTrue((group.estimate >= group.support_min).all())
                    self.assertTrue((group.estimate <= group.support_max).all())

    def test_holdout_rows_cannot_affect_the_fit_and_insufficiency_is_explicit(self):
        plan, tables, expected = self.studies["d3_tierb_076"]
        source = tables["qsp_calibration.csv"]
        injected = pd.DataFrame([
            {"schedule_id": target["schedule_id"], "time": target["time"], "endpoint": endpoint,
             "status": "QUANTIFIED", "reported_value": 1000., "assay_limit": np.nan, "measurement_sd": .001}
            for target in plan["prediction_targets"] for endpoint in plan["calibration_endpoints"]
        ])
        with_holdout = {**tables, "qsp_calibration.csv": pd.concat([source, injected], ignore_index=True)}
        self.assertEqual(evaluate_qsp_substudy(plan, with_holdout), expected)
        with_no_calibration = {**tables, "qsp_calibration.csv": injected}
        result = evaluate_qsp_substudy(plan, with_no_calibration)
        self.assertEqual(result["model_scope"][0]["profile_assessment"], "INSUFFICIENT_CALIBRATION")
        self.assertTrue(all(row["estimate"] is None for row in result["model_prediction"]))

    def test_analytic_feedback_and_tumor_limits(self):
        signaling, _, _ = self.studies["d3_tiera_067"]
        signaling = {**signaling, "fixed_parameters": {**signaling["fixed_parameters"], "gain": 0.}}
        times = np.array([0., 1., 3., 7.])
        up, down = .3, .2
        target = 1 - signaling["fixed_parameters"]["Imax"] / 2
        exposure = signaling["fixed_parameters"]["EC50"]
        result = _release_qsp_trajectory(signaling, [(0., 7., exposure)], times, (up, down, .1))
        expected_up = target + (1-target) * np.exp(-up*times)
        expected_down = target + (1-target) * (up*np.exp(-down*times) - down*np.exp(-up*times)) / (up-down)
        np.testing.assert_allclose(result, np.column_stack((expected_up, expected_down)), rtol=1e-7)

        tumor, _, _ = self.studies["d3_tiera_070"]
        fixed = {**tumor["fixed_parameters"], "growth_sensitive": 0., "growth_less_responsive": 0.}
        tumor = {**tumor, "fixed_parameters": fixed}
        times = np.array([0., 3., 5., 7., 9.])
        result = _release_qsp_trajectory(tumor, [(0., 3., fixed["EC50"]), (5., 9., fixed["EC50"])], times, (.3, .1, .2))
        elapsed = np.minimum(times, 3.) + np.maximum(times-5., 0.)
        sensitive = .8 * np.exp(-.15*elapsed)
        less_responsive = .2 * np.exp(-.15*fixed["relative_kill"]*elapsed)
        np.testing.assert_allclose(result[:, 0], sensitive+less_responsive, rtol=1e-7)
        np.testing.assert_allclose(result[:, 2], less_responsive/(sensitive+less_responsive), rtol=1e-7)

    def test_module_composes_as_a_standalone_replay(self):
        source = _compose_standalone(["release_qsp"], "evaluate_qsp_substudy")
        namespace = {"__name__": "test_qsp_composed"}
        exec(compile(source, "<composed qsp release>", "exec"), namespace)
        plan, tables, expected = self.studies["d3_tiera_067"]
        self.assertEqual(namespace["evaluate_qsp_substudy"](plan, tables), expected)
