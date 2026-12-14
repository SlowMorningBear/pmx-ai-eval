"""Conditional mean envelopes and failures a best-fit-only check would miss."""
from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from docs.coverage.reviews.qsp.compare import HERE, reconcile
from harness.catalog_transfer import _qualify_transfer
from harness.model_transfers import MODELED_CHANGES
from harness.scorers.evidence import _score_rows
from synthetic_factory.release_qsp import build_qsp_substudy, evaluate_qsp_substudy, _qsp_forecast_evidence


class ForecastAudit(unittest.TestCase):
    def test_full_inputs_and_grader_controls(self):
        for case in ("082", "085"):
            task = Path("tasks") / ("d3_tierc_" + case)
            evidence = json.loads((task / "grader/gold_solution/solution.json").read_text())["benchmark_evidence"]
            reconcile(evidence, json.loads((HERE / (case+"-full.json")).read_text()))
            rubric = json.loads((task / "grader/ground_truth.json").read_text())["evidence_rubric"]
            def credit(name, rows):
                group, = [g for g in rubric["groups"] if g["id"] == name]
                return _score_rows(dict(group, rows=evidence[name]), rows)[0]
            for name, key in (("model_profile", "retained"), ("model_envelope", "low_grid"),
                              ("model_release", "estimate")):
                target = evidence[name]
                self.assertEqual(credit(name, target), 1)
                rows = deepcopy(target)
                for row in rows:
                    row[key] = None
                self.assertLess(credit(name, rows), 1)
                self.assertLess(credit(name, target + target[:1]), 1)
            reduced = json.loads((HERE / (case+"-reduced.json")).read_text())
            for table in ("model_profile", "model_envelope", "model_release"):
                self.assertLess(credit(table, reduced[table]), 1)

    def test_inclusive_width_and_tied_witnesses(self):
        plan = {"forecast_audit": {"schedules": ["A"], "times": [1, 2],
                                  "maximum_width": {"x": .25}},
                "profile_grid": [.1, .2, .3], "prediction_endpoints": ["x"]}
        retained = [(1., 2., g) for g in plan["profile_grid"]]
        with patch("synthetic_factory.release_qsp._release_qsp_trajectory",
                   side_effect=[[[1.], [1.]], [[1.], [1.]], [[1.25], [1.2500001]]]):
            result = _qsp_forecast_evidence(plan, {"A": []}, [(0., p) for p in retained], retained, retained[0])
        self.assertEqual([r["low_grid"] for r in result["model_envelope"]], [.1, .1])
        self.assertEqual([r["estimate"] for r in result["model_release"]], [1., None])
        self.assertEqual([r["decision"] for r in result["model_release"]], ["QUALIFIED", "WITHHOLD"])

    def test_no_partial_answers_on_late_fit_failure(self):
        plan, tables = build_qsp_substudy("d3_tierc_085", "C")
        import numpy as np
        from types import SimpleNamespace
        good = SimpleNamespace(success=True, x=np.zeros(2), fun=np.zeros(1))
        with patch("synthetic_factory.release_qsp.least_squares",
                   side_effect=[good, SimpleNamespace(success=False)]):
            evidence = evaluate_qsp_substudy(plan, tables)
        self.assertEqual(evidence["model_scope"][0]["profile_assessment"], "FIT_FAILED")
        self.assertEqual(len(evidence["model_profile"]), 11)
        for table in ("model_profile", "model_envelope", "model_release"):
            for row in evidence[table]:
                for key in row.keys() - set(plan["model_sections"][table]["keys"]):
                    self.assertEqual(row[key], "UNAVAILABLE" if key == "decision" else None)

    def test_qualification_checks_each_source_and_table(self):
        task = "d3_tierc_082"
        checks = {k: {"status": "PASS"} for k in build_qsp_substudy(task, "C")[0]["model_sections"]}
        good = {"details": {"evidence_checks": checks, "replay_status": "completed"}}
        result = dict(task_id=task, baseline=good, variants={k: deepcopy(good) for k in MODELED_CHANGES[task]})
        _qualify_transfer(result)
        self.assertTrue(result["qsp_qualification"]["passed"])
        del result["variants"]["qsp_late_loss"]["details"]["evidence_checks"]["model_release"]
        _qualify_transfer(result)
        self.assertEqual(result["qsp_qualification"]["issues"], {"qsp_late_loss": ["model_release"]})
