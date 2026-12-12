"""Repeat-dose scientific controls and private validation isolation."""
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from harness.catalog_transfer import GOLD, ROOT
from harness.rp054_transfer import confirm_054, revise_054
from harness.rp054_validation import validate_054
from harness.scorers.regulatory_grader import copy_public_inputs
from harness.scorers.evidence import score_evidence
from synthetic_factory.rp054 import rp_sources
from synthetic_factory.rp054_sources import REVIEW054

TASK = ROOT/"tasks/d2_tierc_054"


class Oral054(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.solution = json.loads((TASK/GOLD/"solution.json").read_bytes())
        cls.evidence = cls.solution["benchmark_evidence"]

    def test_export_and_first_draw(self):
        with TemporaryDirectory() as tmp:
            public = Path(tmp)
            copy_public_inputs(TASK, public)
            self.assertFalse((public/"grader").exists())
            for line in (REVIEW054/"draw1.sha256").read_text().splitlines():
                digest, name = line.split()
                self.assertEqual(sha256((TASK/name).read_bytes()).hexdigest(), digest)
                if name.startswith("data/"):
                    self.assertEqual(sha256((public/name).read_bytes()).hexdigest(), digest)
            _, trace = rp_sources(public)
            for key in trace:
                self.assertEqual(trace[key], self.evidence[key])
            for label, total in (("REJECT", 7), ("CENSORED", 29), ("FORECAST", 359), ("QUANTIFIED", 685)):
                self.assertEqual(sum(r["action"] == label for r in trace["rp_samples"]), total)

    def test_independent_two_stage_results(self):
        base = REVIEW054/"independent"
        raw = gzip.decompress((base/"sealed.json.gz").read_bytes())
        self.assertIn(sha256(raw).hexdigest(), (base/"SHA256SUMS").read_text())
        results = validate_054(TASK, {**self.evidence, **json.loads(raw)})
        alt = json.loads((base/"private.json").read_bytes())
        self.assertEqual(results["decision"], alt["decision"])
        for section, key in (("subjects", "subject"), ("schedules", "schedule")):
            rows = {(r["model"], r[key]): r for r in alt[section]}
            self.assertEqual(len(results[section]), len(rows))
            for r in results[section]:
                other = rows[r["model"], r[key]]
                for field in set(r)-{"model", key}:
                    self.assertAlmostEqual(r[field], other[field], delta=1e-5)

    def test_unresolved_history_is_local(self):
        with TemporaryDirectory() as tmp:
            public = Path(tmp)
            copy_public_inputs(TASK, public)
            path = public/"data/repeat_pk/administrations.csv"
            rows = pd.read_csv(path)
            people = pd.read_csv(public/"data/repeat_pk/participants.csv")
            first = people.groupby("partition").subject.first()
            rows.loc[rows.subject.isin(first) & rows.day.eq(12), "amount_mg"] = float("nan")
            rows.to_csv(path, index=False)
            data, trace = rp_sources(public)
            self.assertNotIn(first.calibration, set(data[2].subject))
            self.assertEqual(set(data[2].loc[data[2].subject == first.validation, "day"])-{1, 7}, set())
            self.assertTrue(any(r["action"] == "HISTORY_ONLY" for r in trace["rp_samples"]))
            self.assertEqual(sum(r["status"] == "UNRESOLVED" for r in trace["rp_doses"]), 2)
            for key, items in trace.items():
                retained = lambda rows: [r for r in rows if r["subject"] not in set(first)]
                self.assertEqual(retained(items), retained(self.evidence[key]))

    def test_rejected_assay_may_be_absent(self):
        with TemporaryDirectory() as tmp:
            task = Path(tmp)/"task"
            shutil.copytree(TASK, task)
            p = task/"grader/validation/assays.csv"
            rows = pd.read_csv(p)
            removed = {r["record"] for r in self.evidence["rp_samples"] if r["action"] == "REJECT"}
            rows = rows[~rows.record.isin(removed)]
            self.assertEqual(len(rows), 359)
            rows.to_csv(p, index=False)
            self.assertEqual(validate_054(task, self.evidence)["decision"], "PASS")
            rows.iloc[1:].to_csv(p, index=False)
            with self.assertRaisesRegex(ValueError, "assay key"):
                validate_054(task, self.evidence)

    def test_inadmissible_predictions_and_fits(self):
        for mutation in ("conditioned", "uncalibrated", "probability", "duplicate"):
            e = deepcopy(self.evidence)
            if mutation == "conditioned":
                for row in e["rp_forecast"]:
                    row["median"] *= 1.1
            elif mutation == "uncalibrated":
                e["rp_fit"][1]["c"] *= 1.1
            elif mutation == "probability":
                min(e["rp_forecast"], key=lambda r: r["p_blq"])["p_blq"] = -1e-9
            else:
                e["rp_forecast"].append(e["rp_forecast"][0])
            with self.assertRaises(ValueError):
                validate_054(TASK, e)

    def test_conditioning_on_validation_assays_is_detected(self):
        # Deliberately center each forecast on the very observation it should predict.
        values = pd.read_csv(TASK/"grader/validation/assays.csv").set_index("record").ng_ml
        altered = deepcopy(self.evidence)
        for row in altered["rp_forecast"]:
            y = values[row["record"]]
            if pd.notna(y):
                ratio = y/row["median"]
                for k in ("lower", "median", "upper"):
                    row[k] *= ratio
        with self.assertRaisesRegex(ValueError, "rp_forecast"):
            validate_054(TASK, altered)

    def test_source_controls(self):
        for variant in ("validation_assay", "validation_dose"):
            with TemporaryDirectory() as tmp:
                task = Path(tmp)
                copy_public_inputs(TASK, task)
                revised, edit = revise_054(TASK, task, variant, self.solution)
                (task/GOLD).mkdir()
                (task/GOLD/"solution.json").write_text(json.dumps(revised))
                shutil.copy(TASK/"grader/ground_truth.json", task/"grader")
                confirm_054(TASK, task, self.solution, revised, edit)
                self.assertEqual(edit["changed_scores"], 4)
                if variant == "validation_assay":
                    self.assertEqual(self.solution, revised)
                else:
                    self.assertEqual(edit["changed_forecasts"], 20)
                    rubric = json.loads((task/"grader/ground_truth.json").read_bytes())["evidence_rubric"]
                    for group in rubric["groups"]:
                        if group.get("reference_rows"):
                            group["rows"] = revised["benchmark_evidence"][group["evidence"]]
                    metrics = {k: {"status": "PASS"} for k in self.solution["metrics"]}
                    _, scores = score_evidence(rubric, self.evidence, metrics, True, 30)
                    self.assertEqual({k for k, v in scores.items() if v["credit"] != 1.},
                                     {"rp_doses", "rp_forecast"})
                    with self.assertRaisesRegex(ValueError, "evidence failed"):
                        validate_054(task, self.evidence)
