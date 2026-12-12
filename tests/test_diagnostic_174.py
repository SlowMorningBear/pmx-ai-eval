"""Scientific and scoring controls for the 174 individual panels."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from harness.catalog_transfer import GOLD, ROOT, _diagnostic_qualification, prepare
from harness.scorers.evidence import score_evidence
from synthetic_factory.diagnostic import _diag_data, _diag_fit, diagnostic_evidence
from synthetic_factory.diagnostic_sources import write_diagnostic

TASK = ROOT/"tasks/d7_tierc_174"
REVIEW = ROOT/"docs/coverage/reviews/174"


def score(task, updates):
    # Match the submission boundary. Raw NumPy scalars are not JSON number types.
    updates = json.loads(json.dumps(updates, allow_nan=False))
    base = json.loads((task/GOLD/"solution.json").read_text())
    evidence = base["benchmark_evidence"]
    rubric = json.loads((task/"grader/ground_truth.json").read_text())["evidence_rubric"]
    for group in rubric["groups"]:
        if group.get("reference_rows"):
            group["rows"] = evidence[group["evidence"]]
    metrics = {key: {"status": "PASS"} for key in base["metrics"]}
    scores, checks = score_evidence(rubric, {**evidence, **updates}, metrics, True, 30)
    return sum(scores.values()), checks


class IndividualDiagnostics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = diagnostic_evidence(TASK)

    def test_inputs_and_independent_replay(self):
        with TemporaryDirectory() as tmp:
            write_diagnostic(tmp)
            for row in (REVIEW/"source.sha256").read_text().splitlines():
                digest, name = row.split()
                for folder in (TASK, Path(tmp)):
                    self.assertEqual(sha256((folder/name).read_bytes()).hexdigest(), digest)
        raw = gzip.decompress((REVIEW/"blind/blind.json.gz").read_bytes())
        self.assertIn(sha256(raw).hexdigest(), (REVIEW/"blind/SHA256SUMS").read_text())
        self.assertAlmostEqual(score(TASK, json.loads(raw))[0], 100)
        self.assertAlmostEqual(score(TASK, self.results)[0], 100)

    def test_qualification_and_censoring(self):
        a, b, c = self.results["diag_choice"]
        self.assertEqual((a["selected"], b["selected"], c["selected"]), ("common", "split", "common"))
        self.assertGreater(a["validation_gain"], 0)
        self.assertGreater(b["delta_aic"], 6)
        self.assertIsNone(c["delta_aic"])
        self.assertEqual(self.results["diag_fit"][-1]["status"], "NO_LATE_SUPPORT")
        self.assertEqual(sum(r["residual"] is None for r in self.results["diag_residual"]), 2*(88+86))
        self.assertEqual(len(self.results["diag_vpc"]), 27)
        for table in ("diag_vpc", "diag_residual"):
            self.assertFalse(any(r["panel"] == "C" and r["model"] == "split" for r in self.results[table]))

    def test_all_late_panel_suppresses_split(self):
        with TemporaryDirectory() as tmp:
            write_diagnostic(tmp)
            path = Path(tmp)/"data/diagnostic/samples.csv"
            df = pd.read_csv(path)
            df[(df.panel == "B") & (df.nominal_h >= 12)].to_csv(path, index=False)
            evidence = diagnostic_evidence(Path(tmp))
            common, split = evidence["diag_fit"]
            self.assertEqual(common["status"], "OK")
            self.assertEqual(split["status"], "NO_EARLY_SUPPORT")
            self.assertIsNone(split["sigma_early"])
            self.assertEqual(evidence["diag_choice"][0]["selected"], "common")
            self.assertTrue(all(r["model"] == "common" for r in evidence["diag_vpc"]))

    def test_population_dependency_and_invented_late_model(self):
        updates = deepcopy(self.results)
        updates["diag_support"][0]["reduced"] = 0
        _, checks = score(TASK, updates)
        self.assertEqual(checks["diag_fit"]["credit"], 0)
        updates = deepcopy(self.results)
        updates["diag_fit"][-1]["sigma_late"] = .21
        _, checks = score(TASK, updates)
        self.assertEqual(checks["diag_fit"]["matched_rows"], 5)

    def test_reject_spurious_validation_gain(self):
        data = pd.read_csv(TASK/"data/diagnostic/samples.csv")
        valid = data[(data.panel == "B") & (data.partition == "validation")]
        n, leaked = _diag_data(valid)
        _, (x, nll, _, _) = _diag_fit(leaked, True)
        rows = deepcopy(self.results["diag_fit"])
        row = next(r for r in rows if r["panel"] == "B" and r["model"] == "split")
        self.assertLess(nll/n, row["validation_nll"])
        row.update(theta=x[0], validation_nll=nll/n)
        points, checks = score(TASK, {"diag_fit": rows})
        self.assertLess(points, 100)
        self.assertEqual(checks["diag_fit"]["matched_rows"], 5)

    def test_joint_qualification_requires_clean_evidence_on_all_sources(self):
        report = {"details": {"replay_status": "completed",
                  "evidence_checks": {k: {"status": "PASS"} for k in self.results}}}
        data = {"baseline": report, "variants": {"validation_shift": deepcopy(report),
                                                "correct_calibration_dose": deepcopy(report)}}
        self.assertTrue(_diagnostic_qualification(data)["passed"])
        data["variants"]["validation_shift"]["details"]["evidence_checks"]["diag_fit"]["status"] = "PARTIAL"
        self.assertEqual(_diagnostic_qualification(data)["issues"], {"validation_shift": ["diag_fit"]})
        data["variants"].clear()
        self.assertFalse(_diagnostic_qualification(data)["passed"])

    def test_two_changed_source_replays(self):
        with TemporaryDirectory() as tmp:
            bundle = Path(tmp)/"bundle"
            variants = prepare(ROOT, TASK.name, bundle)["variants"]
            self.assertEqual(len(variants), 2)
            for variant, record in variants.items():
                self.assertEqual(record["reference_score"], 100)
                revised = bundle/"evaluator"/variant
                points, checks = score(revised, self.results)
                self.assertLess(points, 100)
                self.assertEqual(checks["diag_fit"]["matched_rows"], 1)
                for key in ("diag_residual", "diag_vpc"):
                    self.assertEqual(checks[key]["credit"], int(variant == "validation_shift"))
