import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.stats import t

from harness.catalog_transfer import GOLD, ROOT, grade, prepare


TASK_ID = "d5_tierc_128"


def _observed_evidence(path):
    with (path / GOLD / "solution.json").open(encoding="utf-8") as stream:
        return json.load(stream)["benchmark_evidence"]


class CatalogTransferTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = TemporaryDirectory()
        cls.addClassCleanup(cls.directory.cleanup)
        cls.root = Path(cls.directory.name)
        cls.bundle = cls.root / "study"
        cls.task = ROOT / "tasks" / TASK_ID
        cls.manifest = prepare(ROOT, TASK_ID, cls.bundle)

    def test_variants_match_an_independent_subject_fixed_effect_fit(self):
        original = _observed_evidence(self.task)
        observed = {row["usubjid"] for row in original["population"] if row["included_in_primary_pairs"]}
        self.assertEqual(len(observed), 24)
        self.assertFalse((self.bundle / "baseline/grader").exists())
        for name, variant in self.manifest["variants"].items():
            with self.subTest(name=name):
                removed = {period["usubjid"] for period in variant["test_periods"]}
                ids = sorted(observed - removed)
                result = _observed_evidence(self.bundle / "evaluator" / name)
                self.assertEqual(len(result["source_decisions"]), 9)
                self.assertEqual({r["n"] for r in result["source_summary"]}, {len(ids)})
                counts = {r["view"]: r["excluded"] for r in result["source_summary"]}
                self.assertEqual(counts, {
                    "confirmed_sample_loss": dict(A=30, B=29, S=30),
                    "reconciled_administered_dose": dict(A=2, B=1, S=2),
                    "withdraw_retraction": dict(A=2, B=2, S=2),
                    "advance_retraction": dict(A=1, B=1, S=2),
                }[name])
                if name == "reconciled_administered_dose":
                    self.assertEqual(result["source_samples"], original["source_samples"])
                scope = {row["usubjid"] for row in result["population"] if row["included_in_primary_pairs"]}
                self.assertEqual(scope, set(ids))
                rows = [row for row in original["subject_exposure"] if row["usubjid"] in scope]
                fixed = np.eye(len(ids))[[ids.index(row["usubjid"]) for row in rows]]
                design = np.column_stack((fixed, [row["period"] == 2 for row in rows],
                                          [row["treatment_role"] == "T" for row in rows]))
                covariance = np.linalg.inv(design.T @ design)
                for field, endpoint in (("auclast_h_ng_ml", "AUCLAST"), ("cmax_ng_ml", "CMAX")):
                    y = np.log([row[field] for row in rows])
                    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
                    residual = y - design @ beta
                    df = len(y) - design.shape[1]
                    se = np.sqrt(np.dot(residual, residual) / df * covariance[-1, -1])
                    margin = t.ppf(.95, df) * se
                    expected, = (row for row in result["crossover_interval_audit"]
                                 if row["scenario"] == "OBSERVED" and row["endpoint"] == endpoint)
                    self.assertEqual(df, expected["residual_df"])
                    self.assertAlmostEqual(se, expected["log_treatment_se"], places=12)
                    self.assertAlmostEqual(np.exp(beta[-1] - margin), expected["ci90_lower"], places=12)
                    self.assertAlmostEqual(np.exp(beta[-1] + margin), expected["ci90_upper"], places=12)

    def test_grade_reuses_the_script_and_catches_wrong_revised_denominators(self):
        submission = self.root / "submission"
        submission.mkdir()
        solution = json.loads((self.task / GOLD / "solution.json").read_text(encoding="utf-8"))
        solution["execution_metadata"]["supporting_code"] = ["denominator.py"]
        (submission / "solution.json").write_text(json.dumps(solution), encoding="utf-8")
        (submission / "denominator.py").write_text("EXPECTED_PAIRS = 24\n", encoding="utf-8")
        source = (self.task / GOLD / "run_analysis.py").read_text(encoding="utf-8")
        mutation = """
from denominator import EXPECTED_PAIRS
artifact = Path('solution.json')
answer = json.loads(artifact.read_text())
if answer['metrics']['n_primary_pairs'] != EXPECTED_PAIRS:
    evidence = answer['benchmark_evidence']
    for interval in evidence['crossover_interval_audit']:
        summaries = [row for row in evidence['crossover_sequence_summary']
                     if row['scenario'] == interval['scenario'] and row['endpoint'] == interval['endpoint']]
        n1, n2 = (row['n_randomized'] for row in summaries)
        variance = interval['pooled_log_contrast_variance']
        se = math.sqrt(variance * (1 / n1 + 1 / n2)) / 2
        margin = crossover_student_t.ppf(.95, interval['residual_df']) * se
        effect = interval['log_treatment_effect']
        interval.update(log_treatment_se=se, ci90_lower=math.exp(effect - margin),
                        ci90_upper=math.exp(effect + margin))
    artifact.write_text(json.dumps(answer))
"""
        (submission / "run_analysis.py").write_text(source + mutation, encoding="utf-8")
        report = grade(ROOT, self.bundle, submission)
        self.assertEqual(report["baseline"]["final_score"], 100)
        self.assertEqual(report["status"], "COMPLETED")
        self.assertEqual(set(report["supporting_code_sha256"]), {"denominator.py"})
        for name, revised in report["variants"].items():
            if name in {"advance_retraction", "withdraw_retraction"}:
                # This control mutates the interval only when the primary pair count changes.
                self.assertEqual(revised["final_score"], 100)
                self.assertFalse(revised["hard_gates_triggered"])
                continue
            self.assertFalse(revised["hard_gates_triggered"])
            self.assertLess(revised["final_score"], 100)
            checks = revised["details"]["evidence_checks"]
            self.assertEqual(checks["crossover_sequence_summary"]["status"], "PASS")
            self.assertEqual(checks["crossover_interval_audit"]["status"], "FAIL")

    def test_rejects_changed_bundle_and_records_missing_submission(self):
        missing = grade(ROOT, self.bundle, self.root / "missing")
        self.assertEqual(missing["status"], "BASELINE_FAILED")
        self.assertEqual(missing["variants"], {})
        self.assertIn("MISSING_SOLUTION_JSON", missing["baseline"]["hard_gates_triggered"])
        ledger = self.bundle / "evaluator/confirmed_sample_loss/data/sample_adjudication.csv"
        original = ledger.read_bytes()
        try:
            ledger.write_bytes(original + b"\n")
            with self.assertRaisesRegex(ValueError, "frozen transfer files changed"):
                grade(ROOT, self.bundle, self.root / "missing")
        finally:
            ledger.write_bytes(original)
