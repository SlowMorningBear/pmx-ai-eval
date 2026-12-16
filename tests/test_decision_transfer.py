"""Check causal attribution of matched source changes and full-workflow qualification."""
from copy import deepcopy
import gzip
import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from harness.decision_transfer import submitted_qc
from harness.catalog_transfer import CHANGES, ROOT, RENAL, TRIAL, _qualify_transfer, grade, prepare


class DecisionTransfers(unittest.TestCase):
    def test_renal_pair(self):
        sealed = json.loads((ROOT / "docs/coverage/reviews/decision/independent.json").read_text())
        with TemporaryDirectory() as d:
            bundle = Path(d) / "paired"
            variants = prepare(ROOT, RENAL, bundle)["variants"]
            self.assertEqual(len(variants), 2)
            for name, edit in variants.items():
                task = bundle / "evaluator" / name
                subject = edit["subject"]
                expected = sealed["withdrawals"][subject]
                self.assertEqual(edit["nominal_h"], expected["nominal_h"])
                self.assertEqual(edit["reference_score"], 100)
                original = bundle / "baseline" / "data"
                for p in original.iterdir():
                    if p.name != "sample_adjudication.csv":
                        self.assertEqual(p.read_bytes(), (task / "data" / p.name).read_bytes())
                truth = json.loads((task / "grader/ground_truth.json").read_text())
                added = [r for r in truth["expected_sample_actions"] if r["usubjid"] == subject]
                self.assertEqual(sorted((r["period"], r["nominal_h"]) for r in added),
                                 [(1,h) for h in (36,48,72,96)])
                unresolved = [s["nominal_h"] for r in truth["retained_pk_issues"]
                              if r["usubjid"] == subject for s in r["affected_samples"]]
                self.assertEqual(unresolved, [24] if subject.endswith("0009") else [])
                out = json.loads((task / "grader/gold_solution/solution.json").read_text())
                evidence = out["benchmark_evidence"]
                def severe(group):
                    row, = [r for r in evidence[group] if r["stratum"] == "SEVERE"]
                    return row
                group = severe("special_population_exposure")
                self.assertAlmostEqual(group["gmean_auc_window_per_mg"], expected["severe_gm"], delta=5.1e-7)
                self.assertAlmostEqual(group["ratio_to_reference"], expected["ratio"], delta=5.1e-7)
                bounds = severe("renal_missingness_bounds")
                self.assertEqual(bounds["direction_stability"], expected["direction"])
                for side in ("lower", "upper"):
                    self.assertAlmostEqual(bounds["ratio_"+side], expected[side], delta=1e-9)

    def test_replay_does_not_repair_the_delivered_record(self):
        with TemporaryDirectory() as d:
            folder = Path(d)
            bundle = folder / "paired"
            prepare(ROOT, RENAL, bundle)
            submission = folder / "submission"
            shutil.copytree(ROOT / "tasks" / RENAL / "grader/gold_solution", submission)
            path = submission / "solution.json"
            payload = json.loads(path.read_text())
            payload["data_exclusion_log"].pop()
            path.write_text(json.dumps(payload))
            report = grade(ROOT, bundle, submission)
            self.assertEqual(report["baseline"]["details"]["replay_status"], "completed")
            self.assertFalse(report["decision_evidence_qualification"]["passed"])
            self.assertEqual(report["decision_evidence_qualification"]["issues"],
                             {"baseline": ["submitted_sample_actions"]})

    def test_submitted_qc(self):
        for task in (RENAL, TRIAL):
            folder = ROOT / "tasks" / task / "grader"
            truth = json.loads((folder/"ground_truth.json").read_text())
            answer = json.loads((folder/"gold_solution/solution.json").read_text())
            answer["data_exclusion_log"].reverse()
            self.assertEqual(submitted_qc(truth, answer), [])
            answer["data_exclusion_log"].pop()
            answer["operations_review"]["n_confirmed_samples_excluded"] -= 1
            answer["pk_tail_review"]["sensitivity"]["n_profiles"] += 1
            self.assertEqual(submitted_qc(truth, answer), [
                "submitted_operations_review", "submitted_sample_actions", "submitted_pk_tail_review"])

    def test_joint_report(self):
        # Copied reports are fixtures for the diagnostic rule only.
        with gzip.open(ROOT / "docs/calibration/v3_full_reference_report.json.gz") as f:
            rows = {r["task_id"]: r["report"] for r in json.load(f)["results"]}
        for task, target in [(RENAL, "renal_missingness_bounds"), (TRIAL, "trial_exposure")]:
            report = rows[task]
            a, b = CHANGES[task]
            ok = dict(task_id=task, submitted_qc_issues=[], baseline=report, variants={a:report,b:deepcopy(report)})

            def assess(item):
                _qualify_transfer(item)
                return item["decision_evidence_qualification"]

            self.assertTrue(assess(ok)["passed"])
            for error in ("omit", "gate", "partial", "missing", "ops", "tail"):
                with self.subTest(task=task, error=error):
                    copy = deepcopy(ok)
                    row = copy["variants"][b]
                    details = row["details"]
                    if error == "omit":
                        del copy["variants"][b]
                    elif error == "gate":
                        row["hard_gates_triggered"] = ["HALLUCINATED_METRIC"]
                    elif error == "partial":
                        details["evidence_checks"][target]["status"] = "PARTIAL"
                    elif error == "missing":
                        del details["evidence_checks"][target]
                    elif error == "ops":
                        details["operations_review"]["checks"]["n_confirmed_samples_excluded"] = False
                    else:
                        details["pk_tail_review"]["reported_signal_count"] += 1
                    result = assess(copy)
                    self.assertFalse(result["passed"])
                    self.assertEqual(list(result["issues"]), [b])
