"""Hand-worked checks for the rubric-3 comparison protocol."""

import json
from pathlib import Path
import tempfile
import unittest

from harness.regression import MANIFEST, suite_fingerprint
from harness.score_matrix import ROOT, SLOTS, WEIGHTS, aggregate, lock_runs, read, receipt, snapshot


def save(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))


class MatrixTest(unittest.TestCase):
    def setUp(self):
        working = tempfile.TemporaryDirectory()
        self.addCleanup(working.cleanup)
        self.runs = Path(working.name)
        self.names = read(ROOT / "docs/calibration/phase2/smoke6.json")["task_ids"]
        fingerprint = suite_fingerprint(ROOT, self.names)
        for slot in SLOTS:
            save(self.runs / slot / MANIFEST, {
                "format": 1, "benchmark_sha256": fingerprint,
                "rubric_version": 3, "task_ids": self.names, "agent": "fixture", "agent_revision": slot,
            })
        self.lock = lock_runs(ROOT, self.runs, "smoke", "once")
        for slot in SLOTS:
            save(self.runs / slot / "attempts.json", {
                "phase": "smoke", "run_id": "once",
                "manifest_sha256": self.lock["packages"][slot]["sha256"],
                "attempts": [{"task_id": name, "status": "finished"} for name in self.names],
            })
            for name in self.names:
                save(self.runs / slot / name / "diagnostics.json", {
                    "task_id": name, "rubric_version": 3, "hard_gates_triggered": [],
                    "failure_classes": [], "dimension_scores": WEIGHTS, "final_score": 100,
                    "details": {"grading_mode": "replay", "replay_status": "completed"},
                })

                save(self.runs / slot / name / "solution.json", {})
                self.seal(slot, name)

    def seal(self, slot, name):
        folder = self.runs / slot
        event = next(e for e in read(folder / "attempts.json")["attempts"] if e["task_id"] == name)
        save(folder / "receipts" / (name + ".json"), receipt(self.lock, slot, name, event, folder / name))

    def report(self):
        return aggregate(ROOT, self.runs, self.lock)

    def test_missing_solution_is_zero_but_outage_and_missing_grade_are_pending(self):
        example = self.runs / "low" / self.names[0] / "diagnostics.json"
        failure = read(example)
        failure.update(final_score=0, hard_gates_triggered=["MISSING_SOLUTION_JSON"],
                       dimension_scores=dict.fromkeys(WEIGHTS, 0), details={"grading_mode": "replay"})
        save(example, failure)
        (example.parent / "solution.json").unlink()
        self.seal("low", self.names[0])
        report = self.report()
        self.assertTrue(report["complete"])
        self.assertFalse(report["headline_eligible"])
        easy = report["matrix"]["low"]["easy"]
        self.assertEqual((easy["mean_assigned"], easy["mean_replayed"]), (50, 100))
        delta = report["paired_differences"]["middle_minus_low"]["easy"]
        self.assertEqual((delta["assigned_difference"], delta["both_replayed_difference"]), (50, 0))
        ledger = self.runs / "low/attempts.json"
        log = read(ledger)
        log["attempts"][0].update(status="infrastructure", reason="outage")
        save(ledger, log)
        with self.assertRaises(ValueError):
            self.report()
        (self.runs / "low/receipts" / (self.names[0] + ".json")).unlink()
        save(ledger, log)
        report = self.report()
        self.assertFalse(report["complete"])
        self.assertIsNone(report["matrix"]["low"]["easy"]["mean_assigned"])
        self.assertIsNone(report["paired_differences"]["middle_minus_low"]["easy"]["assigned_difference"])
        example.unlink()
        log["attempts"][0].update(status="finished", previous={"status": "infrastructure", "reason": "outage"})
        save(ledger, log)
        self.assertTrue(self.report()["ledger"]["low"][self.names[0]]["awaiting_grading"])

    def test_manifest_identity_and_attempt_provenance(self):
        manifest = self.runs / "low" / MANIFEST
        data = read(manifest)
        for update in ({"agent_revision": "drift"}, {"benchmark_sha256": "other"},
                       {"task_ids": self.names + self.names}, {"agent_revision": "high"},
                       {"rubric_version": 2}):
            save(manifest, {**data, **update})
            with self.assertRaises(ValueError):
                self.report()
        save(manifest, data)
        ledger = self.runs / "low/attempts.json"
        log = read(ledger)
        for update in ({"run_id": "repeat"}, {"phase": "primary"},
                       {"attempts": log["attempts"] * 2}, {"manifest_sha256": "wrong"}):
            save(ledger, {**log, **update})
            with self.assertRaises(ValueError):
                self.report()

    def test_rejects_reference_replays_and_invalid_scores(self):
        path = self.runs / "low" / self.names[0] / "diagnostics.json"
        data = read(path)
        for update in ({"final_score": float("nan")}, {"final_score": 101}, {"final_score": 10},
                       {"task_id": self.names[1]}, {"rubric_version": 2},
                       {"details": {**data["details"], "replay_source": "shipped_reference"}}):
            save(path, {**data, **update})
            self.seal("low", self.names[0])
            with self.assertRaises(ValueError):
                self.report()

    def test_pi_outages_and_absent_packages(self):
        for sealed in self.runs.glob("*/receipts/*.json"):
            sealed.unlink()
        manifest = self.runs / "low" / MANIFEST
        save(manifest, {**read(manifest), "pi": {"model": "fixture"}})
        (self.runs / "high" / MANIFEST).unlink()
        self.lock = lock_runs(ROOT, self.runs, "smoke", "pi-test")
        (self.runs / "middle/attempts.json").unlink()
        path = self.runs / "low/pi_logs" / self.names[0] / "attempt.json"
        save(path, {"status": "provider_unavailable"})
        report = self.report()
        self.assertEqual(report["matrix"]["high"]["easy"]["attempted"], 0)
        self.assertIsNone(report["matrix"]["low"]["easy"]["mean_assigned"])
        save(path, {"status": "model_mismatch"})
        with self.assertRaises(ValueError):
            self.report()

    def test_swapped_receipts_and_changed_submission_are_rejected(self):
        name = self.names[0]
        path = self.runs / "low" / "receipts" / (name + ".json")
        original = read(path)
        save(path, read(self.runs / "high" / "receipts" / path.name))
        with self.assertRaises(ValueError):
            self.report()
        save(path, original)
        save(self.runs / "low" / name / "solution.json", {"version": "changed"})
        with self.assertRaises(ValueError):
            self.report()

    def test_sample_cannot_be_primary(self):
        with self.assertRaises(ValueError):
            snapshot(ROOT, self.names, "primary")
        with self.assertRaises(ValueError):
            snapshot(ROOT, self.names, "repeat")

    def test_full_roster_and_repeat_registration(self):
        catalog = read(ROOT / "catalog.json")["tasks"]
        names = sorted(r["task_id"] for r in catalog)
        repeat = sorted(n for level in ("foundational", "standard", "advanced")
                        for n in [r["task_id"] for r in catalog if r["design_difficulty"] == level][:6])
        settings = {s: {"agent": "fixture", "revision": s, "harness_version": "1", "effort": s,
                        "model": "fixture", "backend": "test", "tools": "none", "budget": "1 min",
                        "access": "isolated"} for s in SLOTS}
        registration = {"repeat_task_ids": repeat, "packages": settings}

        def prepare(runs, selected):
            save(runs / "registration.json", registration)
            fingerprint = suite_fingerprint(ROOT, selected)
            for slot in SLOTS:
                save(runs / slot / MANIFEST, {
                    "format": 1, "benchmark_sha256": fingerprint, "task_ids": selected,
                    "rubric_version": 3, "agent": "fixture", "agent_revision": slot,
                })

        runs = self.runs / "full"
        prepare(runs, names)
        primary = lock_runs(ROOT, runs, "primary", "main")
        for slot, points in zip(SLOTS, [0, 10, 20]):
            folder = runs / slot
            events = [{"task_id": n, "status": "finished"} for n in names]
            save(folder / "attempts.json", {"phase": "primary", "run_id": "main",
                                          "manifest_sha256": primary["packages"][slot]["sha256"],
                                          "attempts": events})
            for event in events:
                name = event["task_id"]
                case = folder / name
                save(case / "solution.json", {"fixture": name})
                save(case / "diagnostics.json", {
                    "task_id": name, "rubric_version": 3, "hard_gates_triggered": [], "failure_classes": [],
                    "details": {"grading_mode": "replay", "replay_status": "completed"},
                    "dimension_scores": {**WEIGHTS, "calculation": points}, "final_score": 75 + points,
                })
                save(folder / "receipts" / (name + ".json"), receipt(primary, slot, name, event, case))
        report = aggregate(ROOT, runs, primary)
        self.assertTrue(report["headline_eligible"])
        for slot, score in zip(SLOTS, [75, 85, 95]):
            cells = list(report["matrix"][slot].values())
            self.assertEqual([c["assigned"] for c in cells], [40, 64, 96])
            self.assertEqual([c["mean_assigned"] for c in cells], [score] * 3)
        repeat_runs = self.runs / "repeated"
        prepare(repeat_runs, repeat)
        lock_runs(ROOT, repeat_runs, "repeat", "second", primary)
        settings["high"]["model"] = "drift"
        save(repeat_runs / "registration.json", registration)
        with self.assertRaises(ValueError):
            lock_runs(ROOT, repeat_runs, "repeat", "second", primary)
