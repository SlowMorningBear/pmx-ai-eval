"""Local Pi setup, selection, failure accounting and resume without a model or network."""
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from harness import local_pi as lp, score_matrix


class LocalPiTests(unittest.TestCase):
    def setUp(self):
        self.directory = TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.api = {
            "/v1/models": {"data": [{"id": "qwen-test"}, {"id": "other"}]},
            "/api/tags": {"models": [{"name": "qwen-test", "digest": "aaa",
                                      "details": {"quantization_level": "Q4_K_M"}}]},
            "/api/version": {"version": "fixture"},
        }
        mocked = patch.object(lp, "_get", side_effect=lambda url, path: self.api[path])
        self.get = mocked.start()
        self.addCleanup(mocked.stop)
        env = patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)
        self.fake = self.root / "pi fixture.py"
        self.fake.write_text("""#!/usr/bin/env python3
import json,sys
from pathlib import Path
if "--version" in sys.argv:
    print("fixture")
    raise SystemExit
def event(reason):
    print(json.dumps(dict(type="message_end", message=dict(role="assistant",
        model="qwen-test",provider="pmx-local",stopReason=reason,errorMessage="Connection error."))))
event("toolUse")
if Path("prompt.md").exists() and Path(__file__).with_name("disconnect").exists():
    event("error")
else:
    event("stop")
""", encoding="utf-8")
        self.args = SimpleNamespace(command="run", sample="three", seed=42, selection=None,
                                    pi=str(self.fake), base_url="http://127.0.0.1:11434/v1",
                                    model=None, revision="test tag", thinking="low", timeout=10,
                                    execute_script=True, prepare_only=False, max_new_tasks=1, out=self.root / "out")

    def test_local_only_and_exact_model(self):
        for url in ("http://127.0.0.1:80@other/v1", "https://other/v1", "http://127.0.0.1:1234/v1?k=secret"):
            with self.assertRaises(ValueError):
                lp.identify(url, None, None)
        self.get.assert_not_called()
        url = self.args.base_url
        self.assertIn("Q4_K_M", lp.identify(url, None, None)[1])
        self.api["/v1/models"]["data"].append({"id": "qwen-test-2"})
        for model in (None, "qwen"):
            with self.assertRaisesRegex(ValueError, "one exact"):
                lp.identify(url, model, None)
        del self.api["/api/tags"]
        with self.assertRaisesRegex(ValueError, "revision"):
            lp.identify(url, "qwen-test", None)
        self.assertIn("user-supplied", lp.identify(url, "qwen-test", "tag")[1])

    def test_samples(self):
        samples = {name: lp.selection(lp.ROOT, name, 42) for name in lp.SAMPLES}
        self.assertEqual([len(v["task_ids"]) for v in samples.values()], [3, 10, 30, 80, 200])
        short = samples["three"]["task_ids"]
        balanced = samples["balanced30"]
        self.assertEqual(balanced["counts"]["split"], {"dev": 30})
        self.assertFalse(set(short).intersection(balanced["task_ids"]))
        snapshot = score_matrix.snapshot(lp.ROOT, balanced["task_ids"], "pilot")
        rows = {r["task_id"]: r for r in lp.pi._read(lp.ROOT / "catalog.json")["tasks"]}
        for value in ("easy", "standard", "hard"):
            domains = {rows[name]["domain"] for name, band in snapshot["task_bands"].items() if band == value}
            self.assertEqual(len(domains), 8)
        self.assertNotEqual(lp.selection(lp.ROOT, "random10", 41)["task_ids"], samples["random10"]["task_ids"])
        self.assertEqual(samples["stratified80"]["counts"]["design_difficulty"],
                         dict(foundational=8, standard=24, advanced=32, challenge=16))
        path = self.root / "plan.json"
        lp.pi._write(path, samples["random10"])
        self.assertEqual(lp.selection(lp.ROOT, None, 0, path), samples["random10"])

    def test_resume_pins_and_denominators(self):
        args = self.args
        self.assertEqual(lp.run(args)["pending"], 2)
        with self.assertRaisesRegex(ValueError, "exists"):
            lp.run(args)
        args.command = "status"
        self.get.reset_mock()
        self.assertEqual(lp.run(args)["attempts_recorded"], 1)
        self.get.assert_not_called()
        args.command = "resume"
        tag = self.api["/api/tags"]["models"][0]
        tag["digest"] = "bbb"
        with self.assertRaisesRegex(ValueError, "changed"):
            lp.run(args)
        tag["digest"] = "aaa"
        args.max_new_tasks = None
        report = lp.run(args)
        self.assertEqual(report["all"]["assigned"], 3)
        self.assertEqual(report["all"]["mean_all"], 0)
        self.assertIsNone(report["all"]["mean_completed"])
        self.assertEqual(lp.pi._read(args.out / "by_band.json")["hard/D2"]["submitted"], 0)

        self.get.reset_mock()
        args.command = "grade"
        self.assertEqual(lp.run(args), report)
        self.get.assert_not_called()

    def test_export_without_authoring(self):
        self.args.prepare_only = True
        self.args.execute_script = False
        self.args.max_new_tasks = None
        self.assertEqual(lp.run(self.args)["pending"], 3)
        work = self.args.out / "run"
        self.assertTrue((work / lp.pi.MANIFEST).is_file())
        self.assertFalse(list((work / lp.pi.LOGS).iterdir()))
        self.args.command = "resume"
        self.assertEqual(lp.run(self.args)["pending"], 0)

    def test_mid_turn_disconnect_and_orphan_process(self):
        (self.root / "disconnect").touch()
        self.args.max_new_tasks = None
        with self.assertRaisesRegex(ValueError, "provider_unavailable"):
            lp.run(self.args)
        self.args.command = "status"
        self.assertEqual(lp.run(self.args)["pending"], 2)
        receipt, = (self.args.out / "run/pi_logs").glob("d*/attempt.json")
        lp.pi._write(receipt, dict(status="running", process_group=os.getpid() if os.name == "nt" else os.getpgrp()))
        self.args.command = "resume"
        with self.assertRaisesRegex(ValueError, "still active"):
            lp.run(self.args)
