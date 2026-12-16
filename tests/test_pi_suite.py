"""Exercise the Pi protocol, pinned resume and native grading without a model service."""

import csv
import json
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from harness.pi_suite import (ROOT, _attempt, _config, _event_summary, _group_active,
                              _lock, _npm_entry, grade, run)


class PiSuiteTests(unittest.TestCase):
    def test_exclusive_lock_releases_on_exit(self):
        with TemporaryDirectory() as directory:
            out = Path(directory) / "out"
            with _lock(out):
                with self.assertRaisesRegex(ValueError, "Another run"):
                    with _lock(out):
                        self.fail("overlapping locks")
            with _lock(out):
                self.assertFalse(out.exists())

    def test_timeout_stops_agent_and_clears_resume_guard(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            script = root / "slow.py"
            script.write_text("import os, time; print(os.getpid(), flush=True); time.sleep(30)",
                              encoding="utf-8")
            config = dict(executable=sys.executable, launcher_args=[str(script)], timeout_seconds=1,
                          agent_dir=str(root), model="local", provider="fixture", thinking="low")
            result = _attempt(config, root, root / "logs", "test")
            self.assertEqual(result["status"], "timed_out")
            pid = int((root / "logs/events.jsonl").read_bytes())
            self.assertFalse(_group_active(pid))

    def test_npm_global_and_local_launchers(self):
        with TemporaryDirectory() as directory:
            root = Path(directory) / "Pi & test %PATH%"
            modules = root / "node_modules"
            package = modules / "@earendil-works/pi-coding-agent"
            package.mkdir(parents=True)
            (package / "package.json").write_text('{"bin":{"pi":"./cli.js"}}', encoding="utf-8")
            entry = package / "cli.js"
            entry.write_text('console.log(JSON.stringify(process.argv.slice(2)))', encoding="utf-8")
            for prefix in (root, modules / ".bin"):
                prefix.mkdir(exist_ok=True)
                shim = prefix / "pi.cmd"
                shim.write_text("@exit /b 1", encoding="utf-8")
                self.assertEqual(_npm_entry(shim), entry)
                if os.name == "nt":
                    args = SimpleNamespace(pi=str(shim), agent_dir=str(root), model="a&b %PATH%",
                                           provider="fixture", revision="test", thinking="low",
                                           timeout=5, smoke=True)
                    config = _config(args)
                    self.assertEqual(json.loads(config["pi_version"]), ["--version"])
                    _attempt(config, root, root / "logs", "test & more")
                    argv = json.loads((root / "logs/events.jsonl").read_bytes())
                    self.assertEqual(argv[argv.index("--model") + 1], args.model)
                    self.assertEqual(argv[-1], "test & more")

    def test_resumes_a_smoke_selection_and_grades_with_the_native_rubric(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            fixture = root / "pi fixture.py"
            gold = ROOT / "tasks/d1_tiera_006/grader/gold_solution"
            fixture.write_text(f"""#!/usr/bin/env python3
import json, shutil, sys
from pathlib import Path
if '--version' in sys.argv:
    print('pi-fixture 1')
    raise SystemExit(0)
assert '--no-session' in sys.argv and '--no-context-files' in sys.argv
assert '--no-mcp' in sys.argv and not Path('grader').exists()
if Path.cwd().name == 'd1_tiera_006':
    shutil.copy({str(gold / "solution.json")!r}, '.')
    shutil.copy({str(gold / "run_analysis.py")!r}, '.')
    payload = json.loads(Path('solution.json').read_text(encoding='utf-8'))
    Path('script_metrics.json').write_text(json.dumps(payload['metrics']))
message = dict(role='assistant', provider='fixture', model='local', stopReason='stop',
               thinkingLevel='low', usage=dict(input=12, output=4, totalTokens=16))
if Path.cwd().name == 'd5_tierc_131':
    message.update(stopReason='error', errorMessage='Task context limit reached')
print(json.dumps(dict(type='message_end', message=message)))
""", encoding="utf-8")
            options = SimpleNamespace(pi=str(fixture), agent_dir=str(root),
                                      provider="fixture", model="local", revision="case fixture",
                                      thinking="low", timeout=5, smoke=True)
            out = root / "result"
            config = _config(options)
            first = run(ROOT, out, config, max_new=1)
            self.assertEqual(first["assigned"], 3)
            self.assertEqual(first["pending"], 2)
            with self.assertRaisesRegex(ValueError, "Finish the selected tasks"):
                grade(ROOT, out)
            with self.assertRaisesRegex(ValueError, "run settings changed"):
                run(ROOT, out, {**config, "thinking": "medium"})
            early_log = out / "pi_logs/d1_tiera_006/attempt.json"
            archived = early_log.read_bytes()

            completed = run(ROOT, out, config)
            self.assertEqual(completed["pending"], 0)
            self.assertEqual(completed["solutions_present"], 1)
            self.assertEqual(early_log.read_bytes(), archived)
            self.assertEqual(len(list((out / "pi_logs").glob("preflight-*"))), 1)

            summary = grade(ROOT, out)
            self.assertEqual(summary["replay_completed"], 1)
            self.assertEqual(summary["overall"]["mean_score"], 33.33)
            self.assertEqual(summary["by_design_difficulty"]["foundational"]["mean_score"], 100)
            self.assertEqual(summary["pi_authoring"]["reported_total_tokens"], 48)
            self.assertEqual(summary["submission_outcomes"]["mean_score_on_completed_replays"], 100)
            with (out / "results.csv").open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 3)
            self.assertEqual(summary["primary_signals"]["choices"]["assigned"], 2)
            self.assertEqual(summary["primary_signals"]["choices"]["no_replay"], 2)
            self.assertEqual(rows[0]["signal_kind"], "count")
            self.assertEqual(rows[1]["choice_result"], "NO_REPLAY")
            self.assertEqual(rows[0]["total_tokens"], "16")
            self.assertEqual(rows[0]["reported_thinking_levels"], "low")
            self.assertEqual(rows[1]["agent_status"], "no_model_response")
            self.assertEqual(rows[1]["hard_gates"], "MISSING_SOLUTION_JSON")

            selection = root / "custom.json"
            selected = {"task_ids": ["d5_tierc_131", "d1_tiera_006"]}
            selection.write_text(json.dumps(selected), encoding="utf-8")
            custom_out = root / "custom"
            custom_config = {**config, "smoke": False}
            partial = run(ROOT, custom_out, custom_config, max_new=1, selection=selection)
            self.assertEqual((partial["assigned"], partial["pending"]), (2, 1))
            self.assertEqual((custom_out / "selection.json").read_bytes(), selection.read_bytes())
            revised = root / "revised.json"
            revised.write_text(json.dumps({"task_ids": ["d1_tiera_006"]}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "run settings changed"):
                run(ROOT, custom_out, custom_config, selection=revised)
            resumed = run(ROOT, custom_out, custom_config, selection=custom_out / "selection.json")
            self.assertEqual(resumed["pending"], 0)
            self.assertFalse((custom_out / "d7_tierc_176").exists())

    def test_counts_only_authoritative_assistant_usage_events(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "events.jsonl"
            message = {"role": "assistant", "provider": "local", "model": "exact-model",
                       "stopReason": "toolUse", "usage": {"input": 10, "output": 1, "totalTokens": 11}}
            events = [
                {"type": "message_end", "message": message},
                {"type": "turn_end", "message": message},
                {"type": "agent_end", "messages": [message]},
                {"type": "message_end", "message": {"role": "assistant", "stopReason": "stop"}},
                {"type": "message_end", "message": "not a message"},
            ]
            path.write_text("\n".join(json.dumps(event) for event in events) + "\n")
            result = _event_summary(path)
            self.assertEqual(result["assistant_turns"], 2)
            self.assertEqual(result["turns_with_token_usage"], 1)
            self.assertEqual(result["observed_models"], [("local", "exact-model")])
            self.assertEqual(result["total_tokens"], 11)
            path.write_text(json.dumps(events[3]) + "\n")
            self.assertIsNone(_event_summary(path)["total_tokens"])


if __name__ == "__main__":
    unittest.main()
