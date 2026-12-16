"""Run the public benchmark in fresh, resumable Pi CLI sessions on Windows, macOS or Linux."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import shutil
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory, mkdtemp
from time import monotonic

from harness import manual_suite
from harness.leaderboard import aggregate_leaderboard
from harness.regression import MANIFEST, suite_fingerprint


ROOT = manual_suite.ROOT
LOGS = "pi_logs"
SMOKE = ("d1_tiera_006", "d5_tierc_131", "d7_tierc_180")
PROMPT = (
    "Read prompt.md and complete this one benchmark task in your current directory. "
    "Use only its public inputs. Generate solution.json and script_metrics.json with an analysis script. "
    "Use a workspace-relative execution_metadata.script_path. If the script needs local Python or R "
    "helpers, list their workspace-relative paths under execution_metadata.supporting_code."
)
BASE_FLAGS = (
    "--mode", "json", "--no-session", "--offline", "--no-approve", "--no-context-files",
    "--no-extensions", "--no-mcp", "--no-skills", "--no-prompt-templates", "--no-themes",
    "--tools", "read,bash,edit,write",
)
TOKEN_KEYS = {"input": "input_tokens", "output": "output_tokens", "totalTokens": "total_tokens"}
UNAVAILABLE = ("econnrefused", "connection refused", "fetch failed", "network unreachable",
               "connection error", "connection reset", "econnreset", "socket hang up")


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path, payload):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


@contextmanager
def _lock(out):
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.with_name(f".{out.name}.lock").open("a+b") as lock:
        try:
            if os.name == "nt":
                import msvcrt

                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except (BlockingIOError, PermissionError) as error:
            raise ValueError(f"Another run or grader is active for {out}.") from error
        yield


def _npm_entry(shim):
    # npm uses prefix/pi.cmd globally and node_modules/.bin/pi.cmd locally.
    modules = shim.parent.parent if shim.parent.name == ".bin" else shim.parent / "node_modules"
    for scope in ("@earendil-works", "@mariozechner"):
        package = modules / scope / "pi-coding-agent"
        metadata = package / "package.json"
        if metadata.is_file():
            entry = package / _read(metadata)["bin"]["pi"]
            if entry.is_file():
                return entry
    raise ValueError(f"Cannot locate the npm Pi entry point for {shim}. Use an npm install or pi.exe.")


def _launcher(command):
    command = os.path.expanduser(command)
    path = Path(command)
    if path.suffix.lower() == ".py" and path.is_file():
        return [sys.executable, str(path.absolute())]
    executable = shutil.which(command)
    if not executable:
        raise ValueError(f"Pi executable {command!r} is unavailable.")
    path = Path(executable).absolute()
    if os.name == "nt":
        # Some Python versions find npm's extensionless Unix shim first.
        if not path.suffix and path.with_suffix(".cmd").is_file():
            path = path.with_suffix(".cmd")
        if path.suffix.lower() in (".cmd", ".bat"):
            # Avoid cmd.exe expansion of prompts, model names and paths.
            node = path.parent / "node.exe"
            if not node.is_file():
                found = shutil.which("node.exe")
                if not found:
                    raise ValueError("Node.js is required for the npm Pi launcher.")
                node = Path(found).absolute()
            return [str(node), str(_npm_entry(path))]
    return [str(path)]


def _command(config):
    return [config["executable"], *config.get("launcher_args", []), *BASE_FLAGS,
            "--agent-dir", config["agent_dir"], "--provider", config["provider"],
            "--model", config["model"], "--thinking", config["thinking"]]


def _group_active(group):
    if os.name == "nt":
        # Windows os.kill(pid, 0) would terminate the process. Probe only.
        import _winapi

        try:
            handle = _winapi.OpenProcess(_winapi.SYNCHRONIZE, False, group)
        except OSError as error:
            if error.winerror == 87:  # ERROR_INVALID_PARAMETER, no such PID
                return False
            raise
        try:
            return _winapi.WaitForSingleObject(handle, 0) == _winapi.WAIT_TIMEOUT
        finally:
            _winapi.CloseHandle(handle)
    try:
        os.killpg(group, 0)
    except ProcessLookupError:
        return False
    return True


def _stop_process(process):
    if os.name == "nt":
        if process.poll() is None:
            try:
                taskkill = Path(os.environ["SystemRoot"]) / "System32/taskkill.exe"
                subprocess.run([taskkill, "/PID", str(process.pid), "/T", "/F"],
                               capture_output=True, timeout=10, check=True)
            except (OSError, subprocess.SubprocessError):
                process.kill()
        process.wait()
        return

    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=3)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()


def _event_summary(path):
    models, thinking, backend_thinking = set(), set(), set()
    turns = successful = with_usage = 0
    unavailable = terminal_connection_error = False
    totals = dict.fromkeys(TOKEN_KEYS, 0)
    with path.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            try:
                event = json.loads(line)
            except ValueError:
                continue
            if not isinstance(event, dict) or event.get("type") != "message_end":
                continue
            message = event.get("message", {})
            if not isinstance(message, dict) or message.get("role") != "assistant":
                continue
            turns += 1
            terminal_connection_error = False
            if message.get("stopReason") == "error":
                error = str(message.get("errorMessage", "")).lower()
                terminal_connection_error = any(marker in error for marker in UNAVAILABLE)
                unavailable |= terminal_connection_error
            if message.get("stopReason") in ("stop", "toolUse", "length"):
                successful += 1
                if message.get("provider") and message.get("model"):
                    models.add((message["provider"], message["model"]))
                if message.get("thinkingLevel"):
                    thinking.add(message["thinkingLevel"])
                if message.get("providerThinkingLevel"):
                    backend_thinking.add(message["providerThinkingLevel"])
            usage = message.get("usage") or {}
            if (isinstance(usage, dict) and
                    all(type(usage.get(key)) is int and usage[key] >= 0 for key in TOKEN_KEYS)
                    and usage["totalTokens"]):
                with_usage += 1
                for key in totals:
                    totals[key] += usage[key]
    return {"observed_models": sorted(models), "reported_thinking_levels": sorted(thinking),
            "provider_thinking_levels": sorted(backend_thinking),
            "assistant_turns": turns, "successful_model_turns": successful,
            "terminal_connection_error": terminal_connection_error,
            "turns_with_token_usage": with_usage, "connection_failure_seen": unavailable,
            **{label: totals[key] if with_usage else None for key, label in TOKEN_KEYS.items()}}


def _attempt(config, workspace, logs, prompt):
    logs.mkdir(parents=True, exist_ok=True)
    _write(logs / "attempt.json", {"status": "running"})
    start = monotonic()
    status = "exited"
    error = None
    returncode = None
    try:
        with (logs / "events.jsonl").open("wb") as events, (logs / "stderr.log").open("wb") as errors:
            environment = os.environ.copy()
            environment["PATH"] = str(Path(sys.executable).parent) + os.pathsep + environment.get("PATH", "")
            session = ({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
                       if os.name == "nt" else {"start_new_session": True})
            process = subprocess.Popen([*_command(config), prompt], cwd=workspace, stdin=subprocess.DEVNULL,
                                       stdout=events, stderr=errors, env=environment, **session)
            try:
                _write(logs / "attempt.json", {"status": "running", "process_group": process.pid})
                returncode = process.wait(timeout=config["timeout_seconds"])
            except subprocess.TimeoutExpired:
                status = "timed_out"
                _stop_process(process)
                returncode = process.returncode
            except (KeyboardInterrupt, OSError):
                status = "interrupted"
                _stop_process(process)
                returncode = process.returncode
                raise
    except OSError as exc:
        status, error = "launch_failed", str(exc)
    finally:
        event_file = logs / "events.jsonl"
        observation = _event_summary(event_file) if event_file.is_file() else {}
        expected = [(config["provider"], config["model"])]
        if observation.get("observed_models") and observation["observed_models"] != expected:
            status = "model_mismatch"
        elif status == "exited":
            if observation["terminal_connection_error"]:
                status = "provider_unavailable"
            elif not observation["successful_model_turns"]:
                status = "provider_unavailable" if observation["connection_failure_seen"] else "no_model_response"
            elif returncode != 0:
                status = "agent_error"
            else:
                status = "finished"
        outcome = {"status": status, "returncode": returncode, "error": error,
                   "seconds": round(monotonic() - start, 3), **observation}
        _write(logs / "attempt.json", outcome)
    return outcome


def _attempts(out, task_ids):
    results = {}
    for task in task_ids:
        path = out / LOGS / task / "attempt.json"
        if path.is_file():
            results[task] = _read(path)
    return results


def _progress(out, task_ids):
    attempts = _attempts(out, task_ids)
    reported = [receipt["total_tokens"] for receipt in attempts.values()
                if receipt.get("total_tokens") is not None]
    return {"assigned": len(task_ids), "attempts_recorded": len(attempts),
            "pending": len(task_ids) - len(attempts),
            "by_agent_status": dict(Counter(r["status"] for r in attempts.values())),
            "solutions_present": sum((out / task / "solution.json").is_file() for task in task_ids),
            "tasks_with_reported_token_usage": len(reported),
            "reported_total_tokens": sum(reported) if reported else None}


def _config(args):
    executable, *launcher_args = _launcher(args.pi)
    version = subprocess.run([executable, *launcher_args, "--version"], capture_output=True,
                             encoding="utf-8", timeout=15, check=True).stdout.strip()
    directory = Path(args.agent_dir).expanduser().resolve()
    hashes = {name: sha256((directory / name).read_bytes()).hexdigest()
              for name in ("models.json", "settings.json") if (directory / name).is_file()}
    return {"executable": executable, "pi_version": version,
            **({"launcher_args": launcher_args} if launcher_args else {}),
            "python_executable": sys.executable, "python_version": platform.python_version(),
            "provider": args.provider, "model": args.model, "agent_dir": str(directory),
            "settings_sha256": hashes, "thinking": args.thinking, "timeout_seconds": args.timeout,
            "smoke": args.smoke, "revision": args.revision, "flags": list(BASE_FLAGS),
            "task_prompt": PROMPT}


def _initialize(repo, out, config, selection_bytes):
    with TemporaryDirectory(prefix=".pmx-pi-preparing-", dir=out.parent) as directory:
        staging = Path(directory)
        selection = repo / "catalog.json"
        if config["smoke"]:
            selection = staging / "selection.json"
            _write(selection, {"task_ids": list(SMOKE), "rubric_version": 3})
        if selection_bytes is not None:
            selection = staging / "selection.json"
            payload = json.loads(selection_bytes)
            if not isinstance(payload, dict) or payload.get("rubric_version", 3) != 3:
                raise ValueError("Pi requires a rubric 3 selection.")
            payload["rubric_version"] = 3
            _write(selection, payload)
        prepared = staging / "run"
        manifest = manual_suite.prepare(repo, prepared, selection, "pi", config["revision"])
        if selection_bytes is not None:
            (prepared / "selection.json").write_bytes(selection_bytes)
        manifest["pi"] = config
        if shutil.which("git"):
            commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, capture_output=True,
                                    encoding="utf-8", errors="replace", timeout=15, check=False)
            if commit.returncode == 0:
                manifest["git_commit"] = commit.stdout.strip()
        _write(prepared / MANIFEST, manifest)
        prepared.rename(out)
    return manifest


def run(repo, out, config, max_new=None, *, selection=None):
    selection_bytes = None if selection is None else selection.expanduser().read_bytes()
    if selection_bytes is not None:
        if config["smoke"]:
            raise ValueError("Choose either a custom selection or the smoke run.")
        config = {**config, "selection_sha256": sha256(selection_bytes).hexdigest()}
    if not out.exists():
        manifest = _initialize(repo, out, config, selection_bytes)
    else:
        manifest = _read(out / MANIFEST)
        if manifest.get("pi") != config or manifest.get("rubric_version") != 3:
            raise ValueError("The run settings changed. Use the original settings or a new output directory.")
        if manifest["benchmark_sha256"] != suite_fingerprint(repo, manifest["task_ids"]):
            raise ValueError("The benchmark changed. Resume with the original checkout.")
    names = manifest["task_ids"]
    logs = out / LOGS
    logs.mkdir(exist_ok=True)
    for task, receipt in _attempts(out, names).items():
        if receipt["status"] == "model_mismatch":
            raise ValueError(f"Pi resolved an unintended model on {task}. Use a new output directory.")
        if receipt["status"] == "running":
            group = receipt.get("process_group")
            if group and _group_active(group):
                raise ValueError(f"Pi process group {group} is still active on {task}. Wait before resuming.")
            receipt["status"] = "interrupted"
            _write(logs / task / "attempt.json", receipt)
    pending = [task for task in names if not (logs / task / "attempt.json").is_file()]
    if not pending or max_new == 0:
        return _progress(out, names)

    if not (logs / "preflight_ok.json").is_file():
        probe = Path(mkdtemp(prefix="preflight-", dir=logs))
        with TemporaryDirectory(prefix="pmx-pi-preflight-") as scratch:
            result = _attempt(config, Path(scratch), probe / "logs", "Reply with a short acknowledgement.")
        if result["status"] != "finished" or not result["observed_models"]:
            raise ValueError(f"Pi preflight failed ({result['status']}). See {probe / 'logs'}.")
        _write(logs / "preflight_ok.json", result)

    for index, task in enumerate(pending[:max_new], start=len(names) - len(pending) + 1):
        print(f"[Pi {index}/{len(names)}] {task}", flush=True)
        result = _attempt(config, out / task, logs / task, PROMPT)
        print(f"  {result['status']} in {result['seconds']:.1f}s", flush=True)
        if result["status"] in {"launch_failed", "model_mismatch", "provider_unavailable"}:
            raise ValueError(f"Pi stopped on {task} ({result['status']}). See {logs / task}.")
    return _progress(out, names)


def grade(repo, out):
    manifest = _read(out / MANIFEST)
    if "pi" not in manifest:
        raise ValueError("Choose a run created by harness.pi_suite.")
    names = manifest["task_ids"]
    attempts = _attempts(out, names)
    if any(receipt["status"] == "model_mismatch" for receipt in attempts.values()):
        raise ValueError("This run contains an unintended model and cannot be graded as one configuration.")
    if any(name not in attempts or attempts[name]["status"] == "running" for name in names):
        raise ValueError("Finish the selected tasks before grading. Check progress with the status command.")

    catalog = {item["task_id"]: item for item in _read(repo / "catalog.json")["tasks"]}
    by_difficulty = defaultdict(list)

    def progress(done, total, report):
        difficulty = catalog[report["task_id"]].get("design_difficulty") or "unspecified"
        by_difficulty[difficulty].append(report)
        print(f"[Grade {done}/{total}] {report['task_id']} {report['final_score']:.2f}", flush=True)

    summary = manual_suite.grade(repo, out, on_report=progress)
    summary["by_design_difficulty"] = {
        difficulty: aggregate_leaderboard(reports)["overall"]
        for difficulty, reports in sorted(by_difficulty.items())
    }
    usage_fields = ["seconds", "assistant_turns", "turns_with_token_usage", *TOKEN_KEYS.values()]
    columns = ["task_id", "domain", "tier", "design_difficulty", "split", "agent_status", *usage_fields,
               "reported_thinking_levels", "provider_thinking_levels",
               "submitted", "replay_status", "score", "hard_gates"]
    signals = summary["primary_signals"]["tasks"]
    columns.extend(next(iter(signals.values())))
    results = out / "results.csv"
    temporary = results.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for name in names:
            report = _read(out / name / "diagnostics.json")
            attempt = attempts[name]
            writer.writerow({
                **signals[name],
                "task_id": name, **{field: catalog[name].get(field) for field in columns[1:5]},
                "agent_status": attempt["status"], **{key: attempt.get(key) for key in usage_fields},
                "reported_thinking_levels": "|".join(attempt.get("reported_thinking_levels", [])),
                "provider_thinking_levels": "|".join(attempt.get("provider_thinking_levels", [])),
                "submitted": (out / name / "solution.json").is_file(),
                "replay_status": report["details"].get("replay_status"),
                "score": report["final_score"], "hard_gates": "|".join(report["hard_gates_triggered"]),
            })
    temporary.replace(results)
    summary["pi_authoring"] = _progress(out, names)
    _write(out / "eval_summary.json", summary)
    return summary


def _positive(value):
    integer = int(value)
    if integer <= 0:
        raise argparse.ArgumentTypeError("Choose a positive integer.")
    return integer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    author = commands.add_parser("run", help="Run a fresh Pi session for each pending task")
    scan = commands.add_parser("status", help="Show recorded attempts, submissions and pending tasks")
    score = commands.add_parser("grade", help="Replay submissions and write the results of a finished run")
    for command in (author, scan, score):
        command.add_argument("--out", required=True, type=Path)
    author.add_argument("--pi", default="pi", help="Path or command name of the Pi executable")
    for label in ("provider", "model", "revision"):
        value = os.getenv(f"PMX_PI_{label.upper()}")
        author.add_argument(f"--{label}", default=value, required=not value)
    author.add_argument("--agent-dir", default=os.getenv("PI_CODING_AGENT_DIR", "~/.pi/agent"))
    author.add_argument("--thinking", default="low",
                        choices=("off", "minimal", "low", "medium", "high", "xhigh", "max"))
    author.add_argument("--timeout", type=_positive, default=300, help="Authoring seconds per task")
    selection_mode = author.add_mutually_exclusive_group()
    selection_mode.add_argument("--smoke", action="store_true", help="Use the separate three-case smoke selection")
    selection_mode.add_argument("--selection", type=Path, help="Assign only tasks from a rubric 3 selection JSON")
    author.add_argument("--max-new-tasks", type=_positive, help="Pause after this many new tasks")
    author.add_argument("--execute-script", action="store_true", help="Grade after the selected tasks all finish")
    score.add_argument("--execute-script", action="store_true", required=True, help="Replay reviewed submissions")
    args = parser.parse_args()
    out = args.out.expanduser().resolve()
    try:
        if args.command == "status":
            manifest = _read(out / MANIFEST)
            result = _progress(out, manifest["task_ids"])
        else:
            with _lock(out):
                if args.command == "grade":
                    result = grade(ROOT, out)
                else:
                    result = run(ROOT, out, _config(args), args.max_new_tasks, selection=args.selection)
                    if args.execute_script and result["pending"] == 0:
                        result = grade(ROOT, out)
    except KeyboardInterrupt:
        parser.exit(130, f"Interrupted. Attempts and logs are saved under {out}.\n")
    except (KeyError, OSError, ValueError, subprocess.SubprocessError) as error:
        parser.error(str(error))
    if "overall" in result:
        result = {
            "run_directory": str(out),
            "assigned": result["overall"]["n_tasks"],
            "submitted": result["submission_outcomes"]["submitted"],
            "replay_completed": result["replay_completed"],
            "mean_score": result["overall"]["mean_score"],
            "mean_score_on_completed_replays": result["submission_outcomes"]["mean_score_on_completed_replays"],
            "summary": str(out / "eval_summary.json"),
            "results": str(out / "results.csv"),
        }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
