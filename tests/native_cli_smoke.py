"""Exercise an installed CLI against a scripted loopback provider. No model is evaluated."""
import argparse
import gzip
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Thread

from harness import manual_suite
from harness.pi_suite import PROMPT, ROOT, _read, _write

ARCHIVE = ROOT / "docs/calibration/local_pi/attempts/low"
NAMES = ["d1_tiera_007", "d5_tierb_119"]
MODEL = "qwen-test-fixture"


class Provider(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        if self.path != "/v1/models":
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.end_headers()
        self.wfile.write(json.dumps({"data": [{"id": MODEL}]}).encode())

    def do_POST(self):
        request = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
        assert self.path == "/v1/chat/completions" and request["model"] == MODEL
        messages = request["messages"]
        history = [str(item.get("content", "")) for item in messages if item["role"] == "tool"]
        tools = {tool["function"]["name"] for tool in request.get("tools", [])}
        call = None
        if tools and "Read prompt.md and complete" in json.dumps(messages):
            key = "filePath" if self.server.client == "opencode" else "path"
            if not history:
                call = ("read", {key: "prompt.md"})
            elif len(history) <= 3:
                name, = [task for task in NAMES if task in history[0]]
                target = ["run_analysis.py", "solution.json", "script_metrics.json"][len(history) - 1]
                source = ARCHIVE / name / target
                data = source.read_bytes() if target.endswith(".py") else gzip.decompress(
                    source.with_suffix(".json.gz").read_bytes())
                call = ("write", {key: target, "content": data.decode()})
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream")
        self.end_headers()

        def chunk(choices, **kwargs):
            event = dict(id="fixture", object="chat.completion.chunk", created=1700000000,
                         model=MODEL, choices=choices, **kwargs)
            self.wfile.write(f"data: {json.dumps(event)}\n\n".encode())

        if call:
            name, arguments = call
            assert name in tools
            function = dict(name=name, arguments=json.dumps(arguments))
            delta = dict(role="assistant", tool_calls=[dict(index=0, id=f"call_{len(history)}",
                                                            type="function", function=function)])
        else:
            delta = dict(role="assistant", content="OK")
        chunk([dict(index=0, delta=delta, finish_reason=None)])
        chunk([dict(index=0, delta={}, finish_reason="tool_calls" if call else "stop")])
        chunk([], usage=dict(prompt_tokens=50, completion_tokens=5, total_tokens=55))
        self.wfile.write(b"data: [DONE]\n\n")


def opencode(out, selection, url):
    manual_suite.prepare(ROOT, out, selection, "opencode", "fixture")
    provider = {"npm": "@ai-sdk/openai-compatible", "options": {"baseURL": url, "apiKey": "fixture"},
                "models": {MODEL: {"name": MODEL}}}
    policy = {"provider": {"fixture": provider}, "enabled_providers": ["fixture"], "share": "disabled"}
    env = dict(os.environ, HOME=str(out.parent), OPENCODE_CONFIG_CONTENT=json.dumps(policy),
               OPENCODE_DISABLE_MODELS_FETCH="1", OPENCODE_DISABLE_AUTOUPDATE="1")
    for name in NAMES:
        subprocess.run(["opencode", "run", "--pure", "--title", "PMx task", "--auto", "--format", "json",
                        "--dir", str(out / name), "--model", "fixture/" + MODEL, PROMPT], cwd=out / name, env=dict(env, PWD=str(out / name)),
                       stdout=subprocess.DEVNULL, stdin=subprocess.DEVNULL, check=True, timeout=120)
    manual_suite.grade(ROOT, out)
    return out


def pi(out, selection, url):
    def launch(action, *args):
        subprocess.run([sys.executable, "-m", "harness.local_pi", action, "--out", str(out), *args], check=True, timeout=240)

    launch("run", "--selection", str(selection), "--max-new-tasks", "1", "--execute-script",
           "--base-url", url, "--model", MODEL, "--revision", "scripted fixture", "--timeout", "90")
    first = out / "run" / "pi_logs" / NAMES[0] / "attempt.json"
    original = first.read_bytes()
    assert _read(first)["status"] == "finished" and not (out / "by_band.json").exists()
    launch("status")
    launch("resume", "--execute-script")
    assert original == first.read_bytes()
    assert _read(out / "by_band.json")["all"]["completed_replays"] == 2
    return out / "run"


def check(client, out, server):
    server.client = client
    selection = out.parent / "selection.json"
    _write(selection, {"task_ids": NAMES, "rubric_version": 3})
    url = f"http://127.0.0.1:{server.server_port}/v1"
    work = (pi if client == "pi" else opencode)(out, selection, url)
    for name in NAMES:
        case = work / name
        assert not (case / "grader").exists()
        assert _read(case / "diagnostics.json")["final_score"] == 100
    print(f"{client} fixture passed. Two archived scripts replayed. No model inference.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("client", choices=["pi", "opencode"])
    client = cli.parse_args().client
    with ThreadingHTTPServer(("127.0.0.1", 0), Provider) as server, TemporaryDirectory() as directory:
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            check(client, Path(directory) / "PMx test run", server)
        finally:
            server.shutdown()
