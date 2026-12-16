"""Set up a local OpenAI-compatible model for one resumable Pi benchmark."""
import argparse
from collections import Counter, defaultdict
import csv
from http.client import HTTPConnection, HTTPException
import json
import os
from pathlib import Path
from statistics import mean
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from harness import pi_suite as pi
from harness.bank_inventory import BANDS
from harness.selection import select

ROOT = pi.ROOT
SAMPLES = ("three", "random10", "balanced30", "stratified80", "full")


def _local(url):
    parsed = urlsplit(url)
    if (parsed.scheme != "http" or parsed.hostname not in ("127.0.0.1", "::1")
            or not parsed.port or parsed.username is not None or parsed.password is not None
            or parsed.path.rstrip("/") != "/v1" or parsed.query or parsed.fragment):
        raise ValueError("Use a local endpoint such as http://127.0.0.1:11434/v1 without credentials.")
    return parsed


def _get(url, path):
    endpoint = _local(url)
    conn = HTTPConnection(endpoint.hostname, endpoint.port, timeout=10)
    try:
        conn.request("GET", path)
        response = conn.getresponse()
        if response.status != 200:
            raise ValueError(f"Local server returned HTTP {response.status} for {path}.")
        return json.loads(response.read(2_000_000))
    finally:
        conn.close()


def identify(url, model, revision):
    _local(url)
    ids = sorted({entry["id"] for entry in _get(url, "/v1/models")["data"]})
    choices = [name for name in ids if name == model] if model else [
        name for name in ids if "qwen" in name.lower()]
    if len(choices) != 1:
        raise ValueError(f"Specify one exact --model ID. Server advertises {ids!r}.")
    name = choices[0]
    try:
        tag, = [item for item in _get(url, "/api/tags")["models"] if item["name"] == name]
        quant = tag["details"]["quantization_level"]
        version = _get(url, "/api/version")["version"]
        if not (quant and version and tag["digest"]):
            raise ValueError("Incomplete model metadata.")
        detected = f"{name} {tag['digest']} {quant} Ollama {version}"
    except (KeyError, HTTPException, OSError, ValueError, TypeError) as exc:
        if not revision or not revision.strip():
            raise ValueError(f"Cannot pin {name!r}. Supply --revision with weights, quantization and server version.") from exc
        detected = None
    identity = " | ".join(x for x in (detected, f"user-supplied: {revision}" if revision else None) if x)
    return name, identity


def selection(repo, sample, seed, custom=None):
    catalog = pi._read(repo / "catalog.json")
    if custom:
        plan = pi._read(custom.expanduser())
        if plan.get("rubric_version") != 3:
            raise ValueError("Select a rubric 3 file.")
        select(catalog, seed=seed, task_ids=pi.manual_suite._task_ids(plan))
        return plan
    if sample in ("three", "balanced30"):
        return pi._read(repo / f"docs/calibration/local_pi/{sample}.json")
    if sample == "random10":
        return select(catalog, seed=seed, count=10)
    if sample == "stratified80":
        quotas = [f"design_difficulty={d}:{n}" for d, n in
                  zip(("foundational", "standard", "advanced", "challenge"), (8, 24, 32, 16))]
        return select(catalog, seed=seed, quotas=quotas)
    if sample != "full":
        raise ValueError("Unknown sample.")
    return select(catalog, seed=seed, task_ids=[row["task_id"] for row in catalog["tasks"]])


def summarize(path):
    groups = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            band = BANDS[row["design_difficulty"]]
            for key in ("all", band, row["domain"], f"{band}/{row['domain']}"):
                groups[key].append(row)
    report = {}
    for key, rows in groups.items():
        completed = [r for r in rows if r["replay_status"] == "completed"]
        report[key] = {
            "assigned": len(rows), "submitted": sum(r["submitted"] == "True" for r in rows),
            "completed_replays": len(completed),
            "mean_all": round(mean(float(r["score"]) for r in rows), 2),
            "mean_completed": round(mean(float(r["score"]) for r in completed), 2) if completed else None,
            "agent_status": dict(Counter(r["agent_status"] for r in rows)),
            "choice_results": dict(Counter(r["choice_result"] for r in rows)),
        }
    return report


def _settings(launch):
    reasoning = launch["thinking"] != "off"
    return {"providers": {"pmx-local": {
        "baseUrl": launch["url"], "api": "openai-completions", "apiKey": "local",
        "models": [{"id": launch["model"], "reasoning": reasoning}],
    }}}


def _start(out, args):
    if out.exists():
        raise ValueError("Output exists. Use resume or choose a new directory.")
    plan = selection(ROOT, args.sample, args.seed, args.selection)
    url = args.base_url.rstrip("/")
    model, revision = identify(url, args.model, args.revision)
    launch = dict(url=url, model=model, revision=revision, user_revision=args.revision,
                  thinking=args.thinking, timeout=args.timeout, pi=args.pi)
    with TemporaryDirectory(dir=out.parent) as tmp:
        staging = Path(tmp)
        (staging / "settings").mkdir()
        pi._write(staging / "settings/models.json", _settings(launch))
        pi._write(staging / "settings/settings.json", {})
        pi._write(staging / "selection.json", plan)
        pi._write(staging / "launch.json", launch)
        staging.rename(out)
    return launch


def grade(work):
    pi.grade(ROOT, work)
    report = summarize(work / "results.csv")
    pi._write(work.parent / "by_band.json", report)
    print(f"Scores: {work.parent / 'by_band.json'} | {work / 'results.csv'}", flush=True)
    return {key: report[key] for key in ("all", "easy", "standard", "hard") if key in report}


def run(args):
    out = args.out.expanduser().resolve()
    work = out / "run"
    print(f"Output: {out}", flush=True)
    if args.command == "status":
        manifest = pi._read(work / pi.MANIFEST)
        return pi._progress(work, manifest["task_ids"])
    if out == ROOT or ROOT in out.parents or out == out.parent:
        raise ValueError("Choose a run directory outside the checkout.")
    with pi._lock(out):
        if args.command == "grade":
            with pi._lock(work):
                return grade(work)
        if args.command == "run":
            launch = _start(out, args)
        else:
            launch = pi._read(out / "launch.json")
            _, revision = identify(launch["url"], launch["model"], launch["user_revision"])
            if revision != launch["revision"]:
                raise ValueError("Local model or backend changed. Use a new directory.")
            if pi._read(out / "settings/models.json") != _settings(launch):
                raise ValueError("Local provider configuration changed.")
        print(f"Model: {launch['model']} | {launch['revision']} | requested {launch['thinking']}", flush=True)
        config = pi._config(argparse.Namespace(
            pi=launch["pi"], model=launch["model"], revision=launch["revision"], provider="pmx-local",
            agent_dir=out / "settings", thinking=launch["thinking"], timeout=launch["timeout"], smoke=False))
        for key in ("NO_PROXY", "no_proxy"):
            os.environ[key] = ",".join(filter(None, (os.getenv(key), "127.0.0.1", "::1")))
        with pi._lock(work):
            limit = 0 if args.command == "run" and args.prepare_only else args.max_new_tasks
            progress = pi.run(ROOT, work, config, limit, selection=out / "selection.json")
            if not progress["pending"] and args.execute_script:
                return grade(work)
            return progress


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    start = commands.add_parser("run", help="Create a new local run")
    resume = commands.add_parser("resume", help="Continue pending tasks with locked settings")
    status = commands.add_parser("status", help="Read progress offline")
    score = commands.add_parser("grade", help="Replay finished attempts without contacting a model")
    score.add_argument("--execute-script", action="store_true", required=True)
    start.add_argument("--prepare-only", action="store_true", help="Export and pin the run before the first Pi session")
    for cmd in (start, resume, status, score):
        cmd.add_argument("--out", type=Path, required=True)
    for cmd in (start, resume):
        cmd.add_argument("--execute-script", action="store_true", help="Replay generated code after all attempts")
        cmd.add_argument("--max-new-tasks", type=pi._positive)
    start.add_argument("--pi", default="pi")
    start.add_argument("--base-url", default=os.getenv("PMX_PI_BASE_URL", "http://127.0.0.1:11434/v1"))
    start.add_argument("--model", default=os.getenv("PMX_PI_MODEL"))
    start.add_argument("--revision", default=os.getenv("PMX_PI_REVISION"))
    start.add_argument("--thinking", choices=("low", "off", "medium", "high"), default="low")
    start.add_argument("--timeout", type=pi._positive, default=900)
    start.add_argument("--seed", type=int, default=42)
    mode = start.add_mutually_exclusive_group()
    mode.add_argument("--sample", choices=SAMPLES, default="three")
    mode.add_argument("--selection", type=Path)
    args = parser.parse_args()
    if args.command == "run" and args.prepare_only and (args.max_new_tasks or args.execute_script):
        parser.error("--prepare-only cannot run or grade attempts.")
    try:
        print(json.dumps(run(args), indent=2))
    except (KeyError, OSError, HTTPException, ValueError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"Local Pi: {exc}\n")


if __name__ == "__main__":
    main()
