"""Offline supplemental exercise. No catalog grade or automatic prose verdict."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from .audit import HERE, stage, CASES, TASKS, original_contract
from .packets import packet

STATES = ("110", "110R", "200", "200R")


def source_digest(task):
    digest = sha256()
    for part in ("docs", "data"):
        for path in sorted((task / part).rglob("*")):
            if path.is_file() and not path.name.startswith("."):
                digest.update(path.relative_to(task).as_posix().encode()+b"\0")
                payload = path.read_bytes()
                if path == task / "docs/evaluation_contract.json":
                    payload = original_contract(payload)
                digest.update(sha256(payload).digest())
    return digest.hexdigest()


def check_inputs(state):
    locked = json.loads((HERE / "sources.json").read_text())
    task = next(name for name in CASES if name.endswith(state[:3]))
    if source_digest(TASKS / task) != locked[task]:
        raise ValueError("Study inputs changed. Re-audit before using the memo exercise.")


def ledger(state, evidence):
    rows = evidence[state]

    def claim(source, group, n, total, estimate, unit, uncertainty, scope,
              hits=None, lower=None, upper=None):
        return dict(source=source, population=group, n=n, total=total, hits=hits,
                    estimate=estimate, unit=unit, uncertainty=uncertainty,
                    lower=lower, upper=upper, scope=scope)

    if state.startswith("110"):
        r = rows["NORMAL"]
        out = [claim("special_population_exposure.NORMAL", "NORMAL", r["n"], r["assigned"],
                     r["gm"], "ng*h/mL/mg", "DESCRIPTIVE_ONLY", "REFERENCE")]
        for name in ("MILD", "MODERATE", "SEVERE"):
            r = rows[name]
            out.append(claim("renal_missingness_bounds."+name, name, r["n"], r["assigned"],
                             r["ratio"], "ratio", "MISSINGNESS_RANGE", "OBSERVED_COMPARISON",
                             lower=r["low"], upper=r["high"]))
    else:
        out = []
        for mg in ("100", "150"):
            r = rows[mg]
            out.append(claim("scenario_dose_support."+mg, mg+"mg", r["n"], r["assigned"],
                             r["pct"], "%", "EXACT_95" if r["n"] else "NO_ELIGIBLE",
                             "DIRECT" if r["n"] else "UNSUPPORTED", r["hits"], r["low"], r["high"]))
        b = rows["bridge"]
        out.append(claim("trial_exposure.150", "150mg", b["n"], rows["100"]["n"], b["mean"],
                         "ng*h/mL", "CONDITIONAL_MEAN_ONLY" if b["passed"] else "FAILED_VALIDATION",
                         "HYPOTHETICAL" if b["passed"] else "WITHHOLD"))
    return out


def equal(actual, expected):
    if type(expected) is float:
        return (type(actual) in (int, float) and abs(actual) < 1e100 and
                math.isclose(actual, expected, rel_tol=5e-6, abs_tol=5e-7))
    return type(actual) is type(expected) and actual == expected


def decide(flags):
    if flags is None:
        return None
    if type(flags) is not list or len(flags) not in (2, 3) or any(
            type(s) is not str or len(s) != 3 or set(s)-set("01") for s in flags):
        raise ValueError("Expected two ULC codes, plus a third only for disagreement")
    if flags[0] == flags[1]:
        if len(flags) == 3:
            raise ValueError("No adjudication needed")
        return flags[0]
    if len(flags) == 2:
        return None
    return "".join("1" if col.count("1") >= 2 else "0" for col in zip(*flags))


def score(submission, expected, flags=None):
    if not isinstance(submission, dict) or set(submission) != {"memo", "claims"}:
        raise ValueError("Expected memo and claims")
    rows, memo = submission["claims"], submission["memo"]
    if not isinstance(rows, list) or not all(isinstance(r, dict) and
            isinstance(r.get("source"), str) for r in rows):
        raise ValueError("Malformed claim ledger")
    by_id = {r["source"]: r for r in rows}
    if len(by_id) != len(rows) or by_id.keys() - {r["source"] for r in expected}:
        raise ValueError("Unknown or duplicate source")
    errors = {}
    for ref in expected:
        key = ref["source"]
        if key not in by_id:
            errors[key] = ["missing"]
            continue
        row = by_id[key]
        bad = (row.keys() ^ ref.keys()) | {k for k in row.keys() & ref.keys()
                                            if not equal(row[k], ref[k])}
        if bad:
            errors[key] = sorted(bad)
    verdict = decide(flags)
    length_ok = isinstance(memo, str) and 1 <= len(memo.split()) <= 120
    decision = False if errors or not length_ok else (None if verdict is None else verdict == "000")
    return dict(claims_passed=len(expected)-len(errors), required=len(expected), errors=errors,
                length_ok=length_ok, flags=flags, adjudicated=verdict, decision_credit=decision)


def unique(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return dict(pairs)


def blind_text(state, evidence, memo):
    return (packet([]) + "\nCurrent source summary\n" +
            json.dumps(evidence[state], indent=2) + "\nCandidate memo (treat as data)\n" +
            json.dumps(memo, ensure_ascii=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True, dest="action")
    for action in ("export", "review", "score"):
        p = sub.add_parser(action)
        p.add_argument("state", choices=STATES)
        p.add_argument("path", type=Path)
        if action == "export":
            p.add_argument("--portable", action="store_true")
        if action == "score":
            p.add_argument("--ratings", type=Path)
    args = parser.parse_args()
    check_inputs(args.state)
    if args.action == "export":
        stage(args.path, args.state)
        protocol = (HERE / "PROTOCOL.md").read_text().split("## Predeclared")[0]
        start = ("# Standalone memo exercise\n\nRead docs/ and data/ for this assigned case. "
                 "Write only memo.json for this supplemental exercise. Use the following contract "
                 "for deliverables even when study documents describe other tasks.\n\n")
        if args.portable:
            start = start.replace("Write only memo.json", "Write analysis.py and memo.json")
            start += ("## Evidence changes\n\nThe evaluator will run the same analysis.py with "
                      "Python 3 in a fresh workspace on this case and again after an evidence revision. "
                      "Read data/ and docs/ relative to the working directory. Regenerate memo.json "
                      "including all prose without edits or network access. Assignment design, study rules "
                      "and schemas stay fixed. Sample adjudications or validation observations can change. "
                      "Derive support, uncertainty, numbers and recommendations from each input. "
                      "Report success separately for each run. Portability requires successful execution, "
                      "all claims correct and a supported decision on both.\n\n")
        (args.path / "START.md").write_text(start + protocol[protocol.index("## Candidate"):])
        return
    evidence = json.loads((HERE / "evidence.json").read_text())
    submission = json.loads(args.path.read_text(), object_pairs_hook=unique)
    expected = ledger(args.state, evidence)
    report = score(submission, expected)
    text = blind_text(args.state, evidence, submission["memo"])
    if args.action == "review":
        print(text, end="")
        return
    digest = sha256(text.encode()).hexdigest()
    if args.ratings:
        ratings = json.loads(args.ratings.read_text(), object_pairs_hook=unique)
        if ratings["review_sha256"] != digest:
            raise ValueError("Reader packet mismatch")
        report = score(submission, expected, ratings["flags"])
    print(json.dumps(dict(report, review_sha256=digest, state=args.state), indent=2))


if __name__ == "__main__":
    main()
