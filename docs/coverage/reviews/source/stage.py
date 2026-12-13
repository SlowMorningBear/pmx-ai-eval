"""Prepare public-only packets from the frozen observations and selection."""
import csv
import json
from pathlib import Path
import shutil
import sys

HERE = Path(__file__).resolve().parent


def build(out):
    for case, info in json.loads((HERE/"impact.json").read_text()).items():
        src = HERE.parents[3]/"tasks"/case
        target = out/case
        for name in ("docs", "data"):
            shutil.copytree(src/name, target/name, ignore=shutil.ignore_patterns("source", "evaluation_contract.json"))
        shutil.copyfile(HERE/"plan.md", target/"docs/source_review.md")
        shutil.copyfile(HERE/"source_plan.json", target/"docs/source_plan.json")
        history = HERE/(case+".csv")
        sid, second = info["retracted"], info["unchanged_exclusion"]
        q = info["retained_query"]
        prefix = case[-3:]+"-"
        events = [
            ("M9", 2, 21, "H3", sid, 4, "identity", "UNRESOLVED", "Accession evidence no longer verifiable"),
            ("T7", 1, 17, "", second, 4, "identity", "CONFIRMED", "Identity discrepancy confirmed"),
            ("K2", 1, 18, "", q["subject"], q["nominal"], "shape", "OPEN", "Late increase without verified error"),
            ("H3", 1, 17, "", sid, 4, "identity", "CONFIRMED", "Identity discrepancy confirmed")]
        with history.open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow("source_id version effective_utc supersedes USUBJID PERIOD NOMTIME field status reason".split())
            for code, v, day, prev, sub, hour, field, status, reason in events:
                w.writerow([prefix+code, v, f"2026-11-{day}T09:00:00Z", prefix+prev if prev else "",
                            sub, 1, hour, field, status, reason])
        (target/"data/source").mkdir()
        shutil.copyfile(history, target/"data/source/history.csv")


if __name__ == "__main__":
    build(Path(sys.argv[1]))
