"""Write a reproducible rubric 3 selection from the public task catalog."""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
FIELDS = ("domain", "tier", "design_difficulty", "split", "model_family")


def _filters(value):
    filters = {}
    for expression in value.split(","):
        key, separator, item = expression.partition("=")
        if not separator or key not in FIELDS or not item or key in filters:
            raise ValueError(f"Invalid selector {value!r}. Use comma-separated FIELD=VALUE filters from {', '.join(FIELDS)}.")
        filters[key] = item
    return dict(sorted(filters.items()))


def select(catalog, *, seed, count=None, where=None, quotas=(), task_ids=()):
    records = {
        row["task_id"]: {**row, "model_family": (row.get("modeled_substudy") or "none").split("_", 1)[0]}
        for row in catalog["tasks"] if row.get("evidence_rubric_version") == 3
    }

    def pool(filters):
        for field, value in filters.items():
            if not any(row[field] == value for row in records.values()):
                raise ValueError(f"Unknown {field} value {value!r}.")
        return [name for name, row in records.items() if all(row[field] == value for field, value in filters.items())]

    def draw(candidates, number, label):
        if not 0 < number <= len(candidates):
            raise ValueError(f"{label} requests {number} tasks with {len(candidates)} available.")
        return sorted(candidates, key=lambda name: sha256(f"{seed}:{name}".encode()).digest())[:number]

    if count is not None:
        filters = _filters(where) if where else {}
        selected = draw(pool(filters), count, where or "Catalog")
        design = {"mode": "random", "seed": seed, "where": filters}
    elif quotas:
        selected = []
        groups = []
        seen = set()
        for quota in sorted(quotas):
            selector, separator, number = quota.rpartition(":")
            if not separator or not number.isdecimal():
                raise ValueError(f"Invalid quota {quota!r}. Use FIELD=VALUE:COUNT.")
            filters = _filters(selector)
            candidates = pool(filters)
            if seen.intersection(candidates):
                raise ValueError(f"Quota {selector!r} overlaps a prior group. Choose disjoint quota groups.")
            selected.extend(draw(candidates, int(number), selector))
            seen.update(candidates)
            groups.append({"where": filters, "count": int(number)})
        design = {"mode": "quota", "seed": seed, "groups": groups}
    else:
        selected = list(task_ids)
        if len(set(selected)) != len(selected):
            raise ValueError("Choose distinct task IDs.")
        if unknown := set(selected) - records.keys():
            raise ValueError(f"Unknown rubric 3 tasks: {', '.join(sorted(unknown))}.")
        design = {"mode": "explicit"}

    names = sorted(selected)
    return {"format": 1, "rubric_version": 3, "task_ids": names, "design": design,
            "counts": {field: dict(sorted(Counter(records[name][field] for name in names).items()))
                       for field in FIELDS}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--where", help="Filter --random with comma-separated FIELD=VALUE expressions")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--random", type=int, metavar="COUNT")
    mode.add_argument("--quota", action="append", default=[], metavar="FIELD=VALUE:COUNT")
    mode.add_argument("--task", action="append", default=[], metavar="TASK_ID")
    args = parser.parse_args()
    if args.where and args.random is None:
        parser.error("--where applies to --random. Each --quota accepts its own filters.")
    try:
        catalog = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
        result = select(catalog, seed=args.seed, count=args.random, where=args.where,
                        quotas=args.quota, task_ids=args.task)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(f"Selected {len(result['task_ids'])} tasks in {args.out.expanduser().resolve()}")


if __name__ == "__main__":
    main()
