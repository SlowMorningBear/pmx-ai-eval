"""Enrollment manifest for the companion only. No dependence on outcome RNG."""
from collections import Counter
import csv
from hashlib import sha256
import sys


def manifest():
    subjects = sorted((f"R054-{k:03}" for k in range(1, 145)),
                      key=lambda name: sha256(("rp054_v1/"+name).encode()).digest())
    rows = []
    for schedule in ("standard", "reduction", "hold"):
        for partition, count in (("calibration", 32), ("validation", 16)):
            for i in range(count):
                sparse = i < count*3//4
                rows.append(dict(subject=subjects.pop(), schedule=schedule, partition=partition,
                                 intensity="sparse" if sparse else "rich",
                                 day7=("early" if i % 2 == 0 else "late") if sparse else "all"))
    assert not subjects and len({r["subject"] for r in rows}) == 144
    counts = Counter((r["schedule"], r["partition"], r["day7"]) for r in rows)
    assert len(counts) == 18
    for (_, partition, timing), count in counts.items():
        assert count == (4 if timing == "all" else 6)*(2 if partition == "calibration" else 1)
    return sorted(rows, key=lambda r: r["subject"])


if __name__ == "__main__":
    rows = manifest()
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
