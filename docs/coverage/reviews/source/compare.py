"""Reconcile all required keys and values before generating task artifacts."""
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

from synthetic_factory.source_release import REVIEW, SOURCE_CASES, source_sections
from synthetic_factory.source_review import source_evidence


def compare(task, result=None):
    folder = REVIEW/"blind"
    for line in (folder/"sealed.sha256").read_text().splitlines():
        digest, name = line.split()
        assert sha256((folder/name).read_bytes()).hexdigest() == digest
    gold = json.loads(gzip.decompress((folder/(task.name+".json.gz")).read_bytes()))
    if result is None:
        result = source_evidence(task, json.loads((task/"docs/analysis_plan.json").read_text()))
    totals = dict(rows=0, fields=0, max_error=0.)
    for name, spec in source_sections().items():
        def indexed(rows):
            d = {tuple(r[k] for k in spec["keys"]): r for r in rows}
            assert len(d) == len(rows)
            return d
        a, b = indexed(result[name]), indexed(gold[name])
        assert a.keys() == b.keys()
        for key, row in a.items():
            totals["rows"] += 1
            assert row.keys() == b[key].keys() == spec["properties"].keys()
            for field, x in row.items():
                totals["fields"] += 1
                y = b[key][field]
                if field in spec["absolute_tolerance"] and x is not None and y is not None:
                    err = abs(x-y)
                    assert err <= 1e-6, (name, key, field, x, y)
                    totals["max_error"] = max(totals["max_error"], err)
                else:
                    assert type(x) == type(y) and x == y, (name, key, field, x, y)
    return totals


if __name__ == "__main__":
    print(json.dumps({c: compare(Path(sys.argv[1])/c) for c in SOURCE_CASES}, indent=2))
