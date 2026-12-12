"""Run from repository root with python -m docs.coverage.reviews.174.compare."""
import gzip
import json
from pathlib import Path

from synthetic_factory.diagnostic import diagnostic_evidence
from synthetic_factory.diagnostic_release import diagnostic_sections

HERE = Path(__file__).resolve().parent


def compare(task):
    independent = json.loads(gzip.decompress((HERE / "blind/blind.json.gz").read_bytes()))
    author = diagnostic_evidence(task)
    results = {}
    assert independent.keys() == author.keys() == diagnostic_sections().keys()
    for table, spec in diagnostic_sections().items():
        def indexed(rows):
            index = {tuple(row[k] for k in spec["keys"]): row for row in rows}
            assert len(index) == len(rows)
            return index

        a, b = [indexed(data[table]) for data in (author, independent)]
        assert a.keys() == b.keys()
        diffs = {}
        for key, row in a.items():
            assert row.keys() == b[key].keys() == spec["properties"].keys()
            for field, value in row.items():
                other = b[key][field]
                if value == other:
                    continue
                error = abs(value-other)
                assert error <= (1+abs(value))*spec["relative_tolerance"].get(field, 0), (table, key, field, error)
                diffs[field] = max(diffs.get(field, 0), error)
        results[table] = dict(rows=len(a), cells=len(a)*len(spec["properties"]), max_abs_difference=diffs)
    return results


if __name__ == "__main__":
    print(json.dumps(compare(Path("tasks/d7_tierc_174")), indent=2))
