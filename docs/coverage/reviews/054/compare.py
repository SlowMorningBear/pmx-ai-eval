"""Compare raw outputs over all submitted keys. Run as a module."""
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
TASK = HERE.parents[3]/"tasks/d2_tierc_054"


def compare(author, independent, keys):
    results = {}
    for table, columns in keys.items():
        def index(data):
            records = data[table]
            keyed = {tuple(row[k] for k in columns.split()): row for row in records}
            assert len(keyed) == len(records)
            return keyed
        first, second = index(author), index(independent)
        assert first.keys() == second.keys()
        maximum = {}
        for key, row in first.items():
            alt = second[key]
            assert row.keys() == alt.keys(), (table, row.keys(), alt.keys())
            for name, value in row.items():
                if value != alt[name]:
                    delta = abs(value-alt[name])
                    assert delta <= .0001*(1+abs(value)), (table, key, name, delta)
                    maximum[name] = max(delta, maximum.get(name, 0.))
        results[table] = dict(rows=len(first), max_abs_difference=maximum)
    return results


def phase_one(evidence):
    alt = json.loads(gzip.decompress((HERE/"independent/sealed.json.gz").read_bytes()))
    return compare(evidence, alt, dict(rp_fit="model", rp_subject="subject model", rp_forecast="record model"))


if __name__ == "__main__":
    solution = json.loads((TASK/"grader/gold_solution/solution.json").read_bytes())
    print(json.dumps(phase_one(solution["benchmark_evidence"]), indent=2))
