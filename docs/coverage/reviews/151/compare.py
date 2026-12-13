"""Reconcile all submitted fields against blinded independent answers."""
from pathlib import Path
import gzip
import json
from synthetic_factory.route151 import route151_evidence

HERE = Path(__file__).resolve().parent


def compare():
    author = route151_evidence(HERE/"draw1")
    other = json.loads(gzip.decompress((HERE/"blind/sealed.json.gz").read_bytes()))
    assert author.keys() == other.keys()
    results = {}
    for table, rows in author.items():
        columns = dict(route_profiles="subject", route_summary="route cohort", route_bridge="analyte",
                       route_compare="endpoint", route_risk="visit cohort route").get(table, "record")
        def index(data):
            return {tuple(row[k] for k in columns.split()): row for row in data}
        a, b = index(rows), index(other[table])
        assert len(a) == len(rows) == len(b) == len(other[table]) and a.keys() == b.keys()
        error = {}
        for key, record in a.items():
            assert record.keys() == b[key].keys()
            for name, val in record.items():
                ref = b[key][name]
                if val != ref:
                    assert type(val) is float and abs(val-ref) <= 1e-6*(1+abs(val)), (key, name, val, ref)
                    error[name] = max(error.get(name, 0.), abs(val-ref))
        results[table] = dict(rows=len(a), cells=sum(len(row) for row in rows), max_abs_difference=error)
    return results


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
