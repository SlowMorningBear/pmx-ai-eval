"""Keyed comparison with the sealed public-only analyst's results."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

from synthetic_factory.pediatric import pediatric_evidence
from synthetic_factory.pediatric_release import PED_CASES, PED_REVIEW, pediatric_sections


def compare(task, answer=None, alternate=None):
    folder = PED_REVIEW/"blind"
    for line in (folder/"sealed.sha256").read_text().splitlines():
        digest, name = line.split()
        assert sha256((folder/name).read_bytes()).hexdigest() == digest
    if alternate is None:
        alternate = json.loads(gzip.decompress((folder/(task.name+".json.gz")).read_bytes()))
    if answer is None:
        answer = pediatric_evidence(task,json.loads((task/"docs/analysis_plan.json").read_text()))
    fields = rows = 0
    error = 0.
    for table, spec in pediatric_sections("ped_projection" in alternate).items():
        def index(data):
            d = {tuple(r[k] for k in spec["keys"]): r for r in data[table]}
            assert len(d)==len(data[table])
            return d
        a,b = index(answer),index(alternate)
        assert a.keys()==b.keys()
        for key,row in a.items():
            rows += 1
            assert row.keys()==b[key].keys()==spec["properties"].keys()
            for k,x in row.items():
                fields += 1
                y = b[key][k]
                if k in spec["absolute_tolerance"] and x is not None and y is not None:
                    assert abs(x-y) < 1e-6, (table,key,k,x,y)
                    error = max(error,abs(x-y))
                else:
                    assert type(x)==type(y) and x==y, (table,key,k,x,y)
    return dict(rows=rows,fields=fields,max_absolute_error=error)


if __name__ == "__main__":
    print(json.dumps({c:compare(Path(sys.argv[1])/c) for c in PED_CASES},indent=2))
