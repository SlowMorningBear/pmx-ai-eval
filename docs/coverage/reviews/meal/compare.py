"""Reconcile observed periods, summaries, complete pairs and inferential results."""
from hashlib import sha256
import json
from math import log
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil

from synthetic_factory.meal import meal_evidence

HERE = Path(__file__).resolve().parent
TIGHT = {"rate", "estimate", "se", "ratio", "lower", "upper", "log_ratio"}


def compare(evidence, version):
    gold = json.loads((HERE/"independent"/(version+".json")).read_text())
    errors = []
    def check(k, a, b):
        if type(b) is float:
            error = abs(a-b)
            assert error <= (5e-7 if k in TIGHT else 5e-5), (k, a, b)
            errors.append(error)
        else:
            assert a==b, (k,a,b)
            errors.append(0)
    assert [len(evidence["meal_"+k]) for k in ("periods","pk","pairs","summary","effects","decision")] == [48,48,72,14,3,1]
    for name in ("meal_periods", "meal_pk"):
        for row in evidence[name]:
            target = gold["periods"][row["dose_id"]]
            for k,v in row.items():
                if k=="tail":
                    check(k, v, target["tail_reason"] or "SUPPORTED")
                elif k=="reason":
                    check(k, v, next(iter(target["reasons"]), "ELIGIBLE"))
                else:
                    check(k, v, target[k])
    for row in evidence["meal_pairs"]:
        sub, ep = row["subject"], row["endpoint"]
        included = sub in gold["effects"][ep]["ids"]
        both = [p for p in gold["periods"].values() if p["subject"]==sub]
        vals = {p["condition"]:p[ep] for p in both}
        check("included", row["included"], included)
        check("sequence", row["sequence"], both[0]["sequence"])
        check("reason", row["reason"], "INCLUDED" if included else "PERIOD")
        check("log_ratio", row["log_ratio"], log(vals["FED"])-log(vals["FASTED"]) if included else None)
    for row in evidence["meal_summary"]:
        ref = gold["descriptive"][row["condition"]][row["endpoint"]]
        for k in row.keys()-{"endpoint","condition"}:
            check(k,row[k],ref.get(k))
    for row in evidence["meal_effects"]:
        ref = gold["effects"][row["endpoint"]]
        for k,v in row.items():
            if k!="endpoint":
                check(k,v,ref.get(k,ref["counts"].get(k)))
    for k,v in evidence["meal_decision"][0].items():
        check(k,v,gold[k])
    return dict(fields=len(errors), max_error=max(errors))


def audit():
    for folder in (HERE/"draw1", HERE/"independent"):
        for line in (folder/"SHA256SUMS").read_text().splitlines():
            digest, name = line.split()
            assert sha256((folder/name).read_bytes()).hexdigest()==digest
    with TemporaryDirectory() as tmp:
        task = Path(tmp)
        data = task/"data/meal"
        shutil.copytree(HERE/"draw1",data,ignore=shutil.ignore_patterns("latent.csv","SHA256SUMS"))
        before = meal_evidence(task)
        path = data/"meal.csv"
        path.write_text(path.read_text().replace("07:30:00Z","07:40:00Z",1))
        after = meal_evidence(task)
        assert before["meal_pk"]==after["meal_pk"]
        return dict(original=compare(before,"original"), revised=compare(after,"revised"))


if __name__ == "__main__":
    print(json.dumps(audit(),indent=2))
