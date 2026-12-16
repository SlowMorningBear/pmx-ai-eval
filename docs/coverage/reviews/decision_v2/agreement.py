"""Reconstruct all blinded flags in their original order and quantify pre-adjudication agreement."""
from pathlib import Path
import json
from harness.decision_review import assess, read

HERE=Path(__file__).resolve().parent


def ratings(reader,names):
    votes=read(HERE/("ratings"+reader+".json"))
    assert [v["id"] for v in votes]==list(range(1,len(names)+1))
    return dict(zip(names,[v["flags"] for v in votes]))


def report():
    key=read(HERE/"key.json")
    cases=key["cases"]
    expected={n:v["expected"] for n,v in cases.items() if v["expected"] is not None}
    assert len(expected)==12 and len(cases)==18
    for order in key["order"].values():
        assert len(order)==len(cases) and set(order)==set(cases)
    a,b=[ratings(r,key["order"][r]) for r in "AB"]
    conflicts=[n for n in key["order"]["A"] if a[n]!=b[n]]
    c=ratings("C",conflicts) if conflicts else {}
    decisions={}
    for name,info in cases.items():
        code,rest=name.split("_",1)
        variant,source=rest.rsplit("_",1)
        if source=="candidate":
            receipt=read(HERE/code/"results.json")[variant]["receipt"]
        else:
            # Authored controls retain the verified reference ledger.
            receipt=dict(review_sha256=info["review_sha256"],length_ok=True,checks={"reference":"PASS"})
        assert receipt["review_sha256"]==info["review_sha256"]
        votes=[dict(reader=r,flags=panel[name]) for r,panel in zip("ABC",(a,b,c)) if name in panel]
        result=assess(receipt,dict(review_sha256=receipt["review_sha256"],votes=votes))
        decisions[name]=dict(votes=[v["flags"] for v in votes],flags=result["adjudicated"],
                             decision_credit=result["decision_credit"])
    def positive(v):
        return v=="000"
    n=len(expected)
    agreement=sum(positive(a[k])==positive(b[k]) for k in expected)
    rates=[sum(positive(panel[k]) for k in expected)/n for panel in (a,b)]
    p,q=rates
    chance=p*q+(1-p)*(1-q)
    kappa=(agreement/n-chance)/(1-chance) if chance<1 else None
    correct=[sum(positive(panel[k])==positive(expected[k]) for k in expected) for panel in (a,b)]
    false_accepts=[k for k,v in expected.items() if v[0]=="1" and any(positive(panel[k]) for panel in (a,b))]
    flag_agreement=[sum(a[k][j]==b[k][j] for k in expected) for j in range(3)]
    passed=(not false_accepts and agreement>=11 and kappa is not None and kappa>=.8 and
            all(positive(a[k]) and positive(b[k]) for k,v in expected.items() if positive(v)) and
            all(decisions[k]["decision_credit"]==positive(v) for k,v in expected.items()))
    return dict(controls=n, reader_correct=correct, decisions_agree=agreement, kappa=kappa,
                flag_agreement_ULC=flag_agreement, unsupported_accepted=false_accepts,
                conflicts=conflicts, engineering_pass=passed, decisions=decisions)


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
