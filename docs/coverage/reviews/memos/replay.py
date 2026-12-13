"""Summarize first readings separately from repeats and replay decision controls."""
import json
from statistics import mean

from .packets import HERE, CONTROLS, REPEATS, order
from .pilot import decide, ledger, score, STATES


def report():
    evidence = json.loads((HERE / "evidence.json").read_text())
    ratings = json.loads((HERE / "ratings.json").read_text())
    labels = [c[1] for c in CONTROLS]
    n = len(labels)
    assert n == 16 and len(REPEATS) == 4
    readers = {}
    summary = {}
    for name in "AB":
        first, repeats = {}, {}
        for i, value in zip(order(name), ratings[name], strict=True):
            decide([value, value])
            (repeats if i in first else first)[i] = value
        assert sorted(repeats) == sorted(REPEATS)
        readers[name] = [first[i] for i in range(n)]
        summary[name] = dict(
            decisions_matching=sum((v == "000") == (labels[i] == "000") for i, v in first.items()),
            unsupported_accepted=[i+1 for i, v in first.items() if v == "000" and labels[i][0] == "1"],
            mismatched_flags=[i+1 for i, v in first.items() if v != labels[i]],
            repeated_decisions_matching=sum((first[i] == "000") == (v == "000") for i, v in repeats.items()),
            repeated_flags_matching=sum(first[i] == v for i, v in repeats.items()))
    a, b = readers.values()
    agreements = [sum(x[j] == y[j] for x, y in zip(a, b)) for j in range(3)]
    observed = mean((x == "000") == (y == "000") for x, y in zip(a, b))
    p, q = a.count("000")/n, b.count("000")/n
    chance = p*q+(1-p)*(1-q)
    kappa = (observed-chance)/(1-chance) if chance < 1 else None
    passes = (observed*n >= 15 and kappa is not None and kappa >= .80 and min(agreements) >= 14
              and all(r["decisions_matching"] >= 15 and not r["unsupported_accepted"]
                      and r["repeated_decisions_matching"] == 4 for r in summary.values()))
    assert set(ratings["third"]) == {str(i+1) for i in range(n) if a[i] != b[i]}
    results = []
    for i, (state, label, memo) in enumerate(CONTROLS):
        flags = [a[i], b[i]]
        if flags[0] != flags[1]:
            flags.append(ratings["third"][str(i+1)])
        expected = ledger(state, evidence)
        result = score(dict(memo=memo, claims=expected), expected, flags)
        results.append(dict(control=i+1, state=state, key=label, flags=flags,
                            quantitative=result["claims_passed"], decision=result["decision_credit"]))
    return dict(readers=summary, distinct=n, agreement_ULC=agreements, agreement_decision=observed,
                kappa=kappa, engineering_check=passes, semantic_status="provisional", controls=results)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
    evidence = json.loads((HERE / "evidence.json").read_text())
    (HERE / "ledgers.json").write_text(json.dumps(
        {s: ledger(s, evidence) for s in STATES}, indent=2)+"\n")
