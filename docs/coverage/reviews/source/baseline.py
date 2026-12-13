"""Pre-build source impact audit on the two frozen fully quantified extracts."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil

import numpy as np
import pandas as pd
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[4]
KEY = ["USUBJID", "PERIOD"]


def exposure(g):
    c = g.groupby("Act_Time_hr").CONC_ng_mL.mean()
    assert c.index[0] == 0 and c.ge(0).all()

    def area(stop):
        if c.index[-1] < stop:
            return None
        total = 0.
        for (a, x), (b, y) in zip(c.items(), c.iloc[1:].items()):
            dt = min(b, stop)-a
            if x > y > 0:
                rate = np.log(y/x)/(b-a)
                total += x*np.expm1(dt*rate)/rate
            else:
                total += dt*(x + .5*dt*(y-x)/(b-a))
            if b >= stop:
                break
        return float(total)
    return dict(cmax=float(c.max()), last=area(c.index[-1]), window=area(24))


def calculate(obs, ledger, cross):
    exp = {k: exposure(g) for k, g in obs.groupby(KEY)}
    if not cross:
        ids = sorted(s for s, p in exp if p == 1)
        metrics = {}
        for key, metric in zip(("cmax", "last", "window"),
                               ("gmean_cmax_ng_ml", "gmean_auclast_h_ng_ml", "gmean_auc_window_h_ng_ml")):
            values = [exp[s, 1][key] for s in ids if exp[s, 1][key] is not None]
            metrics[metric] = np.exp(np.log(values).mean())
        return exp, ids, metrics
    diffs = {}
    trt = {"VICTIM_WITH_INHIBITOR": "T", "VICTIM_ALONE": "R"}
    for s, g in ledger.groupby("USUBJID"):
        if not g.ANALYSIS_COHORT.eq("RANDOMIZED").all():
            continue
        seq = "".join(trt[v] for v in g.sort_values("PERIOD").ASSIGNED_TREATMENT)
        assert g.SEQUENCE.eq(seq).all() and seq in ("TR", "RT")
        if (g.ADMINISTERED_DOSE_MG != g.PRESCRIBED_DOSE_MG).any():
            continue
        if not all(exp.get((s, p), {}).get("window") for p in (1, 2)):
            continue
        ratio = [exp[s, seq.index("T")+1][k]/exp[s, seq.index("R")+1][k] for k in ("last", "cmax")]
        diffs[s] = [1, 1 if seq == "RT" else -1, *np.log(ratio)]
    z = np.array(list(diffs.values()))
    x, y = z[:, :2], z[:, 2:]
    assert min(sum(x[:, 1] == v) for v in (-1, 1)) >= 2
    coef = np.linalg.lstsq(x, y, rcond=None)[0]
    df = len(z)-2
    se = np.sqrt(((y-x@coef)**2).sum(axis=0)/df*np.linalg.inv(x.T@x)[0, 0])
    out = dict(n_primary_pairs=len(z))
    for k, name in enumerate(("auc", "cmax")):
        for suffix, scale in (("gmr", 0), ("ci90_lower", -1), ("ci90_upper", 1)):
            out[name+"_"+suffix] = np.exp(coef[0, k]+scale*t.ppf(.95, df)*se[k])
    return exp, sorted(diffs), out


def review(case):
    task = ROOT/"tasks"/case
    data = task/"data"
    ledger = pd.read_csv(data/"assignment.csv").merge(
        pd.read_csv(data/"administration.csv"), on=KEY, validate="1:1", how="outer")
    raw = pd.read_csv(data/"raw_edc_extract.csv").rename(columns={
        "Subj_Identifier": "USUBJID", "Period_Num": "PERIOD", "Nom_Hr": "NOMTIME"})
    obs = raw[raw.Ev_Flag == 0]
    assert obs[["LLOQ_Flag_Raw", "Mdv_Flag"]].eq(0).all().all()
    assert obs.CONC_ng_mL.notna().all() and raw.EDC_Extract_Date.eq("2026-11-15").all()
    events = pd.read_csv(data/"sample_adjudication.csv").sort_values("USUBJID")
    assert len(events) == 2 and events.PERIOD.eq(1).all() and events.NOMTIME.eq(4).all()
    obs = obs.merge(events, on=KEY+["NOMTIME"], how="left", validate="1:1")
    assert obs.DECISION.eq("EXCLUDE_SAMPLE").sum() == 2
    sid = events.USUBJID.iloc[0]
    base = obs[obs.DECISION.isna()]
    revised = obs[obs.DECISION.isna() | (obs.USUBJID == sid)]
    cross = case.startswith("d5")
    a, ids, before = calculate(base, ledger, cross)
    b, ids2, after = calculate(revised, ledger, cross)
    assert ids == ids2 and sid in ids
    assert set(a) == set(b) and [k for k in a if a[k] != b[k]] == [(sid, 1)]
    assert (a[sid, 1]["cmax"] == b[sid, 1]["cmax"]) == cross
    query = None
    for s in sorted(set(ids)-set(events.USUBJID)):
        g = base[(base.USUBJID == s) & (base.PERIOD == 1)].sort_values("Act_Time_hr")
        c = g.CONC_ng_mL
        hits = g[(g.Act_Time_hr >= 8) & (g.Act_Time_hr > g.Act_Time_hr.loc[c.idxmax()]) &
                 (c.shift() > 0) & (c > 2*c.shift())]
        if len(hits):
            idx = hits.index[0]
            query = dict(subject=s, nominal=g.NOMTIME.loc[idx], actual=g.Act_Time_hr.loc[idx],
                         previous=c.shift().loc[idx], concentration=c.loc[idx],
                         inverted=bool(g.NOMTIME.diff().lt(0).any()))
            break
    assert query is not None
    answer = json.loads((task/"grader/gold_solution/solution.json").read_text())
    from synthetic_factory.expanded_workflow import evaluate_expanded_task
    with TemporaryDirectory() as tmp:
        copy = Path(tmp)/case
        for name in ("docs", "data"):
            shutil.copytree(task/name, copy/name)
        events.iloc[1:].to_csv(copy/"data/sample_adjudication.csv", index=False)
        updated = evaluate_expanded_task(copy)
    for computed, table, ref in ((before, a, answer), (after, b, updated)):
        evidence = ref["benchmark_evidence"]
        if cross:
            assert ids == sorted(r["usubjid"] for r in evidence["population"]
                                 if r["included_in_primary_pairs"])
        rows = evidence["subject_exposure"]
        assert len(rows) == len(table if cross else ids)
        assert {(r["usubjid"], r["period"]) for r in rows} == {
            k for k in table if cross or k[1] == 1}
        for row in rows:
            profile = table[row["usubjid"], row["period"]]
            for name, field in (("last", "auclast_h_ng_ml"), ("cmax", "cmax_ng_ml"),
                                ("window", "auc_window_h_ng_ml")):
                value = profile[name]
                assert row[field] is None if value is None else abs(row[field]-value) < 5.1e-7

        for key, val in computed.items():
            assert abs(val-ref["metrics"][key]) < 5.1e-7, (key, val, ref["metrics"][key])
    return dict(assignments=len(ledger), specimens=len(obs), profiles=len(a),
                missing_periods=len(ledger)-len(a), eligible=len(ids), retained_query=query,
                retracted=sid, unchanged_exclusion=events.USUBJID.iloc[1],
                profile_A=a[sid, 1], profile_B=b[sid, 1], aggregate_A=before, aggregate_B=after)


if __name__ == "__main__":
    print(json.dumps({case: review(case) for case in ("d1_tierc_020", "d5_tierc_128")},
                     indent=2, allow_nan=False))
