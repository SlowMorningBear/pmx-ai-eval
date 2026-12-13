"""As-of specimen adjudication for the two fixed historical PK studies."""
from datetime import datetime, timezone
import json

import numpy as np
import pandas as pd

from synthetic_factory.clinical_crossover import CrossoverProfile, analyze_crossover
from synthetic_factory.reference_exposure import standardize_records, summarize_exposure


def _source_utc(value):
    instant = datetime.strptime(value, "%Y-%m-%dT%H:%M:%SZ")
    return instant.replace(tzinfo=timezone.utc)


def source_history(history, specimens):
    """Validate the whole ledger before computing any snapshot."""
    events = {}
    ids = set()
    for row in history.sort_values(["effective_utc", "source_id"]).itertuples(index=False):
        key = (row.USUBJID, row.PERIOD, row.NOMTIME)
        if key not in specimens or not row.source_id.strip() or row.source_id in ids or not row.reason.strip():
            raise ValueError("Invalid source ID, specimen or reason")
        ids.add(row.source_id)
        when = _source_utc(row.effective_utc)
        chain = events.setdefault(key, [])
        if row.version != len(chain)+1 or row.supersedes != (chain[-1].source_id if chain else ""):
            raise ValueError("Invalid source predecessor or version")
        if chain:
            prev = chain[-1]
            if (when <= _source_utc(prev.effective_utc) or row.field != prev.field or
                    (prev.status, row.status) != ("CONFIRMED", "UNRESOLVED")):
                raise ValueError("Invalid source transition")
        elif (row.field, row.status) not in {("identity", "CONFIRMED"), ("shape", "OPEN")}:
            raise ValueError("Invalid initial decision")
        chain.append(row)
    return events


def source_asof(events, baseline, view, settings):
    cutoff = _source_utc(settings["through"])
    rejected, decisions = baseline.copy(), []
    for key, chain in sorted(events.items()):
        active = next((r for r in reversed(chain) if _source_utc(r.effective_utc) <= cutoff), None)
        status = active.status if active else "NONE"
        if status == "CONFIRMED" or (settings["exclude_unresolved"] and status == "UNRESOLVED"):
            rejected.add(key)
        elif status == "UNRESOLVED":
            rejected.discard(key)
        if key in rejected:
            action = "SENSITIVITY_EXCLUDE" if status == "UNRESOLVED" else "EXCLUDE"
        else:
            action = "RETAIN" if active is None else "RETAIN_FLAG"
        decisions.append(dict(view=view, subject=key[0], period=key[1], nominal=key[2],
                              event=active.source_id if active else "NONE", status=status, action=action))
    return rejected, decisions


def _source_periods(ledger, profiles, view, decisions, rejected, window):
    periods, predose = {}, set()
    for r in ledger.itertuples(index=False):
        key = (r.USUBJID, r.PERIOD)
        events = sorted(d["event"] for d in decisions if d["event"] != "NONE" and
                        (d["subject"], d["period"]) == key)
        raw = profiles.get(key)
        n = len(raw) if raw is not None else 0
        used = raw.loc[[(*key, h) not in rejected for h in raw.NOMTIME]] if n else None
        count = len(used) if n else 0
        peak = last = fixed = None
        if count:
            if used.TIME.eq(0).any():
                predose.add(key)
            stats = summarize_exposure(used, window, False)
            peak, last, fixed = [float(stats[k]) if np.isfinite(stats[k]) else None
                                 for k in ("CMAX", "AUCLAST", "AUC_FIXED")]
        reason = ("NO_RECORDS" if not n else "ALL_EXCLUDED" if not count else
                  "NO_WINDOW" if fixed is None else "COMPLETE")
        periods[key] = dict(view=view, subject=r.USUBJID, period=r.PERIOD, cohort=r.ANALYSIS_COHORT,
                            arm=r.ASSIGNED_TREATMENT, dose=r.ADMINISTERED_DOSE_MG,
                            modified=r.ADMINISTERED_DOSE_MG != r.PRESCRIBED_DOSE_MG,
                            n_raw=n, n_used=count, reason=reason, cmax=peak, last=last,
                            window=fixed, sources="|".join(events) or "NONE")
    return periods, predose


def _source_population(ledger, periods, predose, view, plan):
    cross = plan["domain"] == "D5"
    subjects = []
    for row in ledger[ledger.PERIOD == 1].itertuples(index=False):
        sid = row.USUBJID
        rows = [periods[sid, p] for p in ((1, 2) if cross else (1,))]
        if any(p["cohort"] != ("RANDOMIZED" if cross else "PK_COHORT") for p in rows):
            reason = "OUTSIDE_COHORT"
        elif any(not p["n_used"] for p in rows):
            reason = "MISSING_PROFILE"
        elif cross and any(p["modified"] for p in rows):
            reason = "DOSE_DEVIATION"
        elif any(not p["cmax"] or not p["last"] or
                 (cross and (not p["window"] or (sid, p["period"]) not in predose)) for p in rows):
            reason = "INCOMPLETE_ENDPOINT"
        elif cross and any(p["arm"] != plan["reference_treatment" if code == "R" else "test_treatment"]
                           for p, code in zip(rows, row.SEQUENCE, strict=True)):
            reason = "WRONG_SEQUENCE"
        else:
            reason = "INCLUDED"
        subjects.append(dict(view=view, subject=sid, sequence=row.SEQUENCE, reason=reason,
                             included=reason == "INCLUDED"))
    return subjects


def _source_summary(periods, subjects, view, cross, minimum):
    common = dict(view=view, assigned=len(subjects), missing=sum(not p["n_raw"] for p in periods.values()),
                  excluded=sum(p["n_raw"]-p["n_used"] for p in periods.values()))
    group = [s for s in subjects if s["included"]]
    result = None
    if cross and all(sum(s["sequence"] == seq for s in group) >= minimum for seq in ("RT", "TR")):
        pairs = []
        for s in group:
            for i, role in enumerate(s["sequence"], 1):
                p = periods[s["subject"], i]
                pairs.append(CrossoverProfile(s["subject"], s["sequence"], i, role, p["last"], p["cmax"]))
        result = analyze_crossover(pairs, design="ddi").to_dict()
    for key, endpoint in (("cmax", "CMAX"), ("last", "AUCLAST"), ("window", "WINDOW")):
        if cross and key == "window":
            continue
        values = [periods[s["subject"], 1][key] for s in group if periods[s["subject"], 1][key]]
        estimate = low = high = None
        scope = "INSUFFICIENT"
        if result is not None:
            fit = result["auc" if key == "last" else "cmax"]
            estimate, low, high = fit["gmr"], fit["ci90_lower"], fit["ci90_upper"]
            scope = "EXPOSURE_RATIOS_ONLY"
        elif values and not cross:
            estimate = float(np.exp(np.mean(np.log(values))))
            scope = "DESCRIPTIVE"
        yield dict(common, endpoint=endpoint, n=len(values), estimate=estimate, lower=low, upper=high, scope=scope)


def source_evidence(workspace, plan):
    cfg = json.loads((workspace/"docs/source_plan.json").read_text())
    data = workspace/"data"
    keys = cfg["keys"]
    ledger = pd.read_csv(data/"assignment.csv").merge(pd.read_csv(data/"administration.csv"),
        on=keys[:2], validate="1:1", how="outer", indicator=True)
    raw = standardize_records(pd.read_csv(workspace/plan["primary_data"], low_memory=False))
    obs = raw.loc[raw.EVID == 0].sort_values(keys)
    if (not ledger._merge.eq("both").all() or obs.duplicated(keys).any() or
            not obs.BLOQ.eq(0).all() or not np.isfinite(obs[["TIME", "DV"]]).all().all()):
        raise ValueError("Inconsistent dosing, unquantified or duplicate source observation")
    profiles = dict(tuple(obs.groupby(keys[:2])))
    arms = ledger.set_index(keys[:2]).ASSIGNED_TREATMENT.to_dict()
    if not profiles.keys() <= arms.keys():
        raise ValueError("Unassigned source profile")
    specimens = set(obs[keys].itertuples(index=False, name=None))
    events = source_history(pd.read_csv(workspace/cfg["history"], keep_default_na=False), specimens)
    original = pd.read_csv(data/"sample_adjudication.csv")
    baseline = set(original.loc[original.DECISION == "EXCLUDE_SAMPLE", keys].itertuples(index=False, name=None))
    if not baseline <= specimens:
        raise ValueError("Unmatched baseline exclusion")
    decisions, periods, population, summary = [], [], [], []
    drops = {}
    for view, settings in cfg["views"].items():
        drops[view], actions = source_asof(events, baseline, view, settings)
        table, predose = _source_periods(ledger, profiles, view, actions, drops[view], cfg["window_h"])
        subjects = _source_population(ledger, table, predose, view, plan)
        decisions.extend(actions)
        periods.extend(table.values())
        population.extend(subjects)
        summary.extend(_source_summary(table, subjects, view, plan["domain"] == "D5", cfg["min_per_sequence"]))
    samples = []
    for key, group in profiles.items():
        for r in group.itertuples(index=False):
            specimen = (*key, r.NOMTIME)
            reversed_pair = ((group.NOMTIME-r.NOMTIME)*(group.TIME-r.TIME) < 0).any()
            samples.append(dict(subject=key[0], period=int(key[1]), nominal=r.NOMTIME, actual=r.TIME,
                                concentration=r.DV, mismatch=r.TRT != arms[key], inverted=bool(reversed_pair),
                                **{"keep_"+v.lower(): specimen not in d for v, d in drops.items()}))
    return dict(source_samples=samples, source_decisions=decisions, source_periods=periods,
                source_population=population, source_summary=summary)
