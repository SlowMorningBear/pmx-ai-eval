"""Independent reconstruction of observed D8 support before trial design."""

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest


def exposure(obs, horizon):
    pairs = {}
    first = min((clock for clock, value, blq in obs if clock > 0 and not blq and value > 0),
                default=math.inf)
    for clock, value, blq in obs:
        if clock < 0 or (blq and clock >= first):
            continue
        if blq or math.isfinite(value):
            pairs.setdefault(clock, []).append(0.0 if blq else value)
    if not pairs or min(pairs) != 0 or max(pairs) < horizon:
        return None
    points = [(clock, np.mean(values)) for clock, values in sorted(pairs.items())]
    auc = 0.
    for (a, lo), (b, hi) in zip(points, points[1:]):
        length = min(b, horizon) - a
        if 0 < hi < lo:
            rate = math.log(hi / lo) / (b - a)
            auc += lo * math.expm1(rate * length) / rate
        else:
            auc += length * (lo + 0.5 * (hi - lo) * length / (b - a))
        if b >= horizon:
            break
    return float(auc)


def observed(task):
    plan = json.loads((task / "docs/analysis_plan.json").read_text())
    scope = plan["scenario"]

    def first(file):
        table = pd.read_csv(task / "data" / file)
        return table[table.PERIOD == 1]

    doses = first("administration.csv")
    roster = first("assignment.csv").merge(doses, validate="1:1", on=["USUBJID", "PERIOD"])
    assert len(roster) == 750
    excluded = first("sample_adjudication.csv")
    assert (excluded.DECISION == "EXCLUDE_SAMPLE").all()
    omit = set(zip(excluded.USUBJID, excluded.NOMTIME))
    raw = pd.read_csv(task / plan["primary_data"], low_memory=False)
    levels = raw.groupby("Subj_Identifier").ASSIGNED_DOSE_LEVEL.first()
    roster["level"] = roster.USUBJID.map(levels)
    assert roster.level.notna().all() and scope["dose_basis"] == "mg"
    draws = raw[(raw.Period_Num == 1) & (raw.Ev_Flag == 0)]
    profiles = {}
    for row in draws.itertuples(index=False):
        key = row.Subj_Identifier
        if (key, row.Nom_Hr) in omit:
            continue
        blq = row.LLOQ_Flag_Raw == 1
        profiles.setdefault(key, []).append((row.Act_Time_hr, 0. if blq else float(row.CONC_ng_mL), blq))
    roster["auc"] = roster.USUBJID.map({key: exposure(rows, scope["exposure_window_h"])
                                        for key, rows in profiles.items()})
    main = roster[roster.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN"].sort_values("USUBJID")
    roster.sort_values("USUBJID", inplace=True)
    levels = []
    rng = np.random.Generator(np.random.PCG64(scope["seed"]))
    for mg in scope["candidate_doses_mg"]:
        cohort = main[main.level == mg]
        eligible = cohort[cohort.auc > 0]
        tol = scope["dose_match_absolute_tolerance_mg"]
        matched = eligible[(abs(eligible.ADMINISTERED_DOSE_MG - eligible.PRESCRIBED_DOSE_MG) <= tol)
                           & (abs(eligible.PRESCRIBED_DOSE_MG - mg) <= tol)]
        auc = matched.auc
        count = int((auc >= scope["target_auc_h_ng_ml"]).sum())
        interval = binomtest(count, len(auc)).proportion_ci(.95) if len(auc) else None
        virtual_n = scope["virtual_subjects"]
        virtual = int((rng.choice(auc.to_numpy(), virtual_n) >= scope["target_auc_h_ng_ml"]).sum()) if len(auc) else None
        wilson = binomtest(virtual, virtual_n).proportion_ci(.95, method="wilson") if len(auc) else None
        levels.append(dict(dose_mg=mg, assigned=len(cohort), missing=len(cohort)-len(eligible),
                           deviations=len(eligible)-len(matched), evaluable=len(auc), attained=count,
                           exact95=list(interval) if interval else None, virtual=virtual,
                           wilson95=list(wilson) if wilson else None))
    selected = next((r["dose_mg"] for r in levels if r["exact95"] and
                     r["exact95"][0] >= scope["minimum_attainment"]), None)
    return dict(task=task.name, assigned=len(roster), non_exploratory=len(main),
                candidates=levels, observed_exercise_dose=selected), roster


def check(task):
    estimates, roster = observed(task)
    gold = json.loads((task / "grader/gold_solution/solution.json").read_text())
    tables = gold["benchmark_evidence"]
    metrics = gold["metrics"]
    index = roster.set_index("USUBJID")
    windows = tables["window_analysis_set"]
    assert len(windows) == len(index) and {r["usubjid"] for r in windows} == set(index.index)
    for row in windows:
        person = index.loc[row["usubjid"]]
        assert row["assigned_cohort"] == person.ANALYSIS_COHORT
        assert row["eligible_window_auc"] == (person.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN" and person.auc > 0)
    support = {r["dose_level"]: r for r in tables["scenario_dose_support"]}
    assert len(support) == len(tables["scenario_dose_support"]) == len(estimates["candidates"])
    for i, r in enumerate(estimates["candidates"], 1):
        row = support[r["dose_mg"]]
        for key, name in [("assigned", "assigned_subjects"), ("missing", "missing_window_auc_subjects"),
                          ("deviations", "dose_deviation_subjects"), ("evaluable", "eligible_subjects"),
                          ("attained", "observed_attainers")]:
            assert row[name] == r[key]
        assert row["evidence_source"] == ("DIRECT_DOSE_COHORT" if r["evaluable"] else "UNSUPPORTED_DOSE")
        assert row["meets_attainment_criterion"] == bool(r["exact95"] and r["exact95"][0] >= .90)
        prefix = f"candidate_{i}_"
        assert metrics[prefix + "observed_subjects"] == r["evaluable"]
        expected = {"observed_attainment_pct": r["attained"]/r["evaluable"] if r["evaluable"] else None,
                    "virtual_pta_pct": r["virtual"]/2000 if r["evaluable"] else None}
        for source, name in [("exact95", "cohort_exact_ci95"), ("wilson95", "virtual_wilson_ci95")]:
            for side, value in zip(["lower", "upper"], r[source] or [None, None]):
                expected[name + "_" + side + "_pct"] = value
        for suffix, value in expected.items():
            actual = metrics[prefix + suffix]
            if value is None:
                assert actual is None
            else:
                assert abs(actual - 100 * value) < 1e-7
    assert metrics["selected_scenario_dose"] == estimates["observed_exercise_dose"]
    decision = "SUPPORTED_EXERCISE_DOSE" if estimates["observed_exercise_dose"] else "NO_SUPPORTED_DOSE"
    assert metrics["attainment_decision"] == decision
    return estimates


if __name__ == "__main__":
    results = [check(Path(f"tasks/d8_tierc_{n}")) for n in (199, 200)]
    print(json.dumps(results, indent=2, allow_nan=False))
