"""151 historical IV audit using the public ledgers and independent quadrature."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
TASK = HERE.parents[3]/"tasks/d6_tierc_151"


def area(group):
    conc = pd.to_numeric(group.CONC_ng_mL.where(group.LLOQ_Flag_Raw == 0))
    clock = group.Act_Time_hr
    assert (clock[group.LLOQ_Flag_Raw == 1] == 0).all()
    series = conc.fillna(0).groupby(clock).mean().sort_index()
    if series.index.max() < 336:
        return None
    total = 0.
    for (t, x), (u, y) in zip(series.items(), list(series.items())[1:]):
        if t >= 336:
            break
        def interpolate(s):
            r = (s-t)/(u-t)
            return x*(y/x)**r if 0 < y < x else x+(y-x)*r
        total += quad(interpolate, t, min(336, u))[0]
    return total


def audit():
    folder = TASK/"data"
    read = lambda name: pd.read_csv(folder/(name+".csv"))
    k = ["USUBJID", "PERIOD"]
    d = read("administration").merge(read("assignment"), how="outer", on=k, validate="1:1")
    assert d.ROUTE.eq("IV").all() and d.DOSE_START_H.eq(504*(d.PERIOD-1)).all()
    raw = read("raw_edc_extract").rename(columns={"Subj_Identifier":"USUBJID", "Period_Num":"PERIOD",
                                                  "Nom_Hr":"NOMTIME"})
    joined = raw[raw.Ev_Flag == 0].merge(d[k+["ANALYSIS_COHORT", "ASSIGNED_TREATMENT"]],
        on=k, suffixes=("_raw", ""), validate="m:1")
    assert len(joined) == raw.Ev_Flag.eq(0).sum()
    adjudication = read("sample_adjudication")
    merged = joined.merge(adjudication, on=k+["NOMTIME"], how="left", validate="m:1")
    retained = merged[merged.DECISION != "EXCLUDE_SAMPLE"].copy()
    assert len(merged)-len(retained) == len(adjudication)
    retained["value"] = pd.to_numeric(retained.CONC_ng_mL.where(retained.LLOQ_Flag_Raw == 0))
    late = retained[retained.Act_Time_hr == 504].copy()
    late.PERIOD += 1
    paired = retained[retained.NOMTIME == 0].merge(late, on=k, validate="1:1")
    ratios = paired.value_x/paired.value_y
    results = []
    for sid, block in retained.groupby("USUBJID"):
        first = block[block.PERIOD == 1]
        second = block.loc[(block.PERIOD == 2) & (block.NOMTIME == 0), "value"]
        later = block.loc[block.PERIOD > 1, "ADA_STATUS"]
        results.append(dict(subject=sid, cohort=first.ANALYSIS_COHORT.iloc[0], auc=area(first),
                            cmax=first.value.max(), predose2=second.item() if len(second) else None,
                            ada=int(later.eq(1).any()) if len(later) else None))
    profiles = pd.DataFrame(results).set_index("subject")
    report = dict(records=len(raw), observations=len(merged), excluded=len(adjudication),
                  assignments=len(d), modifications=int((d.PRESCRIBED_DOSE_MG != d.ADMINISTERED_DOSE_MG).sum()),
                  treatment_disagreements=int((joined.Trt_Arm_Raw != joined.ASSIGNED_TREATMENT).sum()),
                  boundary_pairs=len(paired), unequal_concentrations=int((ratios != 1).sum()),
                  predose_to_previous_end_range=[ratios.min(), ratios.max()],
                  mixed_ada_periods=int((retained.groupby(k).ADA_STATUS.nunique() > 1).sum()))
    for label, group in profiles.groupby("cohort"):
        report[label] = dict(assigned=len(group), evaluable=group.count().to_dict(),
                             observed_positive=int(group.ada.sum()),
                             gmeans={name: np.exp(np.log(group[name].dropna()).mean())
                                     for name in ["auc", "cmax", "predose2"]})
    return report, profiles


def verify():
    report, profiles = audit()
    independent = json.loads((HERE/"independent/blind.json").read_bytes())
    gold = json.loads((TASK/"grader/gold_solution/solution.json").read_bytes())
    schema = json.loads((TASK/"solution_schema.json").read_bytes())
    alt = pd.DataFrame(independent["profiles"]).set_index("subject").sort_index()
    assert alt.index.equals(profiles.index)
    for key in ("cmax", "auc", "predose2", "ada"):
        np.testing.assert_allclose(profiles[key], alt[key], rtol=1e-11, atol=1e-8, equal_nan=True)
    report["max_abs_auc_difference"] = (profiles.auc-alt.auc).abs().max()
    for key, value in independent["metrics"].items():
        if key != "rp2d_status":
            assert np.isclose(gold["metrics"][key], value, rtol=0, atol=5.1e-7)
    status = schema["properties"]["metrics"]["properties"]["rp2d_status"]["enum"]
    assert status == [gold["metrics"]["rp2d_status"]]
    report["rp2d_check"] = dict(public_schema=status, blind_without_schema=independent["metrics"]["rp2d_status"])
    evidence = gold["benchmark_evidence"]
    primary = pd.read_csv(TASK/"data/administration.csv").query("PERIOD == 1").set_index("USUBJID")
    assert set(profiles.index) == {r["usubjid"] for r in evidence["window_analysis_set"]}
    for r in evidence["window_analysis_set"]:
        subject = profiles.loc[r["usubjid"]]
        assert subject.cohort == r["assigned_cohort"]
        eligible = subject.cohort != "EXPLORATORY_LEAD_IN" and primary.at[r["usubjid"], "ADMINISTERED_DOSE_MG"] > 0
        assert (eligible and pd.notna(subject.auc)) == r["eligible_window_auc"]
        assert (eligible and subject.cmax > 0) == r["eligible_cmax"]
    assert set(profiles[profiles.ada == 1].index) == {r["usubjid"] for r in evidence["postbaseline_ada_subjects"]}
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
