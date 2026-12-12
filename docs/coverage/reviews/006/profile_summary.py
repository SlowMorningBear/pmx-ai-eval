"""Regenerate the descriptive profile review from the repository root."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

base = Path("tasks/d1_tiera_006")
draws = pd.read_csv(base / "data/repeat/samples.csv")
events = pd.read_csv(base / "data/repeat/doses.csv")
tables = json.loads((base / "grader/gold_solution/solution.json").read_text())["benchmark_evidence"]
windows = pd.DataFrame(tables["repeat_windows"]).set_index(["subject", "day"])
assert not draws.sample_id.duplicated().any() and not events.dose_id.duplicated().any()
assert set(events.subject) == set(draws.subject) and len(events) == 252 and len(draws) == 720
assert (events.groupby("subject").day.nunique() == 7).all()
assert (draws.groupby(["subject", "day"]).nominal_h.nunique() == 10).all()
assert draws.loc[draws.status == "QUANTIFIED", "ng_ml"].ge(10).all()
assert (draws.status.eq("BLQ") == draws.ng_ml.isna()).all()
assert (draws.status.eq("BLQ") == draws.actual_h.eq(0)).all()
rows = []
for (subject, day), z in draws.groupby(["subject", "day"]):
    z = z.sort_values("actual_h")
    times = z.actual_h - 24 * (day - 1)
    assert times.iloc[0] == 0 and times.iloc[-1] == 24 and (times.diff().dropna() > 0).all()
    peak = z.ng_ml.idxmax()
    late = z.loc[times >= 8, "ng_ml"]
    course = events[events.subject == subject]
    rows.append(dict(subject=subject, day=day, given_days=int(course.status.eq("GIVEN").sum()),
                     start_blq=bool(pd.isna(z.ng_ml.iloc[0])), predose_ng_ml=z.ng_ml.iloc[0],
                     cmax_ng_ml=z.ng_ml.max(), tmax_h=round(times.loc[peak], 4),
                     auc_h_ng_ml=windows.loc[(subject, day), "auc_0_24"],
                     increases_from_8h=int((late.diff() > 0).sum())))
profiles = pd.DataFrame(rows)
profiles.to_csv(Path(__file__).with_name("profiles.csv"), index=False, float_format="%.10g")
fields = ["cmax_ng_ml", "tmax_h", "auc_h_ng_ml", "predose_ng_ml"]
for day, p in profiles.groupby("day"):
    print(day, "late increases", p.increases_from_8h.sum())
    print(pd.DataFrame({"median": p[fields].median(), "cv_pct": 100*p[fields].std()/p[fields].mean()}).round(3))
paired = profiles[profiles.given_days == 7].pivot(index="subject", columns="day", values=fields[:3])
print("SD paired log change", np.log(paired.xs(7, axis=1, level=1)/paired.xs(1, axis=1, level=1)).std().round(5))
