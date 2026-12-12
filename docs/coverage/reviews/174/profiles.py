"""Source overview. Run from the repository root with the output path as argument."""
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import pandas as pd

task = Path("tasks/d7_tierc_174")
plan = json.loads((task/"docs/analysis_plan.json").read_text())
primary = pd.read_csv(task/plan["primary_data"], low_memory=False)
raw = primary[(primary.Period_Num == plan["diagnostic"]["period"]) &
              (primary.Ev_Flag == 0) & (primary.Act_Time_hr > 0) & (primary.Nom_Hr > 0)]
raw = raw.rename(columns=dict(Subj_Identifier="subject", Act_Time_hr="actual_h",
                              CONC_ng_mL="concentration", LLOQ_Flag_Raw="blq"))
panels = pd.read_csv(task/"data/diagnostic/samples.csv")
fig, axes = plt.subplots(2, 4, figsize=(14, 6), layout="constrained")
for col, (title, data) in enumerate([("Original before adjudication", raw), *panels.groupby("panel")]):
    axes[0, col].set_title(f"{title} · {data.subject.nunique()} subjects")
    for _, rows in data.groupby("subject"):
        rows = rows.sort_values("actual_h")
        y = pd.to_numeric(rows.concentration.where(rows.blq == 0))
        for ax in axes[:, col]:
            ax.plot(rows.actual_h, y, ".-", lw=.45, ms=1.3, color="#125281", alpha=.23)
    axes[1, col].set_yscale("log")
    axes[1, col].set_xlabel("Actual time (h)")
axes[0, 0].set_ylabel("ng/mL")
axes[1, 0].set_ylabel("ng/mL · log scale")
fig.savefig(sys.argv[1], dpi=120)
