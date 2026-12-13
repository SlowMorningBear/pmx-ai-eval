"""Optional reviewer plots. Run as a module after generating the task."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
import pandas as pd

here = Path(__file__).resolve().parent
task = here.parents[3]/"tasks/d6_tierc_151"
data = task/"data/route151"
e = json.loads((task/"grader/gold_solution/solution.json").read_bytes())["benchmark_evidence"]
pk = pd.DataFrame(e["route_samples"]).merge(pd.read_csv(data/"pk.csv")[["record", "pipeline", "cycle"]])
pk = pk[pk.cycle.eq(1) & pk.action.eq("QUANTIFIED")]
profiles = pd.DataFrame(e["route_profiles"]).set_index("subject")
fig, axes = plt.subplots(2, 3, figsize=(13, 7), layout="constrained")
for i, (route, color) in enumerate([("IV", "#154780"), ("SC", "#006f60")]):
    group = pk[pk.pipeline.eq(route)]
    for sid, block in group.groupby("subject"):
        line = block.groupby("clock_h").native.mean()
        late = profiles.at[sid, "tmax"] > 168
        for ax in axes[i, :2]:
            ax.plot(line.index, line, ".-", color="#c55a13" if late else color, alpha=.66 if late else .22,
                    ms=2, lw=.8)
            ax.set_xlabel("Actual time (h)")
            ax.set_ylabel("Native assay (µg/mL)")
    axes[i, 1].set_yscale("log")
    axes[i, 0].set_title(route+" · first dose")
    axes[i, 1].set_title(route+" · log scale")
    rows = [r for r in e["route_risk"] if r["cohort"] == "RANDOMIZED" and r["route"] == route]
    ax = axes[i, 2]
    for j, row in enumerate(rows):
        ax.plot([j, j], [row["lower"], row["upper"]], lw=6, color=color, alpha=.45)
        ax.scatter(j, row["observed"], color=color, s=35)
        ax.text(j, row["upper"]+.04, f"{row['positives']}/{row['valid']}", ha="center")
    ax.set_xticks(range(4), [r["visit"] for r in rows])
    ax.set(xlim=(-.5, 3.5), ylim=(-.03, .65), ylabel="Proportion", title=route+" · ADA and missingness bounds")
for ax in axes.flat:
    ax.grid(alpha=.14)
fig.suptitle("Both cohorts   /   Orange marks observed Tmax after 168 h   /   ADA restricted to randomized risk sets")
fig.savefig(here/"review.png", dpi=140)
