"""Run only after prediction freeze. Requires matplotlib. Run as a module."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
from synthetic_factory.rp054 import rp_sources

here = Path(__file__).resolve().parent
task = here.parents[3]/"tasks/d2_tierc_054"
(people, _, samples), _ = rp_sources(task)
out = json.loads((task/"grader/gold_solution/solution.json").read_bytes())["benchmark_evidence"]
val = pd.read_csv(task/"grader/validation/assays.csv").set_index("record")
samples.update(val[["ng_ml", "blq"]])
samples["time"] = samples.clock_h-samples.dose_clock
samples["arm"] = samples.subject.map(people.schedule)
choices = out["rp_choice"][0]["selected"]
forecasts = pd.DataFrame(out["rp_forecast"]).query("model == @choices").set_index("record")
fig, axes = plt.subplots(3, 3, figsize=(11.5, 8.8), layout="constrained", sharex=True, sharey=True)
for i, category in enumerate(["standard", "reduction", "hold"]):
    for j, day in enumerate((1, 7, 14)):
        ax = axes[i, j]
        frame = samples[(samples.day == day) & (samples.arm == category)]
        for _, block in frame.groupby("subject"):
            color = "#047064" if block.partition.iloc[0] == "validation" else "#2d4f8c"
            block = block.sort_values("time")
            ax.plot(block.time, block.ng_ml, ".-", color=color, ms=3, lw=.7, alpha=.46)
        below = frame[frame.blq == 1]
        ax.scatter(below.time, below.lloq, marker="v", s=14, color="#b65010")
        ax.set_yscale("log")
        ax.grid(alpha=.15)
        ax.set_title(f"{category.capitalize()} · day {day} · {len(below)} BLQ", fontsize=11)
        if j == 0:
            ax.set_ylabel("Plasma ng/mL")
        if i == 2:
            ax.set_xlabel("Hours since dose")
fig.suptitle("Retained oral profiles    /    Blue calibration    ·    Green validation    ·    Triangles at assay limits")
fig.savefig(here/"profiles.png", dpi=125)
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained", sharey=True)
for ax, category in zip(axes, ["standard", "reduction", "hold"]):
    frame = samples[(samples.day == 14) & (samples.arm == category)].join(forecasts, how="inner")
    frame = frame.sort_values("median").reset_index()
    ax.vlines(frame.index, frame.lower, frame.upper, alpha=.5, color="#6b86bb", lw=2)
    ax.plot(frame.index, frame["median"], color="#213968", lw=1)
    ax.scatter(frame.index, frame.ng_ml, color="#007966", s=16)
    below = frame[frame.blq == 1]
    ax.scatter(below.index, below.lloq, marker="v", color="#b65010", s=20)
    ax.set_yscale("log")
    ax.set_title(category.capitalize())
    ax.set_xlabel("Specimen rank by forecast median")
axes[0].set_ylabel("Plasma ng/mL")
fig.suptitle("Day 14   /   Individual 90% population prediction intervals and held-back observations")
fig.savefig(here/"intervals.png", dpi=130)
