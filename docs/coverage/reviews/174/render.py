"""Optional reviewer utility. Pass solution.json and output PNG paths."""
import json
import sys

import matplotlib.pyplot as plt
import pandas as pd

with open(sys.argv[1]) as stream:
    tables = json.load(stream)["benchmark_evidence"]
res = pd.DataFrame(tables["diag_residual"])
vpc = pd.DataFrame(tables["diag_vpc"])
panels = res.groupby(["panel", "model"])
fig, axes = plt.subplots(len(panels), 4, figsize=(13, 2.65*len(panels)), squeeze=False,
                         layout="constrained")
for ax, ((panel, model), frame) in zip(axes, panels):
    check = vpc[(vpc.panel == panel) & (vpc.model == model)].sort_values("nominal_h")
    t = check.nominal_h.to_numpy()
    for axis, x in zip(ax, ["actual_h", "pred"]):
        axis.scatter(frame[x], frame.residual, s=4, alpha=.25, color="#174b78")
        axis.axhline(0, color="#c45521", lw=1)
        axis.set_ylim(-4.3, 4.3)
    ax[0].set_ylabel(f"{panel} · {model}\nMarginal residual")
    ax[1].set_xscale("log")
    for field, color in [("q10", "#21629a"), ("q50", "#058064"), ("q90", "#b86012"), ("blq", "#5c4387")]:
        axis = ax[3 if field == "blq" else 2]
        axis.fill_between(t, check[field+"_lo"].to_numpy(), check[field+"_hi"].to_numpy(),
                          color=color, alpha=.24)
        axis.plot(t, check[field], "o-", color=color, lw=1, ms=3, label=field)
    ax[2].set_yscale("log")
    ax[3].set_ylim(-3, max(4, check.blq.max()+8, check.blq_hi.max()+8))
    for axis in ax:
        axis.grid(alpha=.15)
    for axis, name in zip(ax, ("Actual h", "Median prediction (ng/mL)", "Nominal h", "Nominal h")):
        axis.set_xlabel(name)
for ax, title in zip(axes[0], ("Residual vs time", "Residual vs prediction",
                               "Quantified pcVPC (ng/mL)", "BLQ count")):
    ax.set_title(title)
axes[0, 2].legend(fontsize=7)
fig.savefig(sys.argv[2], dpi=130)
