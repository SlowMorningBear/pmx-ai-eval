"""Check the original measured profiles in paired subject panels."""
from collections import defaultdict
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from ddi_preflight import source

groups = defaultdict(lambda: defaultdict(list))
for row in source("pkpd_clean"):
    if row["EVID"] == "0" and float(row["TIME"]) > 0:
        groups[row["USUBJID"]][row["TRT"]].append(row)

fig, axs = plt.subplots(8, 4, figsize=(10, 13), sharex=True, sharey=True)
for ax, (sub, tx) in zip(axs.flat, sorted(groups.items()), strict=True):
    for name, color in zip(("VICTIM_ALONE", "VICTIM_WITH_INHIBITOR"), ("#065F73", "#C24418")):
        records = sorted(tx[name], key=lambda r:float(r["TIME"]))
        xy = [(float(r["TIME"]),float(r["DV"])) for r in records if r["BLOQ"]=="0"]
        ax.semilogy(*zip(*xy), ".-", lw=1, ms=3, color=color)
        for r in records:
            if r["BLOQ"] == "1":
                ax.scatter(float(r["TIME"]), .5, marker="v", color=color, s=12)
    ax.set_title(sub[-4:]+"   "+records[0]["SEQUENCE"]+"   "+records[0]["FAST_FED_STATUS"], fontsize=8)
    ax.set_xticks([0, 12, 24, 36, 48])
    ax.set_ylim(.32, 5000)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=.18)
fig.supxlabel("Recorded time after dose (h)", fontsize=10)
fig.supylabel("Measured concentration (ng/mL, log scale)", fontsize=10)
fig.suptitle("113   |   Original DDI profiles by subject", fontsize=15)
fig.legend(handles=[Line2D([], [], color="#065F73", label="Victim alone"),
                    Line2D([], [], color="#C24418", label="With inhibitor"),
                    Line2D([], [], color="#555555", marker="v", ls="", label="BLQ marked at assay limit")],
           loc="upper center", ncol=3, bbox_to_anchor=(.5,.966), frameon=False)
fig.tight_layout(rect=(.018,.014,1,.962))
fig.savefig(sys.argv[1], dpi=108)
