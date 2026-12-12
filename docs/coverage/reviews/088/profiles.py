"""Plot observed historical profiles and corrected, supplied follow-up intervals."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


parser = argparse.ArgumentParser()
parser.add_argument("--followup", type=Path, default=Path("tasks/d3_tierc_088"))
args = parser.parse_args()
out = Path(__file__).parent
historical = Path("tasks/d3_tierc_088/data")
raw = pd.read_csv(historical/"raw_edc_extract.csv", low_memory=False)
raw = raw[raw.Ev_Flag == 0].copy()
raw["value"] = pd.to_numeric(raw.CONC_ng_mL, errors="coerce")
exclude = pd.read_csv(historical/"sample_adjudication.csv")
bad = set(zip(exclude.USUBJID, exclude.PERIOD, exclude.NOMTIME))
raw["excluded"] = [(s, p, h) in bad for s, p, h in zip(raw.Subj_Identifier, raw.Period_Num, raw.Nom_Hr)]
source = args.followup/"data/landmark"
base = pd.read_csv(source/"participants.csv").set_index("subject")
days = pd.read_csv(source/"administrations.csv").set_index("record_id")
changes = pd.read_csv(source/"corrections.csv").query("status=='CONFIRMED'").sort_values("revision")
days.update(changes.drop_duplicates("record_id", keep="last").set_index("record_id"))
days["day"] = (pd.to_datetime(days.date)-pd.to_datetime(days.subject.map(base.start_date))).dt.days+1
assert days.index.is_unique and len(days) == 8385
assert days.groupby("subject").day.apply(lambda x: sorted(x) == list(range(1, len(x)+1))).all()
assert (days.groupby("subject").size().sort_index() ==
        ((pd.to_datetime(base.treated_through)-pd.to_datetime(base.start_date)).dt.days+1).sort_index()).all()
assert days.loc[days.actual_mg.eq(0), "auc"].gt(0).all()
arms = pd.read_csv(historical/"administration.csv").query("PERIOD==1").set_index("USUBJID").PRESCRIBED_DOSE_MG
print("Days, confirmed keys, holds, missing intervals", len(days), changes.record_id.nunique(),
      int(days.actual_mg.eq(0).sum()), days.auc.isna().sum())
print("Median AUC/mg on unmodified days", (days.auc/days.actual_mg)[days.actual_mg.eq(days.subject.map(arms))].median())
curves = list(raw.groupby("Subj_Identifier"))
for scale in ("linear", "log", "intervals"):
    fig, panels = plt.subplots(20, 11, figsize=(22, 30))
    for ax, (subject, data) in zip(panels.flat, curves):
        if scale == "intervals":
            d = days[days.subject == subject].sort_values("day")
            ax.axvline(14.5, color="#a7a7a7", lw=.8)
            ax.plot(d.day, d.auc, color="#135786", lw=1)
            modified = d.actual_mg != arms[subject]
            ax.scatter(d.day[modified], d.auc[modified], s=6, color="#ce541a")
            ax.set_xlim(0, 43)
            ax.set_ylim(bottom=0)
        else:
            for period, block in data.groupby("Period_Num"):
                z = block.sort_values("Act_Time_hr")
                qualified = (z.LLOQ_Flag_Raw == 0) & ~z.excluded
                if scale == "log":
                    qualified &= z.value > 0
                color = ("#1761a0", "#dd6700", "#258560")[period-1]
                ax.plot(z.Act_Time_hr[qualified], z.value[qualified], ".-", ms=3, lw=.85, color=color)
                if z.excluded.any():
                    ax.scatter(z.Act_Time_hr[z.excluded], z.value[z.excluded], marker="x", s=12, c="black")
                blq = z.LLOQ_Flag_Raw == 1
                if blq.any():
                    ax.scatter(z.Act_Time_hr[blq], [.5]*sum(blq), marker="v", s=10, c=color)
            ax.set_xlim(-2, 57)
            if scale == "log":
                ax.set_yscale("log")
                ax.minorticks_off()
                low, high = ax.get_ylim()
                ticks = np.geomspace(low, high, 4)[1:3]
                ax.set_yticks(ticks, labels=[f"{x:.3g}" for x in ticks])
            else:
                ax.set_ylim(bottom=0)
        ax.set_title(f"{subject[-4:]}    {arms[subject]:g} mg", loc="left", fontsize=8, pad=2)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=6, length=2, pad=1)
    title = ("Day vs 24-hour interval AUC (h·ng/mL)   /   orange = dose change    line = landmark"
             if scale == "intervals" else
             "Actual hour vs ng/mL   /   "+scale+"    1 blue   2 orange   3 green   × excluded   ▾ BLQ at LLOQ")
    fig.suptitle("088    /    "+title, y=.994, fontsize=15)
    fig.subplots_adjust(left=.03, right=.995, top=.975, bottom=.012, hspace=.58, wspace=.42)
    fig.savefig(out/(scale+".png"), dpi=110)
    plt.close(fig)
