"""Check locked inputs, timing support and query traces without fitting any targets."""
from pathlib import Path
import json
from hashlib import sha256
import shutil
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def inspect(out):
    for line in (HERE/"draw1.sha256").read_text().splitlines():
        digest, path = line.split()
        assert sha256((HERE/"draw1"/path).read_bytes()).hexdigest() == digest
    fig, axes = plt.subplots(2,4,figsize=(13,6),sharex=True,sharey=True,layout="constrained")
    for row,num in enumerate(("105","107")):
        p = HERE/"draw1"/num
        case = "d4_tierc_"+num
        task = HERE.parents[3]/"tasks"/case
        public = out/case
        for part in ("docs","data"):
            shutil.copytree(task/part,public/part,ignore=shutil.ignore_patterns("evaluation_contract.json","pediatric"))
            shutil.copytree(p/part,public/part,dirs_exist_ok=True)
        shutil.copyfile(HERE/"protocol.md",public/"docs/pediatric.md")
        settings = json.loads((p/"docs/pediatric.json").read_text())
        data = p/"data/pediatric"
        pts = pd.read_csv(data/"subjects.csv").merge(pd.read_csv(data/"administration.csv"),on="subject",validate="1:1")
        samples = pd.read_csv(data/"samples.csv")
        arch = pd.read_csv(p/"withheld.csv")
        assert set(arch.subject) <= set(pts.subject) and not set(arch.specimen) & set(samples.specimen)
        assert (np.minimum(100,pts.kg*100/70).round(3)==pts.prescribed).all()
        act = pd.read_csv(data/"adjudication.csv")
        assert act.specimen.is_unique and samples.specimen.is_unique and set(act.specimen) <= set(samples.specimen)
        samples = samples.merge(act,on="specimen",how="left")
        assert samples.ng_ml.isna().equals(samples.blq.eq(1))
        for ax,(name,sub) in zip(axes[row],pts.groupby("stratum",sort=False)):
            count = 0
            peaks = []
            for s in sub.itertuples():
                g = samples[(samples.subject==s.subject)&(samples.action!="EXCLUDE")].sort_values("actual_h")
                if not len(g):
                    continue
                assert g.actual_h.is_unique and g.actual_h.min()==0 and g[g.ng_ml>0].actual_h.max()>=24
                times = g.loc[g.ng_ml>0,"actual_h"]
                count += int(times.between(*settings["early"]).any() and times.between(8,24).any()
                             and s.actual==s.prescribed)
                peaks.append(g.ng_ml.max()/s.actual)
                ax.plot(g.actual_h,g.ng_ml,color="#16667a",alpha=.32,lw=.75,marker=".",ms=2)
                query = g[g.action=="QUERY"]
                ax.scatter(query.actual_h,query.ng_ml,s=19,color="#be4315",zorder=4)
            ax.axvspan(8,24,color="#f5cc78",alpha=.16)
            ax.set_title(f"{num}  {name}   {count}/{len(sub)}",fontsize=10)
            ax.set_yscale("log")
            print(num,name,count,len(sub),"median Cmax/mg",round(float(np.median(peaks)),2))
        axes[row,0].set_ylabel("Measured ng/mL")
    axes[0,3].set_axis_off()
    axes[0,3].text(.02,.7,"First draw • NEW\n105 oral  /  107 IV\n\nOrange points: open queries\nShading: late sampling window\nCounts: usable / assigned",transform=axes[0,3].transAxes,va="top")
    fig.supxlabel("Actual hours from dose start")
    fig.savefig(out/"profiles.png",dpi=110)


if __name__ == "__main__":
    inspect(Path(sys.argv[1]))
