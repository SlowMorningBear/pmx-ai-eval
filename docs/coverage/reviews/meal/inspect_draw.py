"""Review source integrity and compare the first draw to an IVP solver."""
from datetime import datetime
import json
from math import log
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent


def check(figure=None):
    def read(name):
        return pd.read_csv(ROOT/"draw1"/(name+".csv"), keep_default_na=False)
    frame = read("assignment")
    assert len(frame) == 48 and frame.groupby("subject").size().eq(2).all()
    assert frame.groupby("subject").sequence.nunique().eq(1).all()
    assert frame.sequence.value_counts().to_dict() == {"FC":24, "CF":24}
    assert frame.assignment_id.is_unique
    for table in ("dose", "meal", "latent"):
        frame = frame.merge(read(table), on=["subject", "period", "dose_id", "version"],
                            validate="one_to_one")
        assert len(frame) == 48
    assert frame.dose_id.is_unique and frame.meal_id.is_unique and frame.version.eq(1).all()
    assert (frame.assigned == frame.observed).all() and read("adjudication").empty
    samples = read("samples")
    assert len(samples) == 816 and samples.specimen.is_unique and samples.lloq_ng_ml.eq(.1).all()
    assert samples.status.value_counts().to_dict() == {"PREDOSE_ZERO":48, "QUANTIFIED":768}
    assert set(samples.dose_id) == set(frame.dose_id)
    if figure:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(6, 4, figsize=(10, 11), sharex=True, sharey=True)
    ratios, errors = [], []
    for i, r in enumerate(frame.itertuples()):
        rows = samples[samples.dose_id==r.dose_id].sort_values("time_h")
        assert len(rows)==17 and rows.subject.eq(r.subject).all() and rows.period.eq(r.period).all()
        assert rows.time_h.equals(rows.nominal_h)
        assert r.sequence[r.period-1] == ("F" if r.observed == "FED" else "C")
        start = datetime.fromisoformat(r.dose_utc.replace("Z", "+00:00"))
        times = rows.time_h.to_numpy()
        assert all((datetime.fromisoformat(t.replace("Z", "+00:00"))-start).total_seconds()==h*3600
                   for h,t in zip(times,rows.collected_utc))
        assert r.ka > log(2)/r.half_life and 0 < r.f <= 1
        # Absorbable gut, central drug, cumulative eliminated mass and integrated concentration.
        def rhs(t, y):
            transfer = r.ka*y[0]
            elimination = r.cl*y[1]/r.volume
            return [-transfer, transfer-elimination, elimination, 1000*y[1]/r.volume]
        solution = solve_ivp(rhs, [0, 480], [r.mg*r.f,0,0,0], method="DOP853",
                             rtol=1e-10, atol=1e-12, t_eval=[*times, 480])
        assert solution.success
        assert np.max(abs(solution.y[:3].sum(axis=0)-r.mg*r.f)) < 1e-9
        assert abs(solution.y[-1,-1]-r.auc_inf) < 1e-6
        mean = 1000*solution.y[1,1:-1]/r.volume
        measured = rows.ng_ml.to_numpy()[1:]
        assert measured.min() >= .1
        errors.extend(np.log(measured/mean))
        ratios.append(solution.y[-1,-2]/r.auc_inf)
        if figure:
            ax = axes.flat[i//2]
            color = "#A5461B" if r.observed == "FED" else "#176179"
            ax.semilogy(times[1:], measured, ".-", ms=3, lw=1, color=color)
            ax.set_title(f"{r.subject}   {r.sequence}", fontsize=8)
            ax.grid(alpha=.18)
            ax.tick_params(labelsize=8)
    if figure:
        fig.suptitle("113   |   Meal cohort     •     fed in orange, fasted in blue", fontsize=13)
        fig.supxlabel("Recorded time after dose (h)", fontsize=10)
        fig.supylabel("Measured concentration (ng/mL, log scale)", fontsize=10)
        fig.tight_layout(rect=(.016,.018,1,.991))
        fig.savefig(figure, dpi=100)
    assert abs(np.mean(errors))<.01 and .035<np.std(errors)<.055
    limits = dict(half_life=(5,9), f0=(.34,.60), ka0=(1,2.4), f=(.25,.95), ka=(.35,3))
    return dict(people=24, periods=len(frame), observations=len(samples),
                boundary_periods={k:int(frame[k].isin(bounds).sum()) for k,bounds in limits.items()},
                mean_log_error=np.mean(errors), sd_log_error=np.std(errors),
                min_analytic_fraction_48h=min(ratios), max_analytic_fraction_48h=max(ratios),
                median_analytic_auc_by_condition=frame.groupby("assigned").auc_inf.median().to_dict())


if __name__ == "__main__":
    print(json.dumps(check(sys.argv[1] if len(sys.argv)>1 else None), indent=2))
