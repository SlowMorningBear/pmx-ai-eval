"""Independent diagnostic panels for 174. No historical records enter the simulations."""

import csv
from pathlib import Path
import shutil

import numpy as np


def write_diagnostic(task):
    folder = Path(task) / "data/diagnostic"
    folder.mkdir(exist_ok=True, parents=True)
    docs = Path(task) / "docs"
    docs.mkdir(exist_ok=True)
    shutil.copyfile(Path(__file__).resolve().parents[1]/"docs/coverage/reviews/174/plan.md",
                    docs / "diagnostic_plan.md")
    rng = np.random.default_rng(17402)
    rows = []
    for panel in ("A", "B", "C"):
        holdout = set(rng.choice(160, 40, replace=False))
        for i in range(160):
            subject = f"{panel}{i+1:03}"
            part = "validation" if i in holdout else "calibration"
            dose = 65 if rng.random() < .23 else 100
            scale = 1000 / 74 * np.exp(rng.normal(0, .32))
            for hour in (.5, 2, 6, 12, 24, 36):
                if panel == "C" and hour >= 12:
                    continue
                t = round(hour*rng.uniform(.95, 1.05), 5)
                pred = dose*scale*1.2/1.08*(np.exp(-.12*t)-np.exp(-1.2*t))
                sd = (.40 if hour >= 12 else .12) if panel == "B" else .21
                limit = 25 if hour == 36 else .01
                for rep in range(1, 3 if hour in (2, 12) else 2):
                    y = pred*np.exp(rng.normal(0, sd))
                    if y < limit and hour != 36:
                        raise ValueError("Unexpected censoring support")
                    rows.append(dict(panel=panel, subject=subject, partition=part, assigned_mg=100,
                                     actual_mg=dose, sample_id=f"{subject}-{hour}-{rep}", nominal_h=hour,
                                     actual_h=t, replicate=rep, lloq=limit, blq=int(y < limit),
                                     concentration="" if y < limit else round(y, 7)))
    rng.shuffle(rows)
    with (folder / "samples.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
