"""Reproducible 42-day synthetic follow-up for d3_tierc_088."""

import csv
from datetime import date, timedelta
import hashlib
import math
from pathlib import Path
import shutil

import numpy as np
from scipy.special import expit


def write_landmark(task):
    task = Path(task)
    folder = task / "data/landmark"
    folder.mkdir(exist_ok=True, parents=True)
    shutil.copyfile(Path(__file__).resolve().parents[1]/"docs/coverage/reviews/088/plan.md",
                    task / "docs/landmark_plan.md")
    seed = int.from_bytes(hashlib.sha256(b"landmark_088_v1").digest()[:8], "big")
    rng = np.random.Generator(np.random.PCG64(seed))
    participants, doses, corrections, events = [], [], [], []
    with (task / "data/administration.csv").open() as stream:
        baseline = {r["USUBJID"]: float(r["PRESCRIBED_DOSE_MG"])
                    for r in csv.DictReader(stream) if r["PERIOD"] == "1"}
    for subject, assigned in sorted(baseline.items()):
        i = int(subject[-4:])
        start = date(2027, 1, 1) + timedelta(days=int(rng.integers(0, 150)))

        def stamp(day):
            return (start + timedelta(days=int(day)-1)).isoformat()

        fixed = i in {1, 3, 4, 6, 7}
        severity = int(np.clip(round(rng.normal(50, 12)), 15, 85))
        z = (severity - 50)/10
        scale = 80*rng.lognormal(.06*z, .42)
        stopped = 42 if fixed or rng.random() > .21 else int(rng.integers(5, 42))
        through = 42 if fixed or rng.random() > .22 else int(rng.integers(8, 42))
        if i == 4:
            through = 28
        if not fixed and i % 53 == 0:
            through = 12
        reduce_day = 21 if i == 1 else 43
        hold_day = 7 if i == 6 else 43
        if not fixed:
            if rng.random() < .34:
                reduce_day = int(rng.integers(4, 37))
            if rng.random() < .26:
                hold_day = int(rng.integers(3, 34))
        residual, total = 0., 0.
        for day in range(1, stopped+1):
            key = f"C{i:03d}-{day:02d}"
            amount = 0 if day == hold_day else assigned*(.6 if day >= reduce_day else 1.)
            if i == 7 and day == 9:
                amount = assigned*.5
            available = residual + amount*scale
            residual = available/16
            auc = round((available-residual)*rng.lognormal(-.5*.12**2, .12), 6)
            if day <= 14:
                total += auc
            if not fixed and i % 23 == 0 and day == 8:
                auc = ""
            raw_amount, raw_auc = amount, auc
            if (i == 7 and day == 9) or (not fixed and i % 11 == 0 and day == 3):
                raw_amount, raw_auc = assigned, round(auc*1.7, 6)
                corrections.extend([[key, 1, "CONFIRMED", assigned, raw_auc],
                                    [key, 2, "CONFIRMED", amount, auc],
                                    [key, 3, "PENDING", 0, 0]])
            doses.append([subject, key, stamp(day), raw_amount, raw_auc])

        x = math.log2(total/56000)
        response = int(rng.random() < expit(-.20+.40*x-.48*z))
        response_day = stamp(42)
        if i == 4 or (not fixed and rng.random() < expit(-2.1+.28*z+.55*(stopped < 42))):
            response, response_day = "", ""
        elif not fixed and i % 39 == 0:
            response_day = stamp(40)
        participants.append([subject, start.isoformat(), severity, stamp(stopped), stamp(through),
                             response_day, response])

        def event(onset, grade, delay):
            events.append([subject, f"E{len(events)+1:04d}", stamp(onset), stamp(onset+delay), grade])

        if rng.random() < .42:
            event(int(rng.integers(1, through+1)), int(rng.integers(1, 3)), 1)
        if i == 3:
            event(15, 3, 5)
        elif i != 4:
            if rng.random() < expit(-2.4+.25*x+.25*z):
                event(int(rng.integers(2, min(14, through)+1)), 3, 6)
            if through >= 15 and rng.random() < expit(-1.1+.33*x+.32*z):
                onset = int(rng.integers(15, through+1))
                event(onset, 3, 3)
                if rng.random() < .24:
                    event(min(through, onset+4), 4, 2)
    for name, header, rows in [
        ("participants", "subject,start_date,severity,treated_through,safety_through,response_date,response", participants),
        ("administrations", "subject,record_id,date,actual_mg,auc", doses),
        ("corrections", "record_id,revision,status,actual_mg,auc", corrections),
        ("events", "subject,event_id,onset,reported,grade", events),
    ]:
        rng.shuffle(rows)
        with (folder / (name+".csv")).open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(header.split(","))
            writer.writerows(rows)
