"""First draw for the separate IV and SC assay comparison."""
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm

REVIEW151 = Path(__file__).resolve().parents[1]/"docs/coverage/reviews/151"


def draw151(root):
    folder = Path(root)/"data/route151"
    folder.mkdir(exist_ok=True, parents=True)
    rng = np.random.default_rng(int.from_bytes(sha256(b"route151_v1/draw1").digest()[:8], "big"))
    subjects, doses, pk, changes, ada, pairs = [], [], [], [], [], []
    labels = rng.permutation(np.arange(1, 133))
    for i, index in enumerate(labels):
        sid = f"B{index:03}"
        iv = i < 66
        route = "IV" if iv else "SC"
        n = i % 66
        cohort = "RANDOMIZED" if n < 60 else "EXPLORATORY"
        subjects.append(dict(subject=sid, cohort=cohort, route=route, planned_mg=200))
        mg = 130 if n in (4, 31, 63) else 200
        pause = 1.5 if iv and n in (2, 4, 19, 32, 53, 61) else 0.
        second = 0 if n in (14, 28, 62) else 200
        clock2 = round(504+rng.normal(0, 6), 4)
        for cycle, clock, amount in [(1, 0., mg), (2, clock2, second)]:
            delay = pause if cycle == 1 else 0.
            doses.append(dict(subject=sid, cycle=cycle, route=route, start_h=clock,
                              end_h=clock+(1+delay if iv and amount else 0), interruption_h=delay,
                              amount_mg=amount, status="GIVEN" if amount else "HELD"))

        vc, vp, cl, q = np.array([3.3, 2.9, .010, .018])*np.exp(rng.normal(0, [.25, .3, .38, .26]))
        ka = .033*np.exp(rng.normal(0, .58))
        lag = float(rng.uniform(98, 130) if n in (7, 25) else rng.gamma(1.2, 3.))
        fraction = min(.95, .63*rng.lognormal(0, .20))
        system = np.array([[-ka, 0., 0.], [ka, -(cl+q)/vc, q/vp], [0., q/vc, -q/vp]])
        if iv:
            # Unit over two half-hour infusion segments, separated by any interruption.
            source = np.array([0., mg, 0.])
            half = np.linalg.solve(system, (expm(system*.5)-np.eye(3)) @ source)
            initial = expm(system*(.5+pause))@half+half
            start = 1+pause
            grid = [0, 1, 4, 24, 72, 168, 240, 336, 384]
        else:
            initial, start = np.array([mg*fraction, 0., 0.]), lag
            grid = [0, 6, 24, 48, 72, 96, 120, 144, 168, 240, 288, 336, 384]
        if n in (9, 22, 33, 64):
            grid = grid[:-2]
        if n in (8, 29, 56):
            grid.insert(4, grid[3])
        clocks = {}
        for j, nominal in enumerate(grid+([504] if n != 12 else [])):
            predose = nominal == 504
            if nominal in clocks:
                time = clocks[nominal]
            elif predose:
                time = round(clock2-(18 if n == 47 else rng.uniform(.1, 7)), 4)
            elif iv and nominal == 1:
                time = start
            else:
                time = round(nominal*rng.uniform(.964, 1.036), 4)
            clocks[nominal] = time
            level = 0 if time < start else (expm(system*(time-start))@initial)[1]/vc
            value = level*rng.lognormal(0, .15 if iv else .18)/(1. if iv else .82)
            if n in (6, 21, 42) and nominal == 240:
                value *= 3.
            if n == 16 and nominal == 168:
                value *= 4.
            scale = 1000 if rng.random() < .2 else 1
            record = f"{sid}-P{j+1:02}"
            row = dict(subject=sid, record=record, pipeline=route, cycle=2 if predose else 1,
                       nominal_h=nominal, clock_h=time, unit="ng/mL" if scale == 1000 else "ug/mL",
                       blq=int(value < .05), concentration="" if value < .05 else round(value*scale, 7),
                       disposition="RETAIN")
            if n == 16 and nominal == 168:
                changes.append(dict(subject=sid, record=record, date="2026-06-14", authorized="Y",
                                    field="disposition", value="REJECT", reason="identity_failure"))
            if n % 9 == 0 and nominal == 240:
                row["clock_h"] = 24.
                for day, status, corrected in [(7, "Y", 220), (8, "Y", time), (9, "N", 250)]:
                    changes.append(dict(subject=sid, record=record, date=f"2026-06-{day:02}",
                                        authorized=status, field="clock_h", value=corrected, reason="clock_review"))
            pk.append(row)
        positive = n in (1, 23, 54, 61)
        onset = rng.choice([1, 2, 3]) if rng.random() < .12 else 4
        for k, (visit, target) in enumerate(zip(["BASE", "W3", "W6", "W12"], [-12, 504, 1008, 2016])):
            hour = round(target+rng.uniform(-6, 6), 3)
            if k and n % 17 == k:
                hour += 110
            missing = (not k and n in (11, 35)) or (k and (rng.random() < .065 or (n == 18 and k > 1)))
            result = "POS" if positive or k >= onset else "NEG"
            ada.append(dict(subject=sid, record=f"{sid}-{visit}", visit=visit,
                            clock_h="" if missing else hour, result="MISSING" if missing else result,
                            drug_interference=int(not missing and k > 0 and rng.random() < .085)))
    for level, center in [("LOW", .35), ("MID", 12), ("HIGH", 85)]:
        for j in range(12):
            true = center*rng.uniform(.8, 1.2)
            ratio = 1.34 if j == 3 else rng.lognormal(0, .055)
            pairs.append(dict(panel="CV7", pair=f"{level}-{j+1}", level=level,
                              iv=round(true, 6), sc=round(true*ratio/.82, 6)))
    for name, rows in (("participants", subjects), ("administrations", doses), ("corrections", changes),
                       ("pk", pk), ("ada", ada), ("bridge", pairs),
                       ("qualification", [dict(panel="CV7", status="RELEASED", factor=.82)])):
        rng.shuffle(rows)
        with (folder/(name+".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
