"""First draw of the separately scoped oral turnover experiment."""
import csv
from hashlib import sha256
from math import exp
from pathlib import Path

import numpy as np
from scipy.linalg import expm

REVIEW054 = Path(__file__).resolve().parents[1]/"docs/coverage/reviews/054"


def draw_054(root):
    rng = np.random.default_rng(int.from_bytes(sha256(b"rp054_v1/draw1").digest()[:8], "big"))
    public = Path(root)/"data/repeat_pk"
    private = Path(root)/"grader/validation"
    for base in (public, private):
        base.mkdir(exist_ok=True, parents=True)
    with (REVIEW054/"enrollment.csv").open() as f:
        people = list(csv.DictReader(f))
    administrations, samples, corrections, hidden = [], [], [], []

    def correct(row, key, wrong, reason, revision=1):
        corrections.append(dict(subject=row["subject"], record=row["record"], field=key,
                                value=row[key], date=f"2026-02-{10+revision}", reason=reason,
                                authorized="Y"))
        row[key] = wrong

    for i, person in enumerate(people, 1):
        subject = person["subject"]
        weight = round(np.clip(rng.normal(74, 14), 45, 120), 2)
        crcl = round(np.clip(rng.normal(86, 23), 40, 135), 2)
        person.update(weight_kg=weight, crcl_ml_min=crcl)
        v = 75*weight/70
        cl = 8.5*(weight/70)**.75*(crcl/90)**.25*exp(rng.normal(0, .32))
        state = np.zeros(2)
        drive = 0.
        for day in range(1, 15):
            origin = 24*(day-1)
            given = round(rng.uniform(.01, .49), 4)
            amount = 65 if day >= 8 and person["schedule"] == "reduction" else 100
            if day in (10, 11) and person["schedule"] == "hold":
                amount = 0
            report = day in (6, 13) and rng.random() < .36
            event = dict(subject=subject, record=f"{subject}-D{day:02}", day=day, prescribed_mg=100,
                         amount_mg=amount, clock_h=round(origin+given, 4),
                         status="HOLD" if not amount else "REPORTED" if report else "OBSERVED")
            if day == 8 and i % 7 == 0:
                if i % 14 == 0:
                    correct(event, "amount_mg", 80, "final_pharmacy_check", 2)
                correct(event, "amount_mg", 50, "dose_transcription")
            if day == 1 and i % 9 == 0:
                correct(event, "clock_h", origin+1.5, "clock_transfer")
            administrations.append(event)
            k = cl*exp(.45*drive)/v
            matrix = np.array([[-1.2, 0.], [1.2, -k]])
            state = expm(matrix*given) @ state
            actual = 0 if report and rng.random() < .2 else amount
            state[0] += actual
            if day in (1, 7, 14):
                rich = person["intensity"] == "rich"
                grid = [.5, 2, 6, 12, 22] if rich else [2, 22]
                if not rich and day == 7:
                    grid = [2 if person["day7"] == "early" else 22]
                for j, nominal in enumerate(grid):
                    elapsed = (nominal*rng.uniform(.965, 1.035) if rich else
                               rng.uniform(1, 4) if nominal == 2 else rng.uniform(16, 22))
                    elapsed = round(elapsed, 4)
                    y = (expm(matrix*elapsed) @ state)[1]*1000/v*exp(rng.normal(0, .24))
                    # Retain isolated assay excursions, including late upward excursions.
                    if day == 7 and j == len(grid)-1 and i % 23 == 0:
                        y *= 6
                    reject = day == 7 and j == 0 and i % 19 == 0
                    limit = 15 if i % 5 == 0 else 20
                    sample = dict(subject=subject, record=f"{subject}-S{day:02}-{j+1}", day=day,
                                  nominal_h=nominal, clock_h=round(origin+given+elapsed, 4),
                                  lloq=limit, disposition="RETAIN")
                    if day == 14 and i % 11 == 0 and j == 0:
                        correct(sample, "clock_h", origin+9, "collection_log")
                    if reject:
                        sample["disposition"] = "REJECT"
                        correct(sample, "disposition", "RETAIN", "identity_failure")
                    value = dict(blq=int(y < limit), ng_ml="" if y < limit else round(y, 7))
                    if person["partition"] == "validation":
                        hidden.append(dict(subject=subject, record=sample["record"], **value))
                        value = dict(blq="", ng_ml="")
                    samples.append(dict(**sample, **value))
            state = expm(matrix*(24-given)) @ state
            drive = exp(-.25)*drive+(1-exp(-.25))*actual/100

    for file, rows in ((public/"participants.csv", people), (public/"administrations.csv", administrations),
                       (public/"samples.csv", samples), (public/"corrections.csv", corrections),
                       (private/"assays.csv", hidden)):
        rng.shuffle(rows)
        with file.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
