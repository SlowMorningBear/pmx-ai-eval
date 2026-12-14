"""Generate the single locked synthetic cohort outside the catalog."""
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
from math import exp, log
from pathlib import Path
import sys

import numpy as np

HOURS = [0, .25, .5, .75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 40, 48]


def draw(out):
    out.mkdir(parents=True, exist_ok=False)
    allocation, subject, occasion, error = (np.random.Generator(np.random.PCG64(i))
                                           for i in range(1134101, 1134105))
    ledgers = {name: [] for name in ("assignment", "dose", "meal", "samples", "latent")}
    for i, seq in enumerate(allocation.permutation(["FC"]*12+["CF"]*12), 1):
        sub = f"MEAL{i:03d}"
        a, b, c, d = subject.standard_normal(4)
        vol = 50*exp(.18*a)
        half = min(9, max(5, 7*exp(.12*b)))
        k = log(2)/half
        f0 = min(.60, max(.34, .48*exp(.09*c)))
        ka0 = min(2.4, max(1, 1.5*exp(.18*d)))
        for period, treatment in enumerate(seq, 1):
            fed = treatment == "F"
            state = "FED" if fed else "FASTED"
            start = datetime(2026, 1, 5, 8, tzinfo=timezone.utc)+timedelta(days=7*(period-1))

            def stamp(minutes):
                return (start + timedelta(minutes=minutes)).strftime("%Y-%m-%dT%H:%M:%SZ")

            token = f"{sub}-{period}"
            key = dict(subject=sub, period=period, dose_id="D-"+token, version=1)
            ledgers["assignment"].append(dict(**key, assignment_id="A-"+token, sequence=seq, assigned=state))
            ledgers["dose"].append(dict(**key, dose_utc=stamp(0), mg=100, formulation="IR-A", route="ORAL"))
            ledgers["meal"].append(dict(**key, meal_id="M-"+token, fast_start_utc=stamp(-720),
                observed=state, meal_type="HF950" if fed else "NONE", start_utc=stamp(-30) if fed else "",
                end_utc=stamp(-8) if fed else "", fraction=1 if fed else "", dose_water_ml=240,
                restricted_water_ok=1, next_food_utc=stamp(270)))
            e, g = occasion.standard_normal(2)
            f = min(.95, max(.25, f0*exp(.06*e)*(1.15 if fed else 1)))
            ka = min(3, max(.35, ka0*exp(.08*g)*(.5 if fed else 1)))
            ledgers["latent"].append(dict(**key, volume=vol, half_life=half, f0=f0, ka0=ka0,
                                         f=f, ka=ka, cl=vol*k, auc_inf=1e5*f/(vol*k)))
            for j, h in enumerate(HOURS):
                mean = 1e5*f*ka*(exp(-k*h)-exp(-ka*h))/(vol*(ka-k))
                value = round(mean*exp(.045*error.standard_normal()), 4) if h else 0
                status = "PREDOSE_ZERO" if not h else "BLQ" if value < .1 else "QUANTIFIED"
                ledgers["samples"].append(dict(**key, specimen=f"S-{token}-{j:02d}", nominal_h=h,
                    time_h=h, collected_utc=stamp(60*h), status=status, ng_ml="" if status=="BLQ" else value,
                    lloq_ng_ml=.1))

    for name, rows in ledgers.items():
        with (out/(name+".csv")).open("w", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    (out/"adjudication.csv").write_text("event_id,version,specimen,decision,reason,effective_utc\n")
    hashes = [f"{sha256(path.read_bytes()).hexdigest()}  {path.name}" for path in sorted(out.glob("*.csv"))]
    (out/"SHA256SUMS").write_text("\n".join(hashes)+"\n")


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
