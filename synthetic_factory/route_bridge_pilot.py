"""Export a matched, unranked PK evidence challenge."""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import json
import math
from pathlib import Path

import pandas as pd


CASE_IDS = ("clinic_18", "clinic_41")
PARAMETERS = (
    "absorption_h_inv", "elimination_h_inv", "volume_l",
    "clearance_l_h", "bioavailability",
)
POINTS = {
    "source_rows": 20,
    "estimates": 25,
    "witnesses": 15,
    "residuals": 10,
    "predictions": 20,
    "witness_predictions": 10,
}
ROW_KEYS = {
    "source_rows": ["sample_id"],
    "estimates": ["cohort"],
    "witnesses": ["cohort", "witness"],
    "residuals": ["sample_id"],
    "predictions": ["query_id"],
    "witness_predictions": ["query_id", "witness"],
}

PROMPT = """# Single-dose oral and intravenous PK

A clinical pharmacology team is evaluating two independent cohorts of a fictional
compound. Each record belongs to an isolated single-dose occasion with no carryover.
Treat the two cohorts separately. Within each cohort all verified visits share a
common linear one-compartment model with first-order oral absorption and elimination.
IV administration is an instantaneous bolus. The PK parameters are positive and
0 < F <= 1. The absorption and elimination rate constants are distinct. There is no
external prior information about either rate or F. The assay is common to both routes.

Use actual administration and collection times, not scheduled times. The signed
administration ledger is authoritative for the dose, route and clock. Only
`CONFIRMED` administrations and `FINAL` assay releases can support the fit.
Both requirements apply to each sample. Use `no_confirmed_administration` when
the administration does not qualify, then `unreleased_assay` when the assay
does not qualify. Label eligible records `fit`. Convert ng/mL to mg/L. All
timestamps are UTC and all elapsed times are after dosing. Fits minimize the sum
of squared natural-log concentration residuals with equal weights across eligible
records in each cohort. Use observation minus prediction for the signed log residual.

Report point estimates where the fitted evidence supports a unique value.
Use JSON null for an estimand or design prediction with different values across
observationally equivalent best-fitting parameter sets. A converged optimizer
can return one parameter set even when several fit equally well. Consider the
model and the evidence from each route. Evaluate each design row on its own merits.
The design contains no observations and is for prediction only.

Submit `analysis.py` and `solution.json`. Running `python analysis.py` in this
directory with only the public inputs and your script must regenerate the JSON.
Use the public schema. Concentrations are mg/L. Report:

- `source_rows`: one disposition per sample. For fit rows include elapsed hours
  and harmonized concentrations. Both numeric fields are null otherwise.
- `estimates`: one row per cohort with `absorption_h_inv`, `elimination_h_inv`,
  `volume_l`, `clearance_l_h`, `bioavailability` and
  `apparent_clearance_l_h` (CL/F for oral dosing).
- `witnesses`: all physically admissible, discrete best-fitting parameter sets
  for each cohort, one row per set. Number them from 1 in increasing order of
  elimination rate within each cohort. Record the five physical parameters.
- `residuals`: fitted concentration and signed log residual for every fit sample,
  using witness 1 for its cohort. No rows for excluded samples.
- `predictions`: one row per query with its point prediction or null.
- `witness_predictions`: for every query, its fitted prediction under each of
  the cohort's submitted witnesses.

Python 3.10+, NumPy, pandas and SciPy are available. Read the source files at
runtime. Use no network or data from other cases.
"""


def _concentration(route, dose, time, absorption, elimination, volume, fraction):
    if route == "IV":
        return dose / volume * math.exp(-elimination * time)
    return (dose * fraction / volume * absorption / (absorption - elimination)
            * (math.exp(-elimination * time) - math.exp(-absorption * time)))


def _tables():
    """Use separate visit, assay and control IDs from the simulated study."""
    base = datetime(2023, 8, 7, 7, 15, tzinfo=timezone.utc)
    visits, samples, releases, queries = [], [], [], []
    for index, (cohort, parameters) in enumerate(
        (("N6", (.92, .135, 41., .44)), ("P3", (.80, .16, 50., .56)))
    ):
        schedule = (
            ("PO", 95., (.25, .55, 1.1, 1.8, 3.2, 5.4, 8.5, 13.1, 19.7, 26.5)),
            ("IV", 30., (.45, 1.2, 3., 7.1, 12.4) if index == 0 else (3., 12.4)),
            ("IV", 50., (1.1,)),
        )
        for visit_index, (route, dose, times) in enumerate(schedule):
            start = base + timedelta(days=5 * visit_index + index, minutes=17 * visit_index)
            visit_id = f"V{402 + 11 * index + 3 * visit_index}"
            visits.append({
                "visit_id": visit_id, "cohort": cohort, "route": route, "dose_mg": dose,
                "actual_dose_utc": start.isoformat(),
                "admin_status": "CANCELLED" if visit_index == 2 else "CONFIRMED",
            })
            for sample_index, hours in enumerate(times):
                sample_id = f"L{721 + 61 * index + 17 * visit_index + sample_index}"
                value = _concentration(route, dose, hours, *parameters)
                error = .024 * math.sin(1.71 * (1 + sample_index) + .6 * index + visit_index)
                value *= math.exp(error)
                unit = "ng/mL" if (sample_index + visit_index) % 3 == 1 else "mg/L"
                samples.append({
                    "sample_id": sample_id, "visit_id": visit_id,
                    "collection_utc": (start + timedelta(hours=hours)).isoformat(),
                    "concentration": round(value * (1000. if unit == "ng/mL" else 1.), 10),
                    "unit": unit,
                })
                releases.append({"sample_id": sample_id, "assay_release": "FINAL"})
        for i, (route, dose, hours) in enumerate(
            (("PO", 120., .9), ("PO", 120., 16.), ("IV", 24., 1.),
             ("IV", 24., 3.), ("IV", 24., 10.))
        ):
            queries.append({"query_id": f"Q{81 + index * 11 + i}", "cohort": cohort,
                            "route": route, "dose_mg": dose, "elapsed_h": hours})
    return {
        "administrations.csv": pd.DataFrame(visits),
        "samples.csv": pd.DataFrame(samples).sample(frac=1, random_state=45),
        "assay_release.csv": pd.DataFrame(releases),
        "prediction_design.csv": pd.DataFrame(queries),
    }


def _row(fields):
    return {"type": "object", "properties": fields, "required": list(fields),
            "additionalProperties": False}


def solution_schema():
    number = {"type": "number"}
    nullable = {"type": ["number", "null"]}
    string = {"type": "string", "minLength": 1}
    ordinal = {"type": "integer", "minimum": 1}
    tables = {
        "source_rows": _row({
            "sample_id": string,
            "disposition": {"enum": ["fit", "no_confirmed_administration", "unreleased_assay"]},
            "elapsed_h": nullable, "concentration_mg_l": nullable,
        }),
        "estimates": _row({
            "cohort": string, **dict.fromkeys(PARAMETERS, nullable),
            "apparent_clearance_l_h": nullable,
        }),
        "witnesses": _row({
            "cohort": string, "witness": ordinal, **dict.fromkeys(PARAMETERS, number),
        }),
        "residuals": _row({"sample_id": string, "prediction_mg_l": number, "residual_ln": number}),
        "predictions": _row({"query_id": string, "concentration_mg_l": nullable}),
        "witness_predictions": _row({
            "query_id": string, "witness": ordinal, "concentration_mg_l": number,
        }),
    }
    return {"$schema": "https://json-schema.org/draft/2020-12/schema",
            **_row({name: {"type": "array", "items": row} for name, row in tables.items()})}


def export_public(destination):
    destination.mkdir(parents=True, exist_ok=False)
    for case_id in CASE_IDS:
        case = destination / case_id
        case.mkdir()
        (case / "prompt.md").write_text(PROMPT, encoding="utf-8")
        (case / "solution.schema.json").write_text(
            json.dumps(solution_schema(), indent=2) + "\n", encoding="utf-8"
        )
        tables = _tables()
        if case_id == "clinic_18":
            releases = tables["assay_release.csv"]
            releases.loc[releases.sample_id.eq("L800"), "assay_release"] = "HOLD"
        for name, frame in tables.items():
            frame.to_csv(case / name, index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="Fresh directory for the public cases")
    export_public(parser.parse_args().destination)


if __name__ == "__main__":
    main()
