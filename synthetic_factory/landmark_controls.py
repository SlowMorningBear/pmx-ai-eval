"""Two prespecified source changes for the D3 landmark study."""

import csv
from datetime import date, timedelta
from pathlib import Path


def revise_landmark(workspace, variant):
    folder = Path(workspace)/"data/landmark"
    reduction = variant == "shift_reduction"
    if not reduction and variant != "prior_event":
        raise ValueError(variant)
    table = folder/("administrations.csv" if reduction else "events.csv")
    with table.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if reduction:
        record, = [row for row in rows if row["record_id"] == "C001-21"]
        record["actual_mg"] = next(row["actual_mg"] for row in rows if row["record_id"] == "C001-01")
    else:
        record, = [row for row in rows if row["event_id"] == "E0006"]
        record["onset"] = (date.fromisoformat(record["onset"])-timedelta(days=1)).isoformat()
    with table.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return record["subject"]
