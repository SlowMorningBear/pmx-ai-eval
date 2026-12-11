"""Public source edits for evaluator-only pharmacometric transfers."""

import csv
from datetime import datetime, timedelta
from decimal import Decimal
from math import exp, log
from pathlib import Path
from statistics import mean

from synthetic_factory import interaction_dossier


def _write_rows(public, name, rows):
    with (public / f"{name}.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _bridge_revoked(public):
    rows = interaction_dossier._read_csv(public, "assay_qualifications")
    qualification, = (row for row in rows if row["qualification_id"] == "L-A11")
    qualification["signature"] = "DRAFT"
    _write_rows(public, "assay_qualifications", rows)


def _bridge_uncertainty(public):
    qualifications = {
        row["qualification_id"]: row
        for row in interaction_dossier._read_csv(public, "assay_qualifications")
    }
    rows = interaction_dossier._read_csv(public, "bridge_results")
    factors = interaction_dossier._CONCENTRATION_NG_ML
    qualified = []
    for row in rows:
        if row["stratum"] == "G1" and interaction_dossier._bridge_usable(row, qualifications):
            reference = float(row["reference_value"]) * factors[row["reference_unit"]]
            alternative = float(row["alternative_value"]) * factors[row["alternative_unit"]]
            qualified.append((row, log(alternative / reference)))

    log_mean = mean(log_ratio for _, log_ratio in qualified)
    for row, log_ratio in qualified:
        adjusted = float(row["alternative_value"]) * exp(3 * (log_ratio - log_mean))
        row["alternative_value"] = f"{adjusted:.14g}"
    _write_rows(public, "bridge_results", rows)


def _incomplete_crossover(public):
    g2_participants = {
        row["participant_id"]: row
        for row in interaction_dossier._read_csv(public, "participants")
        if row["stratum"] == "G2"
    }
    affected = set(sorted(g2_participants)[:4])
    rows = interaction_dossier._read_csv(public, "samples")
    for row in rows:
        participant_id = row["participant_id"]
        if participant_id in affected and row["result_kind"] == "QUANTIFIED":
            condition = interaction_dossier._condition(g2_participants[participant_id], int(row["period"]))
            if condition == "INTERACTION":
                row["result_kind"] = "QC_FAIL"
    _write_rows(public, "samples", rows)


def _infusion_confirmed(public):
    rows = interaction_dossier._read_csv(public, "proposed_infusions")
    infusion, = (row for row in rows if (row["regimen"], row["status"]) == ("N64", "UNCONFIRMED"))
    infusion.update(status="GIVEN", end_h="11.6", amount="98", amount_unit="mg")
    for row in rows:
        if row["regimen"] == "N41" and row["amount_unit"] == "ug":
            row.update(amount=format(Decimal(row["amount"]) / 1000, "f"), amount_unit="mg")
    _write_rows(public, "proposed_infusions", rows)


def _driver_reconciled(public):
    rows = interaction_dossier._read_csv(public, "driver_intervals")
    segments = {row["segment_id"]: row for row in rows}
    segments["I767"]["driver_status"] = "QUALIFIED"
    segments["I788"]["concentration"] = "9.0"
    shortened = segments["I726"]
    shortened["end_utc"] = (datetime.fromisoformat(shortened["end_utc"]) - timedelta(minutes=1)).isoformat()
    _write_rows(public, "driver_intervals", rows)


_TRANSFER_EDITS = {
    "bridge_revoked": ("RX_715", _bridge_revoked),
    "bridge_uncertainty": ("RX_715", _bridge_uncertainty),
    "incomplete_crossover": ("RX_715", _incomplete_crossover),
    "infusion_confirmed": ("IV_308", _infusion_confirmed),
    "driver_reconciled": ("PD_214", _driver_reconciled),
}
TRANSFERS = {name: case_id for name, (case_id, _) in _TRANSFER_EDITS.items()}


def apply_transfer(name: str, public: Path) -> None:
    """Apply a named source edit to an isolated copy of its public case."""
    _, edit = _TRANSFER_EDITS[name]
    edit(public)
