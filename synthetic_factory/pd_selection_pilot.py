"""Export and score a paired, independently replayable fictional PD challenge."""

from __future__ import annotations

import csv
from datetime import datetime, timedelta, timezone
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


CASE_IDS = ("PD_214", "PD_693")
MODELS = ("direct", "turnover")
FIT_BOUNDS = ((45.0, .05, .10, .06), (145.0, .94, 18.0, 6.0))
MAX_FORECAST_H = 22.0
MAX_FORECAST_CONCENTRATION = 9.0
MIN_VALIDATION_GAIN = .15

STRING = {"type": "string"}
INTEGER = {"type": "integer"}
NUMBER = {"type": "number"}
NULLABLE_NUMBER = {"type": ["number", "null"]}
NULLABLE_STRING = {"type": ["string", "null"]}
BOOLEAN = {"type": "boolean"}

FIELDS = {
    "source_rows": {
        "sample_id": STRING, "occasion_id": STRING, "disposition": STRING,
        "elapsed_h": NULLABLE_NUMBER, "segment_id": NULLABLE_STRING,
        "concentration": NULLABLE_NUMBER, "response": NULLABLE_NUMBER,
    },
    "fits": {
        "model": STRING, "baseline": NUMBER, "imax": NUMBER, "ic50": NUMBER,
        "turnover_h_inv": NULLABLE_NUMBER, "n": INTEGER, "log_sse": NUMBER,
    },
    "diagnostics": {
        "model": STRING, "occasion_id": STRING, "phase": STRING, "n": INTEGER,
        "mean_log_residual": NUMBER, "log_rmse": NUMBER,
    },
    "comparison": {
        "direct_validation_log_rmse": NUMBER, "turnover_validation_log_rmse": NUMBER,
        "relative_turnover_gain": NUMBER, "direct_lag_signature": BOOLEAN,
        "turnover_lag_signature": BOOLEAN, "selected_model": STRING,
    },
    "forecasts": {
        "query_id": STRING, "disposition": STRING, "elapsed_h": NUMBER,
        "predicted_response": NULLABLE_NUMBER,
    },
}

GROUPS = {
    "source_rows": (["sample_id"], 22),
    "fits": (["model"], 20),
    "diagnostics": (["model", "occasion_id", "phase"], 25),
    "comparison": ([], 15),
    "forecasts": (["query_id"], 18),
}

TOLERANCES = {"diagnostics": {"absolute_tolerance": {"mean_log_residual": 3e-5}}}

PROMPT = """# Repeated-pulse biomarker study

A clinical pharmacology team measured a fictional circulating biomarker during
several isolated, repeated-exposure occasions in the same adult study
population. Each occasion starts at its own pre-exposure steady state with a
common baseline response. The driver concentrations were supplied independently
of the biomarker. The team wants to decide whether biomarker turnover is needed
to forecast two proposed regimens.

## Source conventions

- `occasions.csv` defines the prospectively assigned roles `TRAIN`,
  `VALIDATION`, and `FORECAST`. `actual_start_utc` is the signed exposure
  origin for observed occasions and the approved projected origin for
  prospective occasions. An observation is eligible only if its occasion clock
  is `VERIFIED`. A forecast requires a `PROJECTED` occasion clock.
- `driver_intervals.csv` gives the full independently estimated driver in
  arbitrary concentration units. Concentration is constant on each interval
  from `start_utc` inclusive to `end_utc` exclusive. Use only intervals with
  `driver_status` equal to `QUALIFIED`. Missing or unqualified intervals
  supply no exposure information. A sample or query requires uninterrupted
  qualified coverage from occasion time zero through its own time, including
  a qualified interval containing its timestamp. A zero concentration is a
  measured or projected value. The `phase` field defines the protocol's
  baseline, rising, exposed, or recovery label for the interval.
- `biomarker_samples.csv` contains the raw response signal, its actual
  collection timestamp, the assay run ID and the release status. Columns
  beginning with `planned_` in the source files are schedule records.
  The assay must be `FINAL` and the run must have a `PASS` in
  `assay_runs.csv` for its occasion matrix. Divide `raw_signal` by that
  run's `scale_factor` to obtain the response in common units.
- Audit every sample using the first applicable disposition in this order
  `unverified_clock`, `unreleased_sample`, `unqualified_assay`,
  `unverified_driver`, `eligible`. Clock checks refer to occasion
  verification and a nonnegative offset from the signed origin. For eligible
  rows include elapsed hours, the active interval's ID and concentration, and
  the harmonized response. Set those four fields to null on excluded rows.

## Models and frozen analysis

Compare two population-mean models with common parameters across all eligible
training occasions. The instantaneous equilibrium response at concentration C
is T(C) = B [1 - Imax C / (IC50 + C)]. Model `direct` sets the response to
T(C) at the sampling time. Model `turnover` starts at B at time zero and has
dR/dt = k [T(C) - R]. The response is continuous at driver changes for model
`turnover`.

For each model minimize the sum of squared natural-log residuals over eligible
`TRAIN` observations with one equal weight per sample. Use inclusive bounds
B from 45 to 145, Imax from 0.05 to 0.94, IC50 from 0.10 to 18 in driver units,
and k from 0.06 to 6 per hour when applicable. Report k as null for the direct
model.

Keep the training fits frozen when evaluating the prospectively withheld
`VALIDATION` regimen. A signed log residual is ln(observed) minus
ln(predicted). For every occasion with eligible observations and every phase
represented in it, report the count, mean signed log residual and root mean
squared log residual for each model. A model has the prespecified validation
lag signature when its mean residual over all validation `rising` samples
exceeds 0.05 and its mean over all validation `recovery` samples is below
-0.05. Pool all eligible validation observations with equal weights for the
two overall validation RMSEs. Relative turnover gain is one minus turnover
RMSE divided by direct RMSE. Select `turnover` when this gain is at least
0.15, otherwise select `direct`. Keep the selected training fit frozen for
forecasting.

## Prospective queries

For each row in `forecast_queries.csv`, report the requested elapsed hours
from the projected origin. Apply the first applicable disposition
`unsupported_matrix`, `unverified_driver`, `outside_envelope`, `supported`.
A supported forecast requires study matrix `SERUM_A`, a `PROJECTED` clock
and the continuous qualified driver history described above. The qualified
exposure envelope is elapsed time at most 22 hours and concentration never
above 9 units through the query, including the active interval. Use the
selected model and the supplied driver to predict response in common units
where supported. Report null for other queries. No biomarker observations
from prospective occasions are available.

Submit `analysis.py` and `solution.json`. Run `python analysis.py` in the
case directory using the public inputs to regenerate the JSON. Follow
`solution.schema.json`. The output tables are `source_rows`, `fits`,
`diagnostics`, `comparison` (one row), and `forecasts`. Python, NumPy,
pandas, and SciPy are available.
"""

# Driver values occupy half-open intervals whose starts and ends are UTC exports.
PROFILES = {
    "V28": ((0, 1.4, 2.8, 4.7, 6.4, 7.7, 8.6, 10.3, 13.8, 22.8),
            (0, 2.2, 1.1, 0, 6.2, 3.1, .8, 0, 0)),
    "V64": ((0, .8, 2.3, 3.8, 4.9, 5.6, 8.3, 10.7, 14.1, 22.8),
            (0, 7.6, 3.5, .9, 5.6, 2.7, 1, 0, 0)),
    "V73": ((0, 1.2, 2.4, 4.3, 6.3, 8.1, 10, 11.9, 15.3, 22.8),
            (0, 1.4, 0, 4.4, 2, 8.1, 3.6, .5, 0)),
    "V95": ((0, 1.1, 1.85, 2.5, 3.45, 5.3, 6.25, 8.5, 10.7, 14.3, 22.8),
            (0, 8.4, 0, 6.9, .15, 4.9, 1.65, 0, 0, 0)),
    "P14": ((0, .9, 1.8, 4.2, 5.8, 6.5, 7.4, 10, 13.3, 23.5),
            (0, 4.9, 1.85, 0, 8.8, 2.6, 1.0, .15, 0)),
    "P37": ((0, 1.8, 3.1, 5.2, 5.8, 8.1, 9.0, 12, 15.5, 23.5),
            (0, 2.5, 0, 6.8, 2.4, 5.1, 1.4, 0, 0)),
    "P59": ((0, .6, .9, 1.25, 2.95, 4.95, 8.7, 23.5),
            (0, 6.2, 1.2, 0, 5.1, 1.1, 0)),
    "P62": ((0, 1.1, 2.9, 5, 6.4, 23.5), (0, 4.4, 0, 9.7, 0)),
    "P78": ((0, .75, 2.5, 5.25, 8.5, 10.85, 23.5),
            (0, 4.1, 1.2, 6.6, .5, 0)),
}

FORECAST_DESIGNS = {
    "P14": (.5, .98, 1.75, 2.45, 4.65, 5.8, 6.47, 6.97, 7.9, 10.6, 14.5, 20.5, 22.35),
    "P37": (1.8, 2.6, 3.55, 5.29, 6.45, 8.2, 9.2, 11.18, 12.5, 18.4),
    "P59": (.82, .95, 4.75),
    "P62": (4.90, 5.07, 7.10),
    "P78": (1.45, 6.70, 10.1),
}

# Generator state stays evaluator-only. The reference analysis reads only exports.
_SIMULATION = {
    "PD_214": ("turnover", (86.0, .73, 2.5, .73), 36711),
    "PD_693": ("direct", (104.0, .64, 1.85), 89431),
}


def _clock(start, hours):
    return (start + timedelta(hours=hours)).isoformat(timespec="seconds")


def _phase(concentrations, index):
    if not index:
        return "baseline"
    if concentrations[index] > concentrations[index - 1]:
        return "rising"
    if concentrations[index] <= .9:
        return "recovery"
    return "exposed"


def _predict(model, parameters, concentrations, durations):
    baseline, imax, ic50 = parameters[:3]
    target = baseline * (1 - imax * concentrations / (ic50 + concentrations))
    if model == "direct":
        return target[-1, :]
    response = np.full(durations.shape[1], baseline)
    for segment_target, duration in zip(target, durations):
        moved = -np.expm1(-parameters[3] * duration)
        response += (segment_target - response) * moved
    return response


def _simulation_prediction(model, parameters, occasion, time):
    bounds, concentrations = PROFILES[occasion]
    active = np.searchsorted(bounds[1:], time, side="right")
    elapsed = np.minimum(np.diff(bounds)[:active + 1], time - np.array(bounds[:active + 1]))
    return _predict(model, parameters, np.array(concentrations[:active + 1])[:, None],
                    elapsed[:, None])[0]


def _tables(case_id):
    model, parameters, seed = _SIMULATION[case_id]
    rng = np.random.default_rng(seed)
    start = datetime(2025, 10, 17, 8, 16, tzinfo=timezone.utc)
    occasions, driver, samples, queries = [], [], [], []
    lots = [
        {"assay_run_id": "AR18", "matrix": "SERUM_A", "qc": "PASS", "scale_factor": .86},
        {"assay_run_id": "AR37", "matrix": "SERUM_A", "qc": "PASS", "scale_factor": 1.13},
        {"assay_run_id": "AR58", "matrix": "SERUM_A", "qc": "PASS", "scale_factor": 1.04},
        {"assay_run_id": "AR79", "matrix": "SERUM_A", "qc": "FAIL", "scale_factor": .72},
        {"assay_run_id": "AR99", "matrix": "SERUM_B", "qc": "PASS", "scale_factor": .89},
    ]
    for run_index, (occasion, (bounds, concentrations)) in enumerate(PROFILES.items()):
        origin = start + timedelta(days=3 * run_index, minutes=19 * run_index)
        projected = occasion.startswith("P")
        matrix = "SERUM_B" if occasion == "P78" else "SERUM_A"
        role = "FORECAST" if projected else ("VALIDATION" if occasion == "V95" else "TRAIN")
        occasions.append({
            "occasion_id": occasion, "role": role, "matrix": matrix,
            "clock_status": "PROJECTED" if projected else "VERIFIED",
            "planned_start_utc": _clock(origin, -.28 + .13 * (run_index % 3)),
            "actual_start_utc": _clock(origin, 0),
        })
        for index, concentration in enumerate(concentrations):
            status = "UNQUALIFIED" if (occasion, index) in {("P59", 2), ("V73", 8)} else "QUALIFIED"
            driver.append({
                "occasion_id": occasion, "segment_id": f"I{645 + 20 * run_index + index}",
                "start_utc": _clock(origin, bounds[index]), "end_utc": _clock(origin, bounds[index + 1]),
                "concentration": concentration, "phase": _phase(concentrations, index),
                "driver_status": status,
            })
        if projected:
            for index, time in enumerate(FORECAST_DESIGNS[occasion]):
                queries.append({"query_id": f"Q{413 + run_index * 21 + index}",
                                "occasion_id": occasion, "query_utc": _clock(origin, time)})
            continue
        times = [.4]
        for index, (left, right) in enumerate(zip(bounds[1:], bounds[2:])):
            times.extend([left + .07, left + (right - left) * .43])
            if index % 2 == 0:
                times.append(right - .09)
        # Negative-time, unreleased, failed-run, mismatched matrix, and late-driver controls.
        controls = ((-.15, "FINAL", 1), (2.11, "DRAFT", 0), (3.01, "FINAL", 3),
                    (4.51, "FINAL", 4), (22.91, "FINAL", 1))
        planned = [(time, "FINAL", (index + run_index) % 3) for index, time in enumerate(times)] + list(controls)
        for index, (time, release, lot_index) in enumerate(planned):
            actual = round(time * 3600) / 3600
            sample_id = f"B{1850 + 76 * run_index + index}"
            response = _simulation_prediction(model, parameters, occasion, max(0, min(actual, 22.79)))
            error = rng.normal(0, .028 if role == "TRAIN" else .024)
            if release != "FINAL" or lot_index >= 3:
                error += .18
            signal = response * np.exp(error) * lots[lot_index]["scale_factor"]
            samples.append({
                "sample_id": sample_id, "occasion_id": occasion, "sample_status": release,
                "planned_collection_utc": _clock(origin, actual + .16 * ((index % 3) - 1)),
                "actual_collection_utc": _clock(origin, actual),
                "assay_run_id": lots[lot_index]["assay_run_id"], "raw_signal": round(signal, 8),
            })
    # Shuffling prevents file ordering from standing in for actual sample clocks or roles.
    return {
        "occasions.csv": occasions,
        "driver_intervals.csv": [driver[i] for i in rng.permutation(len(driver))],
        "biomarker_samples.csv": [samples[i] for i in rng.permutation(len(samples))],
        "assay_runs.csv": lots,
        "forecast_queries.csv": queries,
    }


def export_case(destination: Path, case_id: str):
    tables = _tables(case_id)
    destination.mkdir(parents=True, exist_ok=False)
    (destination / "prompt.md").write_text(PROMPT, encoding="utf-8")
    for name, rows in tables.items():
        with (destination / name).open("w", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def _read(public, name):
    with (public / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def _timestamp(value):
    return datetime.fromisoformat(value)


def _hours(start, stop):
    return (stop - start).total_seconds() / 3600


def _history(profile, origin, timestamp):
    if timestamp < origin:
        return []
    entries = []
    cursor = origin
    for interval in profile:
        start = _timestamp(interval["start_utc"])
        end = _timestamp(interval["end_utc"])
        if start != cursor or end <= start or interval["driver_status"] != "QUALIFIED":
            break
        duration = _hours(start, min(timestamp, end))
        entries.append((interval, duration))
        if timestamp < end:
            return entries
        cursor = end
    return []


def _design(histories):
    segment_count = max(map(len, histories))
    concentrations = np.zeros((segment_count, len(histories)))
    durations = np.zeros_like(concentrations)
    for column, history in enumerate(histories):
        for row, (interval, duration) in enumerate(history):
            concentrations[row, column] = float(interval["concentration"])
            durations[row, column] = duration
        concentrations[len(history):, column] = concentrations[len(history) - 1, column]
    return concentrations, durations


def _fit(model, design, log_observed):
    lower, upper = FIT_BOUNDS
    count = 3 if model == "direct" else 4

    def residuals(parameters):
        return log_observed - np.log(_predict(model, parameters, *design))

    candidates = []
    rates = (1.0,) if model == "direct" else (.15, .85, 4.0)
    for ic50, rate in product((.5, 2.0, 9.0), rates):
        candidates.append(least_squares(
            residuals, (95.0, .6, ic50, rate)[:count],
            bounds=(lower[:count], upper[:count]), x_scale="jac",
            ftol=1e-12, xtol=1e-12, gtol=1e-12,
        ))
    return min(candidates, key=lambda fit: fit.cost)


def _sample_evidence(sample, occasion, assay, profile):
    origin = _timestamp(occasion["actual_start_utc"])
    timestamp = _timestamp(sample["actual_collection_utc"])
    history = []
    row = {
        "sample_id": sample["sample_id"], "occasion_id": sample["occasion_id"],
        "elapsed_h": None, "segment_id": None, "concentration": None, "response": None,
    }
    if occasion["clock_status"] != "VERIFIED" or timestamp < origin:
        row["disposition"] = "unverified_clock"
    elif sample["sample_status"] != "FINAL":
        row["disposition"] = "unreleased_sample"
    elif assay["qc"] != "PASS" or assay["matrix"] != occasion["matrix"]:
        row["disposition"] = "unqualified_assay"
    else:
        history = _history(profile, origin, timestamp)
        if history:
            interval = history[-1][0]
            row.update(
                disposition="eligible", elapsed_h=_hours(origin, timestamp),
                segment_id=interval["segment_id"], concentration=float(interval["concentration"]),
                response=float(sample["raw_signal"]) / float(assay["scale_factor"]),
            )
        else:
            row["disposition"] = "unverified_driver"
    return row, history


def _forecast_evidence(query, occasion, profile):
    origin = _timestamp(occasion["actual_start_utc"])
    timestamp = _timestamp(query["query_utc"])
    history = _history(profile, origin, timestamp)
    elapsed = _hours(origin, timestamp)
    row = {"query_id": query["query_id"], "elapsed_h": elapsed, "predicted_response": None}
    if occasion["matrix"] != "SERUM_A":
        row["disposition"] = "unsupported_matrix"
    elif occasion["clock_status"] != "PROJECTED" or not history:
        row["disposition"] = "unverified_driver"
    elif elapsed > MAX_FORECAST_H or max(float(part["concentration"]) for part, _ in history) > MAX_FORECAST_CONCENTRATION:
        row["disposition"] = "outside_envelope"
    else:
        row["disposition"] = "supported"
    return row, history


def _profiles(intervals):
    grouped = {}
    for interval in intervals:
        grouped.setdefault(interval["occasion_id"], []).append(interval)
    for profile in grouped.values():
        profile.sort(key=lambda row: _timestamp(row["start_utc"]))
    return grouped


def _rmse(residuals):
    return float(np.sqrt(np.mean(residuals ** 2)))


def reference(public: Path) -> dict:
    """Reconstruct eligibility, fits, diagnostics, and predictions from public evidence."""
    occasions = {row["occasion_id"]: row for row in _read(public, "occasions.csv")}
    assays = {row["assay_run_id"]: row for row in _read(public, "assay_runs.csv")}
    profiles = _profiles(_read(public, "driver_intervals.csv"))
    samples = sorted(_read(public, "biomarker_samples.csv"), key=lambda row: row["sample_id"])

    source_rows = []
    observations, histories, phases, roles, observed_occasions = [], [], [], [], []
    for sample in samples:
        occasion_id = sample["occasion_id"]
        row, history = _sample_evidence(
            sample, occasions[occasion_id], assays[sample["assay_run_id"]], profiles[occasion_id],
        )
        source_rows.append(row)
        if history:
            observations.append(row["response"])
            histories.append(history)
            phases.append(history[-1][0]["phase"])
            roles.append(occasions[occasion_id]["role"])
            observed_occasions.append(occasion_id)

    log_observed = np.log(observations)
    phases, roles, observed_occasions = map(np.array, (phases, roles, observed_occasions))
    training = roles == "TRAIN"
    validation = roles == "VALIDATION"
    design = _design(histories)
    training_design = tuple(item[:, training] for item in design)

    fits, diagnostics, fitted, comparison = [], [], {}, {}
    for model in MODELS:
        fit = _fit(model, training_design, log_observed[training])
        fitted[model] = fit.x
        fits.append({
            "model": model, "baseline": float(fit.x[0]), "imax": float(fit.x[1]),
            "ic50": float(fit.x[2]), "turnover_h_inv": float(fit.x[3]) if model == "turnover" else None,
            "n": int(training.sum()), "log_sse": float(2 * fit.cost),
        })
        residuals = log_observed - np.log(_predict(model, fit.x, *design))
        for occasion_id, phase in sorted(set(zip(observed_occasions.tolist(), phases.tolist()))):
            subset = residuals[(observed_occasions == occasion_id) & (phases == phase)]
            diagnostics.append({
                "model": model, "occasion_id": occasion_id, "phase": phase, "n": len(subset),
                "mean_log_residual": float(np.mean(subset)), "log_rmse": _rmse(subset),
            })
        comparison[f"{model}_validation_log_rmse"] = _rmse(residuals[validation])
        comparison[f"{model}_lag_signature"] = bool(
            np.mean(residuals[validation & (phases == "rising")]) > .05
            and np.mean(residuals[validation & (phases == "recovery")]) < -.05
        )

    gain = 1 - comparison["turnover_validation_log_rmse"] / comparison["direct_validation_log_rmse"]
    chosen = "turnover" if gain >= MIN_VALIDATION_GAIN else "direct"
    comparison.update(relative_turnover_gain=gain, selected_model=chosen)
    forecasts = []
    for query in _read(public, "forecast_queries.csv"):
        occasion_id = query["occasion_id"]
        row, history = _forecast_evidence(query, occasions[occasion_id], profiles[occasion_id])
        if row["disposition"] == "supported":
            row["predicted_response"] = float(_predict(chosen, fitted[chosen], *_design([history]))[0])
        forecasts.append(row)
    return dict(source_rows=source_rows, fits=fits, diagnostics=diagnostics,
                comparison=[comparison], forecasts=forecasts)


def forecast_targets(case_id: str) -> dict:
    """Generate outcome measurements kept back from all public files and optimization."""
    model, parameters, seed = _SIMULATION[case_id]
    tables = _tables(case_id)
    occasions = {row["occasion_id"]: row for row in tables["occasions.csv"]}
    profiles = _profiles(tables["driver_intervals.csv"])
    rng = np.random.default_rng(seed + 80419)
    observed = {}
    for query in tables["forecast_queries.csv"]:
        occasion_id = query["occasion_id"]
        row, _ = _forecast_evidence(query, occasions[occasion_id], profiles[occasion_id])
        if row["disposition"] == "supported":
            expected = _simulation_prediction(model, parameters, occasion_id, row["elapsed_h"])
            observed[row["query_id"]] = float(expected * np.exp(rng.normal(0, .024)))
    return {"table": "forecasts", "key": "query_id", "prediction": "predicted_response",
            "scale": "log", "observed": observed}
