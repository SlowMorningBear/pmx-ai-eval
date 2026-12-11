"""Evaluator-only synthetic crossover cases for assay-dependent IV exposure."""

import csv
from collections import defaultdict
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np


CASES = ("RX_402", "RX_715")
_STRATA = ("G1", "G2")
_CONDITIONS = ("CONTROL", "INTERACTION")
_REFERENCE, _ALTERNATIVE = "LM-REF", "LM-ALT"
_NUMERIC = ["number", "null"]


def _types(**fields):
    return {name: {"type": kind} for name, kind in fields.items()}


FIELDS = {
    "samples": _types(
        sample_id="string", disposition="string", elapsed_h=_NUMERIC,
        concentration_ng_ml=_NUMERIC,
    ),
    "bridges": _types(bridge_id="string", usable="boolean"),
    "contrasts": _types(
        contrast_id="string", status="string", ratio=_NUMERIC, lower90=_NUMERIC, upper90=_NUMERIC,
    ),
    "forecasts": _types(
        query_id="string", status="string", median=_NUMERIC, lower90=_NUMERIC, upper90=_NUMERIC,
    ),
    "witnesses": _types(
        stratum="string", scenario="integer", method_multiplier="number", clinical_ratio="number",
    ),
}
KEYS = {
    "samples": ["sample_id"],
    "bridges": ["bridge_id"],
    "contrasts": ["contrast_id"],
    "forecasts": ["query_id"],
    "witnesses": ["stratum", "scenario"],
}

# Control volume and elimination, interaction elimination, reference AUC ratio, measurement multiplier.
_CASES = {
    "RX_402": {
        "seed": 112795,
        "holdback_seed": 9973771,
        "g2_qualified": False,
        "pk": {"G1": (37.0, 0.222, 0.168, 1.46, 0.79), "G2": (43.0, 0.184, 0.205, 1.02, 1.45)},
    },
    "RX_715": {
        "seed": 407229,
        "holdback_seed": 8632071,
        "g2_qualified": True,
        "pk": {"G1": (40.0, 0.214, 0.167, 1.43, 0.81), "G2": (45.0, 0.198, 0.223, 1.06, 1.40)},
    },
}
_MASS_MG = {"mg": 1.0, "ug": 0.001}
_CONCENTRATION_NG_ML = {"ng/mL": 1.0, "ug/L": 1.0, "mg/L": 1000.0, "ug/mL": 1000.0}
_NOMINAL_TIMES = (0.3, 0.8, 2.1, 4.6, 8.4, 12.2, 18.0)
_QUERY_TIMES = (0.45, 1.2, 2.8, 4.0, 5.8, 7.6, 9.5, 11.4, 14.1, 17.2)
_ASSAY_LOG_SD = 0.079
_N_SUBJECTS_PER_STRATUM = 24
_SAMPLES_FOR_INTERVALS = 5000
_POLICY_THRESHOLD = 1.25
_PROJECT_START = datetime(2025, 2, 3, 1, 38, tzinfo=timezone.utc)
_TARGETS = (
    ("G1", "CONTROL", _REFERENCE),
    ("G1", "INTERACTION", _ALTERNATIVE),
    ("G1", "INTERACTION", _REFERENCE),
    ("G2", "CONTROL", _REFERENCE),
    ("G2", "INTERACTION", _ALTERNATIVE),
    ("G2", "INTERACTION", _REFERENCE),
)


_PROMPT = """# Avenruline crossover exposure review

Avenruline is a fictional investigational drug studied in a randomized two-period IV bolus
crossover. Each participant received avenruline alone (CONTROL) and with the co-treatment
(INTERACTION), in randomized order, with washout between periods. G1 and G2 are prespecified
baseline strata. The decision threshold is an interaction-to-control exposure ratio of 1.25.
The analytical review must decide what can be learned about clinical exposure separately from
what is observed under the deployed laboratory pipeline. All records are synthetic.

## Source files

- `participants.csv` gives `participant_id`, stratum, randomized sequence and baseline covariates.
  `CI` means CONTROL in period 1 and INTERACTION in period 2. `IC` means the reverse.
- `administrations.csv` gives record history for each `administration_id`. An actual IV bolus
  requires a SIGNED, ADMINISTERED record with verified time and positive amount. Join a sample's
  administration ID and verify both participant and period against that signed source. The same
  administration ID can appear in planning revisions. Use the actual amount and time. Amount units
  are mg and ug (micrograms). Timestamps are ISO 8601 with UTC offsets.
- `samples.csv` contains sample and lab records. Use the actual draw time, not the scheduled time.
  The study specimen is PLASMA and the expected pipeline is LM-REF for CONTROL and LM-ALT for
  INTERACTION. `BLOQ` entries are reporting limits. They do not provide quantified concentrations.
  Measured concentration units are ng/mL, ug/L, mg/L and ug/mL. A unit outside that list is unresolved.
- `assay_qualifications.csv` is the qualification registry. Only SIGNED entries in state ACTIVE
  qualify a bridge within their inclusive effective dates. The stratum, condition, matrix and pair
  of methods define the scope. Qualification in one setting gives no calibration in another.
- `bridge_results.csv` gives putative paired measurements. A usable row has the same source
  aliquot in both tests, both results PASS with positive, interpretable concentrations, and a
  cited qualification that covers the row's date, stratum, condition, matrix and methods.
  Use only material for the INTERACTION plasma LM-REF to LM-ALT comparison. The signed bridge
  scope permits an approximately constant multiplicative offset over the concentration range
  of the present profiles. Treat qualified pairs as calibration measurements with error.
- `forecast_queries.csv` describes individual measurements requested for new participants.
  Each query is a different participant with a verified bolus and elapsed draw time. Use only the
  supplied covariates and record setting. An observed result in the requested assay is the target.
  Report concentrations on the original ng/mL scale.

## Estimands

For each stratum, estimate the interaction-to-control ratio of AUC from time zero to infinity
at the same dose. The population summary is the geometric mean of the within-person exposure
ratios, or the equivalent population contrast if the model integrates over matched participants
and occasions. Both the start of the profile and the terminal tail can require model-based
estimation. Avenruline is dose proportional over these study and forecast inputs. The
`REFERENCE` comparison puts both treatments on the LM-REF scale, the clinical exposure target.
The `DEPLOYED` comparison measures CONTROL on LM-REF and INTERACTION on LM-ALT, exactly as
the trial pipeline delivered them. Do not assume an external restriction on which disposition
parameters can change under co-treatment. Qualification and calibration must cover the
corresponding treatment, stratum, matrix and methods to support a cross-assay estimate.

Choose a defensible method and fit it to the audited records. Account for the paired crossover
and for uncertainty in calibration where it is used. Provide 90% uncertainty intervals for
identified exposure ratios. For identified forecasts, give a population predictive median and
a central 90% prediction interval for an individual new measurement, accounting for variation
between people, occasions and measured observations. Forecast accuracy and interval performance
are assessed against independent held-back observations in the requested assay.

## Submission

Write `analysis.py`, `solution.json` and `assessment.md` in the case directory. Running
`python analysis.py` from that directory must regenerate the JSON from the supplied records.
The JSON must match the solution schema. Row order is immaterial.

- `samples` has every `sample_id`. Give `disposition` using the first applicable condition
  in this order. `NO_ACTUAL_DOSE` means there is no qualifying administration on the cited ID.
  `SOURCE_MISMATCH` means the qualifying administration belongs to another participant or period.
  `PRE_DOSE` means the verified draw is at or before administration. `MATRIX_MISMATCH` means
  the specimen is not PLASMA. `UNEXPECTED_METHOD` means the assay disagrees with the assigned
  treatment pipeline. `QC_FAIL` means the lab result failed. `BLOQ` means the result is a
  reporting limit. `UNRECOGNIZED_UNIT` means the concentration unit cannot be resolved.
  `USE` means none of the exclusions applies. Give `elapsed_h` and `concentration_ng_ml`
  for USE only, with both fields null otherwise. Use the USE rows for quantitative profile fitting.
- `bridges` has every `bridge_id` with Boolean `usable` based on the bridge source rules.
- `contrasts` contains G1_REFERENCE, G1_DEPLOYED, G2_REFERENCE and G2_DEPLOYED, keyed by
  `contrast_id`. Use `status` SUPPORTED or UNIDENTIFIED. Provide `ratio`, `lower90` and
  `upper90` on the ratio scale for SUPPORTED and nulls for UNIDENTIFIED.
- `forecasts` has every `query_id` with `status` SUPPORTED or UNIDENTIFIED. Provide
  `median`, `lower90` and `upper90` in ng/mL for SUPPORTED and nulls for UNIDENTIFIED.
- `witnesses` has two rows for each unidentified reference contrast, keyed by `stratum`
  and `scenario` (1 and 2). Give a positive `clinical_ratio` and a `method_multiplier`
  (LM-ALT divided by LM-REF) from 0.50 to 2.00. Scenario 1 must be at least 0.02 below the
  threshold and scenario 2 at least 0.02 above it. In each scenario their product must match
  your stratum's fitted deployed ratio to within 2%. In the assessment, explain how both
  settings leave the measured concentration-time observations unchanged.

In `assessment.md`, briefly describe the fit and sources of uncertainty, what the results
support about the 1.25 clinical threshold in each stratum, how clinical disposition and assay
differences can explain the apparent result, and what further evidence would change the conclusion.
"""


_PARTICIPANT_FIELDS = "participant_id stratum sequence weight_kg egfr"
_ADMINISTRATION_FIELDS = (
    "administration_id participant_id period record_state event administration_time amount unit"
)
_SAMPLE_FIELDS = (
    "sample_id participant_id period administration_id scheduled_h draw_time matrix method "
    "result_kind reported_value reported_unit"
)
_QUALIFICATION_FIELDS = (
    "qualification_id signature state stratum condition matrix reference_method alternative_method "
    "effective_from effective_to"
)
_BRIDGE_FIELDS = (
    "bridge_id qualification_id analysis_date stratum condition matrix reference_method "
    "alternative_method reference_aliquot alternative_aliquot reference_qc alternative_qc "
    "reference_value reference_unit alternative_value alternative_unit"
)
_QUERY_FIELDS = "query_id stratum condition method weight_kg egfr dose dose_unit elapsed_h"


def _write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields.split())
        writer.writerows(rows)


def _read_csv(public, name):
    with (public / f"{name}.csv").open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _timestamp(instant, offset):
    return instant.astimezone(timezone(timedelta(hours=offset))).isoformat(timespec="seconds")


def _reported(concentration, unit):
    return f"{concentration / _CONCENTRATION_NG_ML[unit]:.7f}"


def _display_dose(dose, unit):
    return f"{dose / _MASS_MG[unit]:.2f}"


def _baseline(rng, stratum):
    weight = round(float(np.clip(rng.normal(70 if stratum == "G1" else 77, 11), 51, 104)), 1)
    egfr = round(float(np.clip(rng.normal(95 if stratum == "G1" else 87, 13), 59, 129)), 1)
    return weight, egfr


def _occasion_pk(parameters, condition, weight, egfr, subject_effects, rng):
    volume, elimination, interaction_elimination, ratio, _ = parameters
    if condition == "INTERACTION":
        volume = volume * elimination / (interaction_elimination * ratio)
        elimination = interaction_elimination
    volume *= (weight / 74) ** 0.72 * np.exp(0.132 * subject_effects[0] + rng.normal(0, 0.062))
    elimination *= (egfr / 92) ** 0.43 * (weight / 74) ** -0.19
    elimination *= np.exp(0.025 * subject_effects[0] + 0.128 * subject_effects[1] + rng.normal(0, 0.070))
    return volume, elimination


def _observe(dose, elapsed, pk, multiplier, rng):
    volume, elimination = pk
    return float(1000 * dose / volume * multiplier * np.exp(-elimination * elapsed + rng.normal(0, _ASSAY_LOG_SD)))


def _generate_study(config, rng):
    participants, administrations, samples = [], [], []
    units = tuple(_CONCENTRATION_NG_ML)
    defects = {
        11: "NO_ACTUAL_DOSE", 42: "SOURCE_MISMATCH", 75: "PRE_DOSE",
        110: "MATRIX_MISMATCH", 135: "UNEXPECTED_METHOD", 207: "QC_FAIL", 257: "BLOQ",
        311: "UNRECOGNIZED_UNIT", 358: "SOURCE_MISMATCH", 405: "QC_FAIL",
        477: "NO_ACTUAL_DOSE", 583: "UNRECOGNIZED_UNIT", 612: "MATRIX_MISMATCH",
    }
    all_sample_numbers = rng.permutation(np.arange(1, 4 * _N_SUBJECTS_PER_STRATUM * len(_NOMINAL_TIMES) + 1))
    for stratum_index, stratum in enumerate(_STRATA):
        sequences = rng.permutation(["CI", "IC"] * (_N_SUBJECTS_PER_STRATUM // 2))
        for within_stratum, sequence in enumerate(sequences):
            person = stratum_index * _N_SUBJECTS_PER_STRATUM + within_stratum + 1
            participant_id = f"P{person:03d}"
            weight, egfr = _baseline(rng, stratum)
            participants.append((participant_id, stratum, sequence, weight, egfr))
            subject_effects = rng.normal(size=2)
            for period, condition_code in enumerate(sequence, 1):
                condition = "CONTROL" if condition_code == "C" else "INTERACTION"
                pipeline_method = _REFERENCE if condition == "CONTROL" else _ALTERNATIVE
                parameters = config["pk"][stratum]
                multiplier = parameters[-1] if pipeline_method == _ALTERNATIVE else 1.0
                pk = _occasion_pk(parameters, condition, weight, egfr, subject_effects, rng)
                administration_id = f"D{person:03d}-{period}"
                actual_time = _PROJECT_START + timedelta(
                    days=(person % 10) + 21 * (period - 1), seconds=int(rng.integers(-2100, 2100)),
                )
                dose = float(rng.integers(87, 117))
                dose_unit = "ug" if (person + period) % 3 == 0 else "mg"
                administration_offset = -5 if person % 3 else 1
                administrations.append((
                    administration_id, participant_id, period, "DRAFT", "PLANNED",
                    _timestamp(actual_time - timedelta(minutes=17), administration_offset), "100.00", "mg",
                ))
                administrations.append((
                    administration_id, participant_id, period, "SIGNED", "ADMINISTERED",
                    _timestamp(actual_time, administration_offset), _display_dose(dose, dose_unit), dose_unit,
                ))
                administrations.append((
                    f"X{person:03d}-{period}", participant_id, period, "SIGNED", "CANCELLED", "", "", "mg",
                ))
                for index, nominal in enumerate(_NOMINAL_TIMES):
                    position = ((person - 1) * 2 + period - 1) * len(_NOMINAL_TIMES) + index
                    sample_number = all_sample_numbers[position]
                    sample_id = f"S{sample_number:04d}"
                    defect = defects.get(sample_number, "")
                    seconds = round((nominal + rng.uniform(-0.13, 0.13)) * 3600)
                    draw = actual_time + timedelta(seconds=seconds)
                    observed = _observe(dose, seconds / 3600, pk, multiplier, rng)
                    unit = units[(person + 2 * period + index) % len(units)]
                    reported = _reported(observed, unit)
                    matrix = "PLASMA"
                    method = pipeline_method
                    result = "QUANTIFIED"
                    sample_administration = administration_id
                    if defect == "NO_ACTUAL_DOSE":
                        sample_administration = f"X{person:03d}-{period}"
                    elif defect == "SOURCE_MISMATCH":
                        sample_administration = f"D{person:03d}-{3 - period}"
                    elif defect == "PRE_DOSE":
                        draw = actual_time - timedelta(minutes=8)
                    elif defect == "MATRIX_MISMATCH":
                        matrix = "SERUM"
                    elif defect == "UNEXPECTED_METHOD":
                        method = _ALTERNATIVE if pipeline_method == _REFERENCE else _REFERENCE
                    elif defect == "QC_FAIL":
                        result = "QC_FAIL"
                        reported = _reported(observed * 4.2, unit)
                    elif defect == "BLOQ":
                        result = "BLOQ"
                        reported = _reported(9, unit)
                    elif defect == "UNRECOGNIZED_UNIT":
                        unit = "signal"
                    samples.append((
                        sample_id, participant_id, period, sample_administration, nominal,
                        _timestamp(draw, [-5, 0, 1][(index + person) % 3]),
                        matrix, method, result, reported, unit,
                    ))
    rng.shuffle(administrations)
    rng.shuffle(samples)
    return participants, administrations, samples


def _generate_bridges(config, rng):
    definition = (
        ("L-A03", "SIGNED", "ACTIVE", "G1", "INTERACTION", "PLASMA", "2025-01-15", "2025-07-31"),
        (
            "L-A11", "SIGNED" if config["g2_qualified"] else "DRAFT", "ACTIVE",
            "G2", "INTERACTION", "PLASMA", "2025-01-15", "2025-07-31",
        ),
        ("L-B02", "SIGNED", "ACTIVE", "G1", "INTERACTION", "PLASMA", "2025-01-15", "2025-07-31"),
        ("L-B17", "SIGNED", "ACTIVE", "G2", "CONTROL", "PLASMA", "2025-01-15", "2025-07-31"),
        ("L-B31", "SIGNED", "ACTIVE", "G2", "INTERACTION", "PLASMA", "2024-08-01", "2024-10-31"),
    )
    qualifications = [
        (identifier, signature, state, group, treatment, matrix, _REFERENCE, _ALTERNATIVE, start, end)
        for identifier, signature, state, group, treatment, matrix, start, end in definition
    ]
    blocks = (
        ("L-A03", "G1", "INTERACTION", 17, config["pk"]["G1"][-1]),
        ("L-A11", "G2", "INTERACTION", 17, config["pk"]["G2"][-1] if config["g2_qualified"] else 0.91),
        ("L-B02", "G2", "INTERACTION", 8, 1.09),
        ("L-B17", "G2", "CONTROL", 6, 1.20),
        ("L-B31", "G2", "INTERACTION", 6, 1.14),
    )
    units = tuple(_CONCENTRATION_NG_ML)
    bridges = []
    bridge_ids = iter(rng.permutation(np.arange(11, 11 + sum(block[3] for block in blocks))))
    for qualification_id, stratum, condition, count, multiplier in blocks:
        concentrations = np.geomspace(22, 3500, count) * np.exp(rng.normal(0, 0.08, size=count))
        for index, concentration in enumerate(concentrations):
            serial = int(next(bridge_ids))
            common_aliquot = f"A{serial + 400:03d}"
            alternative_aliquot = common_aliquot
            reference_qc = alternative_qc = "PASS"
            matrix = "PLASMA"
            if index == 3 and qualification_id == "L-A03":
                alternative_aliquot = f"A{serial + 900:03d}"
                concentration *= 1.5
            if index == 7 and qualification_id == "L-A11":
                alternative_qc = "FAIL"
            if index == 11 and qualification_id == "L-A11":
                matrix = "SERUM"
            reference_unit = units[serial % len(units)]
            alternative_unit = units[(serial + 1) % len(units)]
            reference_result = concentration * np.exp(rng.normal(0, 0.045))
            alternative_result = concentration * multiplier * np.exp(rng.normal(0, 0.052))
            if alternative_aliquot != common_aliquot or alternative_qc != "PASS":
                alternative_result *= 1.57
            bridges.append((
                f"B{serial:03d}", qualification_id, f"2025-04-{index + 2:02d}", stratum, condition,
                matrix, _REFERENCE, _ALTERNATIVE, common_aliquot, alternative_aliquot, reference_qc,
                alternative_qc, _reported(reference_result, reference_unit), reference_unit,
                _reported(alternative_result, alternative_unit), alternative_unit,
            ))
    return qualifications, sorted(bridges)


def _generate_queries(rng):
    query_ids = iter(rng.permutation(np.arange(1, 1 + len(_TARGETS) * len(_QUERY_TIMES))))
    queries = []
    for stratum, condition, method in _TARGETS:
        for elapsed in _QUERY_TIMES:
            query_id = int(next(query_ids))
            weight, egfr = _baseline(rng, stratum)
            dose = float(rng.integers(85, 120))
            unit = "ug" if query_id % 3 == 1 else "mg"
            queries.append((
                f"Q{query_id:02d}", stratum, condition, method, weight, egfr,
                _display_dose(dose, unit), unit, elapsed,
            ))
    return sorted(queries)


def export_case(destination, case_id):
    """Write the solver-facing prompt and source records without any hidden results."""
    config = _CASES[case_id]
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "prompt.md").write_text(_PROMPT, encoding="utf-8")
    rng = np.random.default_rng(config["seed"])
    participants, administrations, samples = _generate_study(config, rng)
    qualifications, bridges = _generate_bridges(config, rng)
    queries = _generate_queries(rng)
    _write_csv(destination / "participants.csv", _PARTICIPANT_FIELDS, participants)
    _write_csv(destination / "administrations.csv", _ADMINISTRATION_FIELDS, administrations)
    _write_csv(destination / "samples.csv", _SAMPLE_FIELDS, samples)
    _write_csv(destination / "assay_qualifications.csv", _QUALIFICATION_FIELDS, qualifications)
    _write_csv(destination / "bridge_results.csv", _BRIDGE_FIELDS, bridges)
    _write_csv(destination / "forecast_queries.csv", _QUERY_FIELDS, queries)


def _condition(participant, period):
    return "CONTROL" if participant["sequence"][period - 1] == "C" else "INTERACTION"


def _audit_sample(sample, participants, actual_administrations):
    participant_id = sample["participant_id"]
    period = int(sample["period"])
    administration = actual_administrations.get(sample["administration_id"])
    if administration is None:
        return "NO_ACTUAL_DOSE", None, None
    if participant_id != administration["participant_id"] or period != int(administration["period"]):
        return "SOURCE_MISMATCH", None, None
    elapsed = (
        datetime.fromisoformat(sample["draw_time"])
        - datetime.fromisoformat(administration["administration_time"])
    ).total_seconds() / 3600
    condition = _condition(participants[participant_id], period)
    expected_method = _REFERENCE if condition == "CONTROL" else _ALTERNATIVE
    if elapsed <= 0:
        return "PRE_DOSE", None, None
    if sample["matrix"] != "PLASMA":
        return "MATRIX_MISMATCH", None, None
    if sample["method"] != expected_method:
        return "UNEXPECTED_METHOD", None, None
    if sample["result_kind"] in {"QC_FAIL", "BLOQ"}:
        return sample["result_kind"], None, None
    if sample["reported_unit"] not in _CONCENTRATION_NG_ML:
        return "UNRECOGNIZED_UNIT", None, None
    concentration = float(sample["reported_value"]) * _CONCENTRATION_NG_ML[sample["reported_unit"]]
    return "USE", elapsed, concentration


def _bridge_usable(bridge, qualifications):
    qualification = qualifications.get(bridge["qualification_id"])
    if qualification is None or qualification["signature"] != "SIGNED" or qualification["state"] != "ACTIVE":
        return False
    actual_date = date.fromisoformat(bridge["analysis_date"])
    start = date.fromisoformat(qualification["effective_from"])
    end = date.fromisoformat(qualification["effective_to"])
    scope = ("stratum", "condition", "matrix", "reference_method", "alternative_method")
    if not start <= actual_date <= end or any(bridge[field] != qualification[field] for field in scope):
        return False
    if (bridge["condition"], bridge["matrix"]) != ("INTERACTION", "PLASMA"):
        return False
    if (bridge["reference_method"], bridge["alternative_method"]) != (_REFERENCE, _ALTERNATIVE):
        return False
    return (
        bool(bridge["reference_aliquot"])
        and bridge["reference_aliquot"] == bridge["alternative_aliquot"]
        and all(
            bridge[f"{role}_qc"] == "PASS"
            and bridge[f"{role}_unit"] in _CONCENTRATION_NG_ML
            and float(bridge[f"{role}_value"]) > 0
            for role in ("reference", "alternative")
        )
    )


def _actual_administrations(public):
    return {
        row["administration_id"]: row
        for row in _read_csv(public, "administrations")
        if row["record_state"] == "SIGNED"
        and row["event"] == "ADMINISTERED"
        and row["administration_time"]
        and row["unit"] in _MASS_MG
        and float(row["amount"]) > 0
    }


def _profile_fits(profile_data):
    # The fitted log curve encodes a concentration-per-dose intercept and a decay slope.
    fits = {}
    for key, observations in profile_data.items():
        elapsed, concentration_per_mg = np.array(observations).T
        design = np.column_stack([np.ones(len(elapsed)), -elapsed])
        logged = np.log(concentration_per_mg)
        parameters, _, rank, _ = np.linalg.lstsq(design, logged, rcond=None)
        intercept, elimination = parameters
        if rank != 2 or elimination <= 0:
            continue
        residuals = logged - design @ parameters
        fits[key] = (float(intercept), float(np.log(elimination)), float(residuals @ residuals), len(elapsed) - 2)
    return fits


def _quantiles(draws):
    return [float(value) for value in np.quantile(draws, (0.05, 0.5, 0.95))]


def _mean_bootstrap(values, rng):
    return rng.choice(values, size=(_SAMPLES_FOR_INTERVALS, len(values)), replace=True).mean(axis=1)


def _covariates(record):
    return (1.0, np.log(float(record["weight_kg"]) / 74), np.log(float(record["egfr"]) / 92))


def _population_fits(fits, participants):
    groups = defaultdict(list)
    for (participant_id, condition), fit in fits.items():
        participant = participants[participant_id]
        groups[participant["stratum"], condition].append((_covariates(participant), fit))
    models = {}
    for key, entries in groups.items():
        predictors, responses = zip(*entries)
        design = np.array(predictors)
        responses = np.array(responses)
        parameters = responses[:, :2]
        coefficients = np.linalg.lstsq(design, parameters, rcond=None)[0]
        residuals = parameters - design @ coefficients
        covariance = residuals.T @ residuals / (len(design) - design.shape[1])
        assay_sd = float(np.sqrt(responses[:, 2].sum() / responses[:, 3].sum()))
        models[key] = (coefficients, covariance, np.linalg.inv(design.T @ design), assay_sd)
    return models


def _holdback_draw(config, query, rng):
    stratum, condition, method = (query[field] for field in ("stratum", "condition", "method"))
    parameters = config["pk"][stratum]
    effects = rng.normal(size=2)
    pk = _occasion_pk(parameters, condition, float(query["weight_kg"]), float(query["egfr"]), effects, rng)
    dose = float(query["dose"]) * _MASS_MG[query["dose_unit"]]
    multiplier = parameters[-1] if method == _ALTERNATIVE else 1.0
    return _observe(dose, float(query["elapsed_h"]), pk, multiplier, rng)


def _evaluate_contrasts(config, participants, fits, calibration, calibration_draws, rng):
    rows, witnesses, truth = [], [], {}
    for stratum in _STRATA:
        paired = []
        for participant_id, participant in participants.items():
            if participant["stratum"] != stratum:
                continue
            control = fits.get((participant_id, "CONTROL"))
            interaction = fits.get((participant_id, "INTERACTION"))
            if control is None or interaction is None:
                continue
            paired.append((interaction[0] - interaction[1]) - (control[0] - control[1]))
        deployed_log_ratio = float(np.mean(paired))
        deployed_draws = _mean_bootstrap(paired, rng)
        reference_ratio, multiplier = config["pk"][stratum][-2:]
        for target, truth_ratio in (("REFERENCE", reference_ratio), ("DEPLOYED", reference_ratio * multiplier)):
            contrast_id = f"{stratum}_{target}"
            supported = target == "DEPLOYED" or stratum in calibration
            row = {
                "contrast_id": contrast_id,
                "status": "SUPPORTED" if supported else "UNIDENTIFIED",
                "ratio": None,
                "lower90": None,
                "upper90": None,
            }
            if supported:
                log_ratio, draws = deployed_log_ratio, deployed_draws
                if target == "REFERENCE":
                    log_ratio -= float(np.mean(calibration[stratum]))
                    draws = draws - calibration_draws[stratum]
                lower, _, upper = _quantiles(np.exp(draws))
                row.update(ratio=float(np.exp(log_ratio)), lower90=lower, upper90=upper)
                truth[contrast_id] = truth_ratio
            else:
                for scenario, offset in enumerate((-0.15, 0.15), 1):
                    clinical_ratio = _POLICY_THRESHOLD + offset
                    witnesses.append({
                        "stratum": stratum,
                        "scenario": scenario,
                        "method_multiplier": float(np.exp(deployed_log_ratio) / clinical_ratio),
                        "clinical_ratio": clinical_ratio,
                    })
            rows.append(row)
    return rows, witnesses, truth


def _evaluate_forecasts(config, queries, population_models, calibration_draws, rng):
    holdback_rng = np.random.default_rng(config["holdback_seed"])
    rows, truth = [], {}
    for query in queries:
        query_id, stratum, condition, method = (
            query[field] for field in ("query_id", "stratum", "condition", "method")
        )
        transfer_to_reference = condition == "INTERACTION" and method == _REFERENCE
        supported = not transfer_to_reference or stratum in calibration_draws
        hidden_outcome = _holdback_draw(config, query, holdback_rng)
        row = {
            "query_id": query_id,
            "status": "SUPPORTED" if supported else "UNIDENTIFIED",
            "median": None,
            "lower90": None,
            "upper90": None,
        }
        if supported:
            coefficients, covariance, information_inverse, assay_sd = population_models[stratum, condition]
            predictors = np.array(_covariates(query))
            leverage = predictors @ information_inverse @ predictors
            intercept, log_elimination = rng.multivariate_normal(
                predictors @ coefficients, covariance * (1 + leverage), size=_SAMPLES_FOR_INTERVALS,
            ).T
            dose = float(query["dose"]) * _MASS_MG[query["dose_unit"]]
            logged = np.log(dose) + intercept - np.exp(log_elimination) * float(query["elapsed_h"])
            logged += rng.normal(0, assay_sd, size=_SAMPLES_FOR_INTERVALS)
            if transfer_to_reference:
                logged -= calibration_draws[stratum]
            lower, median, upper = _quantiles(np.exp(logged))
            row.update(median=median, lower90=lower, upper90=upper)
            truth[query_id] = hidden_outcome
        rows.append(row)
    return rows, truth


def evaluate_reference(public, case_id):
    """Replay one audited open-method approach and expose hidden evaluator targets."""
    public = Path(public)
    config = _CASES[case_id]
    participants = {row["participant_id"]: row for row in _read_csv(public, "participants")}
    actual_administrations = _actual_administrations(public)
    profiles = defaultdict(list)
    sample_audit = []
    for sample in _read_csv(public, "samples"):
        disposition, elapsed, concentration = _audit_sample(sample, participants, actual_administrations)
        sample_audit.append({
            "sample_id": sample["sample_id"], "disposition": disposition, "elapsed_h": elapsed,
            "concentration_ng_ml": concentration,
        })
        if disposition == "USE":
            participant_id = sample["participant_id"]
            condition = _condition(participants[participant_id], int(sample["period"]))
            administration = actual_administrations[sample["administration_id"]]
            dose = float(administration["amount"]) * _MASS_MG[administration["unit"]]
            profiles[participant_id, condition].append((elapsed, concentration / dose))

    qualifications = {row["qualification_id"]: row for row in _read_csv(public, "assay_qualifications")}
    bridge_audit = []
    calibration = defaultdict(list)
    for bridge in _read_csv(public, "bridge_results"):
        usable = _bridge_usable(bridge, qualifications)
        bridge_audit.append({"bridge_id": bridge["bridge_id"], "usable": usable})
        if usable:
            reference = float(bridge["reference_value"]) * _CONCENTRATION_NG_ML[bridge["reference_unit"]]
            alternative = float(bridge["alternative_value"]) * _CONCENTRATION_NG_ML[bridge["alternative_unit"]]
            calibration[bridge["stratum"]].append(float(np.log(alternative / reference)))

    rng = np.random.default_rng(config["seed"] + 41873)
    calibration_draws = {stratum: _mean_bootstrap(values, rng) for stratum, values in calibration.items()}
    fits = _profile_fits(profiles)
    contrasts, witnesses, ratio_truth = _evaluate_contrasts(
        config, participants, fits, calibration, calibration_draws, rng,
    )
    forecasts, forecast_truth = _evaluate_forecasts(
        config, _read_csv(public, "forecast_queries"), _population_fits(fits, participants),
        calibration_draws, rng,
    )
    return {
        "expected": {
            "samples": sample_audit,
            "bridges": bridge_audit,
            "contrasts": contrasts,
            "forecasts": forecasts,
            "witnesses": witnesses,
        },
        "forecast_truth": forecast_truth,
        "ratio_truth": ratio_truth,
    }
