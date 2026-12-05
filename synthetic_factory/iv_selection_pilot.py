"""Generate and replay the evaluator-only IV infusion model-selection studies."""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


CASES = ("IV_308", "IV_516")
_GENERATING_PARAMS = {"IV_308": (2.75, 31.0), "IV_516": (2.40, 17.5, 6.3, 37.0)}
_PROSPECTIVE_INPUT = (
    ("N41", "GIVEN", 0, 0.38, 65, "mg"),
    ("N41", "GIVEN", 5.25, 7.60, 110000, "ug"),
    ("N41", "GIVEN", 22, 22.82, 132, "mg"),
    ("N64", "GIVEN", 0, 1.25, 86, "mg"),
    ("N64", "UNCONFIRMED", 9.1, "", 98000, "ug"),
    ("N64", "GIVEN", 17, 18.33, 104, "mg"),
)
_QUERIES = (
    ("X03", "N41", "CONCENTRATION", "", 0.22),
    ("X09", "N41", "CONCENTRATION", "", 7.20),
    ("X18", "N41", "CONCENTRATION", "", 13.0),
    ("X26", "N41", "AUC", 3.2, 22.4),
    ("X34", "N41", "AUC", 0, 37.0),
    ("X43", "N64", "CONCENTRATION", "", 6.0),
    ("X59", "N64", "AUC", 2.0, 8.5),
    ("X67", "N64", "CONCENTRATION", "", 18.0),
    ("X88", "N64", "AUC", 4.0, 25.0),
)


def _types(**fields):
    return {name: {"type": kind} for name, kind in fields.items()}


_NUMBER_OR_NULL = ["number", "null"]
_TEXT_OR_NULL = ["string", "null"]
FIELDS = {
    "administrations": _types(
        dose_id="string", status="string", actual_start_h=_NUMBER_OR_NULL,
        actual_end_h=_NUMBER_OR_NULL, actual_dose_mg=_NUMBER_OR_NULL,
    ),
    "samples": _types(
        sample_id="string", split="string", disposition="string",
        collection_h=_NUMBER_OR_NULL, concentration_mg_l=_NUMBER_OR_NULL,
    ),
    "fits": _types(
        model="string", cl_l_h="number", vc_l="number", q_l_h=_NUMBER_OR_NULL,
        vp_l=_NUMBER_OR_NULL, n="integer", log_rmse="number", aic="number",
    ),
    "validation": _types(
        model="string", block="string", n="integer", log_rmse="number",
        mean_log_residual="number",
    ),
    "phase_residuals": _types(
        model="string", phase="string", n="integer", mean_log_residual="number",
    ),
    "selection": _types(
        selected_model="string", reason="string", pooled_rmse_improvement="number",
    ),
    "forecasts": _types(
        query_id="string", status="string", model=_TEXT_OR_NULL, value=_NUMBER_OR_NULL,
    ),
}
GROUPS = {
    "administrations": (["dose_id"], 12),
    "samples": (["sample_id"], 16),
    "fits": (["model"], 20),
    "validation": (["model", "block"], 15),
    "phase_residuals": (["model", "phase"], 12),
    "selection": (["selected_model"], 10),
    "forecasts": (["query_id"], 15),
}
TOLERANCES = {
    "fits": {
        "relative_tolerance": {name: 0.02 for name in ("cl_l_h", "vc_l", "q_l_h", "vp_l")},
        "absolute_tolerance": {"log_rmse": 0.001, "aic": 0.12},
    },
    "validation": {"absolute_tolerance": {"log_rmse": 0.001, "mean_log_residual": 0.001}},
    "phase_residuals": {"absolute_tolerance": {"mean_log_residual": 0.001}},
    "selection": {"absolute_tolerance": {"pooled_rmse_improvement": 0.001}},
    "forecasts": {"relative_tolerance": {"value": 0.01}},
}

_PROMPT = """# Virelazine IV disposition review

Virelazine is a fictional investigational drug. The clinical pharmacology team must select a common-parameter linear intravenous PK model and predict systemic exposure under separate regimens. No participant covariates, random effects or active metabolites enter this analysis. Every participant begins the clock with zero drug. The labeled split is locked at the regimen-block level. Record source decisions, diagnose residual structure, and quantify prospective exposure. All records are synthetic.

## Source records

- `cohorts.csv` links each participant to a regimen block and to TRAIN or VALIDATION. There is no crossover and no participant appears in both splits.
- `dose_orders.csv` contains prescribed dose, timing and duration. `pump_records.csv` documents actual administration. A `GIVEN` row contains the verified delivered amount and actual start and end on the participant clock. A `HELD` row documents that no drug was delivered. Each pump record links directly to an order. `ug` denotes micrograms. Treat each `GIVEN` infusion as a constant rate over its actual interval.
- `collections.csv` lists scheduled and chart-confirmed actual draw times. `UNVERIFIED` means that the draw clock cannot be established. `assay_results.csv` contains the laboratory release history and reported concentration or assay limit. Only `RELEASED` results are authoritative. A `BLOQ` result gives an assay limit rather than a quantified concentration. `ug/mL`, `ng/mL`, and `mg/L` have their usual mass/volume meanings.
- `proposed_infusions.csv` defines independent prospective regimens on new participant clocks using the same administration conventions. An `UNCONFIRMED` entry provides insufficient evidence for exposure after its listed earliest possible start. `forecast_queries.csv` contains the requested time points and intervals. A query can use verified input up to the requested time or interval end. Both files use hours from the new participant's empty initial state.

Keep every observed order and collection in the disposition output. Only quantified positive results at verified collection times are eligible for the quantitative analysis. Censored values are excluded from both fits and error summaries in this review. This analysis does not estimate below-limit concentrations or use nominal timing to fill missing actual data.

## Models and decision rule

Use central concentration (central amount divided by central volume). The one-compartment model has central elimination `CL` and central volume `Vc`. The two-compartment model adds an intercompartmental clearance `Q` and peripheral volume `Vp`. Clearance is in L/h and volume is in L. Transfer rates are `Q/Vc` and `Q/Vp` and central elimination rate is `CL/Vc`. Superimpose all verified infusions up to each collection; account for drug delivered by that time when a draw occurs during an infusion. Estimate each model on TRAIN by minimizing the unweighted sum of squared natural-log concentration residuals over eligible observations. Use the bounded domain `CL` 0.25–12, `Vc` 5–100, `Q` 0.10–20 and `Vp` 5–130, including the endpoints. Explore multiple starting points. VALIDATION must remain outside estimation, including after model selection.

Use residual `ln(observed) − ln(predicted)`. Report TRAIN log-RMSE and `AIC = n × ln(RSS/n) + 2p` with `p` equal to the number of fitted structural parameters. On VALIDATION, report the log-RMSE and mean log residual by regimen block and across all eligible validation observations combined under `POOLED`. The TRAIN-only phase diagnostic uses the latest verified infusion that had started by each eligible draw. Summarize the mean log residual for `EARLY` draws from 0 through 1.5 h after that infusion ended and `LATE` draws at least 6 h after it ended. Draws during an infusion and draws outside these windows are absent from these two summaries.

Compute pooled improvement as the one-compartment validation log-RMSE minus the two-compartment validation log-RMSE. Select `TWO_COMP` if this difference is at least 0.020, it is at least 15% of the one-compartment validation log-RMSE, and the two-compartment log-RMSE is no higher in every individual validation block. Use reason `VALIDATION_GAIN` for that outcome. Otherwise select `ONE_COMP` with reason `PARSIMONY`. Use the selected TRAIN fit for forecasting and integrate concentration over the requested absolute hours for each AUC.

## Submission

Write `analysis.py` and `solution.json` in this case directory. Running `python analysis.py` from this directory must recreate the submitted JSON from the CSVs. The JSON must match `solution.schema.json`. Include every named row below. Row order is immaterial. Use JSON null where a value is unavailable or inapplicable and keep numeric results at full working precision.

- `administrations` has one row per observed `dose_id`. Use status `GIVEN` or `HELD` and provide the pump-confirmed hours and delivered mg for `GIVEN` rows. The three actual fields are null for a held order.
- `samples` has one row per `sample_id`. Copy the participant split. Use disposition `ELIGIBLE`, `BLOQ`, or `UNVERIFIED_TIME`. Return the verified `collection_h` when available and the released quantified concentration in mg/L when available, even if collection time is unavailable. A limit is not a quantified concentration.
- `fits` has one row per `ONE_COMP` and `TWO_COMP` with four structural parameter fields, TRAIN `n`, `log_rmse`, and `aic`. Set `q_l_h` and `vp_l` to null for `ONE_COMP`.
- `validation` has one row per model and validation block plus one `POOLED` row per model. Use the actual `block` codes. Include `n`, `log_rmse`, and `mean_log_residual`.
- `phase_residuals` has one row per model and TRAIN phase with `n` and `mean_log_residual`.
- `selection` has one row containing `selected_model`, `reason` and `pooled_rmse_improvement`.
- `forecasts` has one row per query with `status`, `model`, and `value`. For `PREDICTED`, return the selected model and the concentration in mg/L or AUC in mg·h/L as requested. For `INSUFFICIENT_INPUT`, set model and value to null.
"""


def _write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields.split())
        writer.writerows(rows)


def _read_csv(path, name):
    with (path / f"{name}.csv").open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _mass_mg(value, unit):
    return float(value) * {"mg": 1.0, "ug": 0.001}[unit]


def _concentration_mg_l(value, unit):
    return float(value) * {"mg/L": 1.0, "ug/mL": 1.0, "ng/mL": 0.001}[unit]


def _components(params):
    cl, vc = params[:2]
    rates, weights = (cl / vc,), (1.0,)
    if len(params) == 4:
        q, vp = params[2:]
        k10, k12, k21 = cl / vc, q / vc, q / vp
        total = k10 + k12 + k21
        fast = (total + np.sqrt(total * total - 4 * k10 * k21)) / 2
        slow = k10 * k21 / fast
        rates = (fast, slow)
        weights = ((fast - k21) / (fast - slow), (k21 - slow) / (fast - slow))
    return zip(rates, weights)


def _linpk(params, times, histories, integrated=False):
    """Evaluate concentrations or cumulative AUC using the central impulse response."""
    start, end, infusion_rate = np.moveaxis(histories, -1, 0)
    elapsed_infusion = np.clip(times[:, None] - start, 0, end - start)
    since_end = np.maximum(times[:, None] - end, 0)
    result = np.zeros(len(times))
    for rate, weight in _components(params):
        response = -np.expm1(-rate * elapsed_infusion) * np.exp(-rate * since_end) / rate
        if integrated:
            response = (elapsed_infusion - response) / rate
        result += weight * np.sum(infusion_rate * response, axis=1)
    return result / params[1]


def _simulate_observed(params, times, history):
    """Use the original pulse arithmetic to reproduce frozen assay rounding."""
    start, end, infusion_rate = np.array(history).T
    since_start = np.maximum(times[:, None] - start, 0)
    since_end = np.maximum(times[:, None] - end, 0)
    result = np.zeros(len(times))
    for rate, weight in _components(params):
        start_response = -np.expm1(-rate * since_start) / rate
        end_response = -np.expm1(-rate * since_end) / rate
        result += weight * np.sum(infusion_rate * (start_response - end_response), axis=1)
    return result / params[1]


def _history_array(histories):
    width = max(1, max(map(len, histories)))
    result = np.zeros((len(histories), width, 3))
    for index, doses in enumerate(histories):
        if doses:
            result[index, :len(doses)] = doses
    return result


def export_case(destination: Path, case_id: str):
    """Write a fresh public case containing synthetic clinical source artifacts."""
    if case_id not in CASES:
        raise ValueError(case_id)
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng({"IV_308": 990483, "IV_516": 553207}[case_id])
    disposition = _GENERATING_PARAMS[case_id]
    regimen_designs = (
        ("M11", "TRAIN", 70, (0,), 0.42),
        ("M24", "TRAIN", 120, (0,), 1.65),
        ("M37", "TRAIN", 85, (0, 8, 16), 0.78),
        ("M49", "VALIDATION", 103, (0, 10), 1.22),
        ("M52", "VALIDATION", 145, (0, 15, 30), 2.05),
    )
    cohorts, orders, pumps, collections, assays = [], [], [], [], []
    dose_index, sample_index, assay_index = 0, 0, 0
    for block_index, (block, split, dose, starts, duration) in enumerate(regimen_designs):
        for replicate in range(3):
            participant = f"C{101 + 7 * block_index + replicate:03d}"
            cohorts.append((participant, block, split))
            history = []
            collection_plan = []
            for infusion_index, scheduled_start in enumerate(starts):
                dose_index += 1
                dose_id = f"J{dose_index:03d}"
                orders.append((dose_id, participant, dose, "mg", scheduled_start, duration))
                if (block_index, replicate, infusion_index) in {(2, 1, 1), (4, 2, 1)}:
                    pumps.append((dose_id, "HELD", "", "", "", ""))
                    continue
                start = round(scheduled_start + rng.uniform(0.07, 0.36), 3)
                end = round(start + duration * rng.uniform(0.78, 1.20), 3)
                actual = round(dose * rng.uniform(0.86, 1.05), 3)
                unit = "ug" if dose_index % 5 == 0 else "mg"
                recorded_amount = round(actual * 1000, 3) if unit == "ug" else actual
                pumps.append((dose_id, "GIVEN", start, end, recorded_amount, unit))
                history.append((start, end, actual / (end - start)))
                collection_plan.extend((start + 0.51 * (end - start), end + 0.07, end + 0.48,
                                        end + 1.15, end + 3.15, end + 6.7))
            collection_plan.extend(history[-1][1] + offset for offset in (10.3, 17.0, 26.2, 39.5, 66.1))
            sample_times = np.array(sorted(round(time + rng.uniform(-0.031, 0.031), 3)
                                           for time in collection_plan))
            expected = _simulate_observed(disposition, sample_times, history)
            observations = expected * np.exp(rng.normal(0, 0.038, len(sample_times)))
            for collection, observation in zip(sample_times, observations):
                sample_index += 1
                sample_id = f"S{sample_index:04d}"
                unverified = sample_index % 59 == 0 and observation >= 0.016
                collections.append((sample_id, participant, round(float(collection) * 4) / 4,
                                    "" if unverified else float(collection),
                                    "UNVERIFIED" if unverified else "VERIFIED"))
                unit = ("ng/mL", "mg/L", "ug/mL")[sample_index % 3]
                scale = 1000 if unit == "ng/mL" else 1
                assay_index += 1
                limit = 0.016
                if sample_index % 23 == 0:
                    assays.append((f"A{assay_index:04d}", sample_id, "RETRACTED", "QUANTIFIED",
                                   round(float(observation) * scale * 1.7, 9), unit))
                    assay_index += 1
                assays.append((f"A{assay_index:04d}", sample_id, "RELEASED",
                               "QUANTIFIED" if observation >= limit else "BLOQ",
                               round(max(float(observation), limit) * scale, 9), unit))
    rng.shuffle(pumps)
    rng.shuffle(assays)
    _write_csv(destination / "cohorts.csv", "participant block split", cohorts)
    _write_csv(destination / "dose_orders.csv",
               "dose_id participant prescribed_amount amount_unit scheduled_start_h scheduled_duration_h", orders)
    _write_csv(destination / "pump_records.csv", "dose_id status actual_start_h actual_end_h delivered_amount amount_unit", pumps)
    _write_csv(destination / "collections.csv", "sample_id participant scheduled_h actual_h time_status", collections)
    _write_csv(destination / "assay_results.csv", "result_id sample_id release_status result_type reported_value unit", assays)
    _write_csv(destination / "proposed_infusions.csv", "regimen status start_h end_h amount amount_unit",
               _PROSPECTIVE_INPUT)
    _write_csv(destination / "forecast_queries.csv", "query_id regimen measure start_h end_h", _QUERIES)
    (destination / "prompt.md").write_text(_PROMPT, encoding="utf-8")


def _arranged_doses(public):
    orders = {row["dose_id"]: row for row in _read_csv(public, "dose_orders")}
    histories, dispositions = {}, []
    for row in _read_csv(public, "pump_records"):
        dose_id, status = row["dose_id"], row["status"]
        start = end = dose = None
        if status == "GIVEN":
            start, end = float(row["actual_start_h"]), float(row["actual_end_h"])
            dose = _mass_mg(row["delivered_amount"], row["amount_unit"])
            participant = orders[dose_id]["participant"]
            histories.setdefault(participant, []).append((start, end, dose / (end - start)))
        dispositions.append(dict(dose_id=dose_id, status=status, actual_start_h=start,
                                 actual_end_h=end, actual_dose_mg=dose))
    for doses in histories.values():
        doses.sort()
    return histories, dispositions


def _arranged_samples(public, histories):
    cohorts = {row["participant"]: row for row in _read_csv(public, "cohorts")}
    released = {row["sample_id"]: row for row in _read_csv(public, "assay_results")
                if row["release_status"] == "RELEASED"}
    audit, eligible = [], []
    for row in _read_csv(public, "collections"):
        participant, sample_id = row["participant"], row["sample_id"]
        cohort, assay = cohorts[participant], released[sample_id]
        time = float(row["actual_h"]) if row["time_status"] == "VERIFIED" else None
        concentration = None
        if assay["result_type"] == "QUANTIFIED":
            concentration = _concentration_mg_l(assay["reported_value"], assay["unit"])
        if time is None:
            status = "UNVERIFIED_TIME"
        elif concentration is None:
            status = "BLOQ"
        else:
            status = "ELIGIBLE"
            doses = histories[participant]
            latest = max(dose for dose in doses if dose[0] <= time)
            from_end = time - latest[1]
            phase = "EARLY" if 0 <= from_end <= 1.5 else "LATE" if from_end >= 6 else None
            eligible.append((cohort["split"], cohort["block"], time, concentration, doses, phase))
        audit.append(dict(sample_id=sample_id, split=cohort["split"], disposition=status,
                          collection_h=time, concentration_mg_l=concentration))
    return audit, eligible


def _rmse(residual):
    return float(np.sqrt(np.mean(residual ** 2)))


def _fit(model, residual):
    lower, upper = [0.25, 5, 0.10, 5], [12, 100, 20, 130]
    starts = (
        (2.5, 28, 4, 30), (0.7, 10, 0.2, 100), (5, 65, 1, 12),
        (9, 12, 15, 70), (3, 30, 0.3, 9), (2.6, 35, 0.11, 129),
        (2.3, 20, 12, 6), (1, 50, 6, 50), (3, 30, 4, 8),
    )
    p = 2 if model == "ONE_COMP" else 4
    attempts = [least_squares(lambda log_params: residual(np.exp(log_params)),
                             np.log(start[:p]), bounds=(np.log(lower[:p]), np.log(upper[:p])),
                             ftol=1e-12, xtol=1e-12, gtol=1e-12)
                for start in starts]
    optimum = min((attempt for attempt in attempts if attempt.success), key=lambda attempt: attempt.cost)
    return np.exp(optimum.x)


def _predict(public, model, params):
    prospective = _read_csv(public, "proposed_infusions")
    output = []
    for query in _read_csv(public, "forecast_queries"):
        regimen = [row for row in prospective if row["regimen"] == query["regimen"]]
        end = float(query["end_h"])
        missing = any(row["status"] == "UNCONFIRMED" and float(row["start_h"]) <= end
                      for row in regimen)
        if missing:
            output.append(dict(query_id=query["query_id"], status="INSUFFICIENT_INPUT",
                               model=None, value=None))
            continue
        doses = []
        for row in regimen:
            if row["status"] == "GIVEN":
                start, stop = float(row["start_h"]), float(row["end_h"])
                dose = _mass_mg(row["amount"], row["amount_unit"])
                doses.append((start, stop, dose / (stop - start)))
        if query["measure"] == "AUC":
            times = np.array([float(query["start_h"]), end])
            cumulative = _linpk(params, times, _history_array([doses] * 2), integrated=True)
            value = cumulative[1] - cumulative[0]
        else:
            value = _linpk(params, np.array([end]), _history_array([doses]))[0]
        output.append(dict(query_id=query["query_id"], status="PREDICTED", model=model, value=float(value)))
    return output


def reference(public: Path) -> dict:
    """Build the complete reference solely from records visible to the solver."""
    public = Path(public)
    histories, administrations = _arranged_doses(public)
    samples, eligible = _arranged_samples(public, histories)
    splits, blocks, times, concentrations, doses, phase = map(list, zip(*eligible))
    is_train = np.array(splits) == "TRAIN"
    blocks = np.array(blocks)
    phase = np.array(phase)
    times = np.array(times)
    log_concentrations = np.log(concentrations)
    dose_array = _history_array(doses)
    validation_blocks = sorted(set(blocks[~is_train].tolist()))
    fits, validation, diagnostics, parameters = [], [], [], {}
    errors = {}
    for model in ("ONE_COMP", "TWO_COMP"):
        def train_residual(params):
            return log_concentrations[is_train] - np.log(_linpk(params, times[is_train], dose_array[is_train]))

        params = _fit(model, train_residual)
        parameters[model] = params
        residuals = log_concentrations - np.log(_linpk(params, times, dose_array))
        train = residuals[is_train]
        cl, vc = (float(value) for value in params[:2])
        q, vp = (float(value) for value in params[2:]) if len(params) == 4 else (None, None)
        fits.append(dict(model=model, cl_l_h=cl, vc_l=vc, q_l_h=q, vp_l=vp, n=len(train),
                         log_rmse=_rmse(train), aic=float(len(train) * np.log(np.mean(train ** 2)) + 2 * len(params))))
        for block in [*validation_blocks, "POOLED"]:
            group = residuals[~is_train] if block == "POOLED" else residuals[~is_train & (blocks == block)]
            errors[model, block] = _rmse(group)
            validation.append(dict(model=model, block=block, n=len(group), log_rmse=errors[model, block],
                                   mean_log_residual=float(np.mean(group))))
        for label in ("EARLY", "LATE"):
            group = residuals[is_train & (phase == label)]
            diagnostics.append(dict(model=model, phase=label, n=len(group), mean_log_residual=float(np.mean(group))))
    pooled_one = errors["ONE_COMP", "POOLED"]
    improvement = pooled_one - errors["TWO_COMP", "POOLED"]
    supports_two = improvement >= max(0.020, 0.15 * pooled_one) and all(
        errors["TWO_COMP", block] <= errors["ONE_COMP", block] for block in validation_blocks
    )
    selected, reason = ("TWO_COMP", "VALIDATION_GAIN") if supports_two else ("ONE_COMP", "PARSIMONY")
    return {
        "administrations": administrations,
        "samples": samples,
        "fits": fits,
        "validation": validation,
        "phase_residuals": diagnostics,
        "selection": [dict(selected_model=selected, reason=reason, pooled_rmse_improvement=improvement)],
        "forecasts": _predict(public, selected, parameters[selected]),
    }


def _integrate_prospective(params, doses, checkpoints):
    """Integrate an independent state-space implementation between dose events."""
    cl, vc = params[:2]
    k10, k12, k21 = cl / vc, 0.0, 0.0
    if len(params) == 4:
        q, vp = params[2:]
        k12, k21 = q / vc, q / vp
    last = max(checkpoints)
    events = {event for dose in doses for event in dose[:2] if event <= last}
    timeline = sorted({0, *events, *checkpoints})
    state = np.zeros(3)
    states = {0: state}
    for start, end in zip(timeline, timeline[1:]):
        infusion = sum(rate for onset, offset, rate in doses if onset <= start < offset)

        def derivatives(_, amounts):
            central, peripheral, _ = amounts
            transfer = k12 * central - k21 * peripheral
            return [infusion - k10 * central - transfer, transfer, central / vc]

        solution = solve_ivp(derivatives, (start, end), state, t_eval=[end], rtol=1e-10, atol=1e-12)
        if not solution.success:
            raise RuntimeError(solution.message)
        state = solution.y[:, -1]
        states[end] = state
    return states


def forecast_targets(case_id: str) -> dict:
    """Return evaluator-only prospective outcomes from independent integration."""
    params = _GENERATING_PARAMS[case_id]
    rng = np.random.default_rng({"IV_308": 565801, "IV_516": 131835}[case_id])
    observed = {}
    for query_id, regimen, measure, start, end in _QUERIES:
        records = [row for row in _PROSPECTIVE_INPUT if row[0] == regimen]
        if any(row[1] == "UNCONFIRMED" and row[2] <= end for row in records):
            continue
        doses = [(onset, offset, _mass_mg(dose, unit) / (offset - onset))
                 for _, status, onset, offset, dose, unit in records if status == "GIVEN"]
        checkpoints = [start, end] if measure == "AUC" else [end]
        states = _integrate_prospective(params, doses, checkpoints)
        if measure == "AUC":
            value = states[end][2] - states[start][2]
        else:
            value = states[end][0] / params[1] * np.exp(rng.normal(0, 0.027))
        observed[query_id] = float(value)
    return {"table": "forecasts", "key": "query_id", "prediction": "value", "scale": "log", "observed": observed}
