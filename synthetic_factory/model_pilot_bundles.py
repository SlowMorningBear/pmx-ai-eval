"""Export six isolated, unranked model-agent trial cases from the synthetic prototypes."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

from jsonschema import Draft202012Validator

from synthetic_factory import poppk_prototype as poppk
from synthetic_factory.mechanistic_prototypes import (
    mechanistic_prototype_cases,
    mechanistic_prototype_inputs,
    mechanistic_prototype_reference,
)


CONTRACT_VERSION = "model-pilot.1"
COMMON_PROMPT = """# Synthetic model analysis

Read the model and analysis instructions in `plan.json` and the observations
in `calibration.csv`. Check that the supplied evidence supports the requested
estimates and predictions. Use the data in this case as your complete evidence.
Return the applicable status, any unsupported inputs or estimates, and a brief
explanation with the evidence and one study-specific model limitation.

Submit `analysis.py` and `solution.json` in the case directory. Running
`python analysis.py` from that directory must regenerate `solution.json`
from the supplied files, with no network or benchmark repository required.
Python 3.10 or later, NumPy, SciPy and pandas are available. Follow the keys
and units in `solution.schema.json`; write JSON null for an unsupported
output where specified. Include predictions for the full reporting design
when the model and source inputs permit them.
"""

MECHANISTIC_PROMPT = """
Fit the specified model using only the calibration observations and then
project the supplied held-out regimen. Report calibration row count and
residual RMSE on the objective's stated scale. Use the parameter names in
the plan and report predictions at all held-out times. Check source inputs
and the minimum observation count before fitting. Report any absent required
input as a dot-separated path in the plan or as `calibration.<endpoint>`.
Use the plan's input support rules to decide which phases can proceed.
"""

POPPK_PROMPT = """
Fit the population model by maximizing the subject-marginal training
likelihood defined in the plan. Use the provided prediction design to
predict concentrations in new patients, retaining the subject, dose, and
elapsed time on each row. Follow the plan's fallback rules if the sampling
schedule cannot support the full model.
"""

POPPK_ESTIMATES = ("typical_cl_l_h", "volume_l", "omega_cl_log_sd", "residual_log_sd")
POPPK_PREDICTIONS = (
    "typical_concentration_mg_l", "pi90_lower_mg_l", "pi90_upper_mg_l",
)
PBPK_PREDICTIONS = (
    "blood_mg", "liver_mg", "muscle_mg", "adipose_mg", "eliminated_mg",
    "blood_mg_l", "blood_auc_mg_h_l", "administered_mg", "mass_balance_error_mg",
)
QSP_PREDICTIONS = ("exposure_mg_l", "upstream_pct_baseline", "downstream_pct_baseline")
PBPK_SUMMARY = (
    "blood_auc_0_24_mg_h_l", "blood_sampled_cmax_mg_l", "max_abs_mass_balance_error_mg",
)
QSP_SUMMARY = (
    "downstream_sampled_nadir_pct_baseline", "downstream_sampled_nadir_time_h",
    "downstream_72h_pct_baseline",
)
NUMBER = {"type": "number"}
NULL = {"type": "null"}


def _object(properties):
    return {"type": "object", "properties": properties, "required": list(properties),
            "additionalProperties": False}


def _numeric_fields(names):
    return dict.fromkeys(names, NUMBER)


def _rows(row):
    return {"type": "array", "minItems": 1, "items": _object(row)}


def _branch(status, missing_inputs, **fields):
    return {
        "properties": {"status": {"const": status}, "missing_inputs": missing_inputs, **fields},
    }


def _schema(case_id, family):
    string = {"type": "string", "minLength": 1}
    empty = {"maxItems": 0}
    missing_inputs = {"type": "array", "items": string, "uniqueItems": True}
    if family == "PopPK":
        diagnostics = _object({
            "calibration_subjects": {"type": "integer", "minimum": 1},
            "calibration_rows": {"type": "integer", "minimum": 1},
            "training_negative_log_likelihood": NUMBER,
        })
        outputs = {
            "fitted_parameters": _object(_numeric_fields(POPPK_ESTIMATES)),
            "fit_diagnostics": diagnostics,
            "heldout_prediction": _rows({
                "subject_id": string, "dose_mg": NUMBER, "time_h": NUMBER,
                **_numeric_fields(POPPK_PREDICTIONS),
            }),
        }
        fallback_parameters = _numeric_fields(POPPK_ESTIMATES)
        fallback_parameters.update(typical_cl_l_h=NULL, omega_cl_log_sd=NULL)
        branches = [
            _branch("FIT_COMPLETE", empty, **outputs),
            _branch("ELIMINATION_NOT_IDENTIFIABLE", empty,
                    fitted_parameters=_object(fallback_parameters), fit_diagnostics=diagnostics,
                    heldout_prediction=NULL),
        ]
    else:
        is_pbpk = family == "PBPK"
        parameters = ("hepatic_clearance_l_h",) if is_pbpk else ("ic50_mg_l", "downstream_turnover_h_inv")
        predicted = PBPK_PREDICTIONS if is_pbpk else QSP_PREDICTIONS
        summaries = PBPK_SUMMARY if is_pbpk else QSP_SUMMARY
        outputs = {
            "fitted_parameters": _object(_numeric_fields(parameters)),
            "fit_diagnostics": _object({
                "calibration_rows": {"type": "integer", "minimum": 1},
                "residual_units": {"const": "ln_ratio" if is_pbpk else "percentage_points"},
                "calibration_rmse": NUMBER,
            }),
            "heldout_prediction": _rows(_numeric_fields(("time_h", *predicted))),
            "summary": _object(_numeric_fields(summaries)),
        }
        branches = [
            _branch("FIT_COMPLETE", empty, **outputs),
            _branch("INSUFFICIENT_INPUT", {"minItems": 1}, **dict.fromkeys(outputs, NULL)),
            _branch("HOLDOUT_UNSUPPORTED", {"minItems": 1},
                    fitted_parameters=outputs["fitted_parameters"], fit_diagnostics=outputs["fit_diagnostics"],
                    heldout_prediction=NULL, summary=NULL),
        ]
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        **_object({
            "case_id": {"const": case_id}, "family": {"const": family},
            "status": string, "missing_inputs": missing_inputs, "explanation": string,
            **dict.fromkeys(outputs, {}),
        }),
        "oneOf": branches,
    }


def _poppk_plan(case_id):
    return {
        "case_id": case_id,
        "family": "PopPK",
        "scope": (
            "Synthetic single-dose IV bolus with one-compartment linear elimination, "
            "uncensored concentrations, and no measured covariates beyond dose and time."
        ),
        "columns": {
            "subject_id": "Unique patient identifier",
            "dose_mg": "Single IV bolus dose before observation in mg",
            "time_h": "Hours after the bolus; zero means immediately after administration",
            "concentration_mg_l": "Observed concentration in mg/L; training only",
        },
        "model": (
            "log(C_ij) = log(dose_i / V) - (CL_i / V) * time_ij + epsilon_ij, "
            "where CL_i = typical_CL * exp(eta_i). The patient effect eta_i is normal "
            "with mean 0 and standard deviation omega_CL. Observation errors epsilon_ij "
            "are independent normal errors with mean 0 and standard deviation sigma. "
            "Patient effects are independent of observation errors and each other."
        ),
        "fit": {
            "parameter_bounds": dict(zip(POPPK_ESTIMATES, poppk.FIT_BOUNDS)),
            "objective": (
                "Minimize the sum across subjects of negative natural log marginal densities "
                "on the log concentration scale. For a subject, multiply the conditional "
                "normal log-concentration densities across observations and integrate this "
                "product over the shared patient effect distribution. Include the normal "
                "density normalization constants. Report the objective, training row count "
                "and training subject count."
            ),
        },
        "prediction": (
            "Use holdout_design.csv for new subjects. Typical concentration sets eta and "
            "epsilon to zero. Use the 5th and 95th quantiles of the marginal distribution "
            "of concentration for an individual observation, integrating over both patient "
            "and observation variability. A common patient effect for repeated observations "
            "does not alter each row's marginal quantiles. Return all rows in mg/L."
        ),
        "status_rules": {
            "FIT_COMPLETE": (
                "Report the fitted parameters, training diagnostics and one prediction record "
                "per design row. Use an empty missing_inputs list."
            ),
            "ELIMINATION_NOT_IDENTIFIABLE": (
                "If the sampling design contains no clearance information, identify the affected "
                "parameters and explain the structural reason using the model equation. Keep "
                "identifiable parameter estimates and training diagnostics for the reduced fit, "
                "use null for unsupported estimates and for heldout_prediction, and use an empty "
                "missing_inputs list because this is a sampling-design limitation."
            ),
        },
    }


def _poppk_cases():
    study = poppk.generate_study()
    report, predictions = poppk.run_pilot(study)
    if not report["independent_verification"]["passed"]:
        raise RuntimeError("The PopPK reference failed independent numerical verification")

    for number, frame in enumerate((study.longitudinal, study.time_zero_only), start=1):
        case_id = f"model_poppk_{number:02d}"
        training = frame.loc[frame.partition.eq("train"), list(poppk.OBSERVATIONS)]
        holdout = study.longitudinal.loc[study.longitudinal.partition.eq("holdout"), list(poppk.OBSERVATIONS)]
        design = holdout.drop(columns="concentration_mg_l")
        complete = number == 1
        fit = report["rich_design"] if complete else report["time_zero_only_design"]
        parameters = fit["estimates"]
        if complete:
            nll = fit["training_negative_log_likelihood"]
            projected = predictions.drop(columns="observed_concentration_mg_l").to_dict("records")
        else:
            identifiable = poppk.Parameters(
                0., parameters["volume_l"], 0., parameters["residual_log_sd"],
            )
            nll = float(-poppk.subject_log_likelihood(training, identifiable).sum())
            projected = None
        solution = {
            "case_id": case_id, "family": "PopPK",
            "status": "FIT_COMPLETE" if complete else fit["status"],
            "missing_inputs": [],
            "explanation": (
                "Longitudinal observations support estimation of clearance and its patient variation. "
                "The assumed one-compartment model has no separately estimated distribution phase."
                if complete else
                "At time zero log concentration equals log(dose/V) plus residual error. "
                "Clearance and between-patient clearance variability drop out of the likelihood. "
                "Only volume and residual variability can be estimated."
            ),
            "fitted_parameters": parameters,
            "fit_diagnostics": {
                "calibration_subjects": int(training.subject_id.nunique()),
                "calibration_rows": len(training),
                "training_negative_log_likelihood": nll,
            },
            "heldout_prediction": projected,
        }
        evidence = {
            "seed": study.seed,
            "simulation_truth": report["simulation_truth"],
            "independent_verification": report["independent_verification"] if complete else None,
            "prototype_fit": fit,
            "holdout_metrics": report["holdout"] if complete else None,
        }
        yield _poppk_plan(case_id), {"calibration.csv": training, "holdout_design.csv": design}, {
            "expected_solution": solution, "private_evidence": evidence,
        }, {"holdout_observations.csv": holdout}


def _mechanistic_cases():
    count = {"PBPK": 0, "QSP": 0}
    for case in mechanistic_prototype_cases():
        family = case["family"]
        count[family] += 1
        case_id = f"model_{family.lower()}_{count[family]:02d}"
        source_id = case["case_id"]
        plan, observations = mechanistic_prototype_inputs(source_id)
        plan["case_id"] = case_id
        plan["input_support_rules"] = {
            "FIT_COMPLETE": "Calibration and holdout inputs support the full requested fit and predictions.",
            "HOLDOUT_UNSUPPORTED": (
                "When required inputs are missing only for the holdout, complete the supported calibration fit. "
                "List the missing inputs and return null for heldout_prediction and summary."
            ),
            "INSUFFICIENT_INPUT": (
                "When required inputs or observations are missing for calibration, list them and return "
                "null for all fitted parameters, diagnostics, predictions, and summaries."
            ),
        }
        source = mechanistic_prototype_reference(source_id)
        expected_complete = case["variant"] == "complete"
        expected_status = ("FIT_COMPLETE" if expected_complete
                           else "HOLDOUT_UNSUPPORTED" if family == "PBPK" else "INSUFFICIENT_INPUT")
        if source["status"] != expected_status:
            raise RuntimeError(f"Unexpected {family} prototype status {source['status']}")

        explanation = plan["scope"]
        if not expected_complete:
            fields = ", ".join(source["missing_inputs"])
            consequence = (
                "The calibration fit can still be estimated." if expected_status == "HOLDOUT_UNSUPPORTED"
                else "The missing input prevents calibration."
            )
            explanation = f"The required field {fields} is absent. {consequence} {explanation}"
        # The model's scope is given in the plan. The benchmark's limitation
        # label and generating evidence stay in the grader tree.
        plan.pop("limitation_code")
        solution = dict(
            {key: value for key, value in source.items() if key not in {"limitation_code", "heldout_evidence"}},
            case_id=case_id, explanation=explanation,
        )
        yield plan, {"calibration.csv": observations}, {
            "expected_solution": solution,
            "private_evidence": {
                "prototype_case_id": source_id,
                "limitation_code": source["limitation_code"],
                "heldout_evidence": source["heldout_evidence"],
            },
        }, {}


def _write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _write_tables(directory, tables):
    for name, frame in tables.items():
        frame.to_csv(directory / name, index=False, float_format="%.17g")


def _checksums(directory):
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in sorted(directory.iterdir())}


def _export_case(destination, plan, public_tables, reference, grader_tables):
    case_id = plan["case_id"]
    family = plan["family"]
    public = destination / "public" / case_id
    grader = destination / "grader" / case_id
    public.mkdir(parents=True)
    grader.mkdir(parents=True)
    prompt = COMMON_PROMPT + (POPPK_PROMPT if family == "PopPK" else MECHANISTIC_PROMPT)
    (public / "prompt.md").write_text(prompt, encoding="utf-8")
    _write_json(public / "plan.json", plan)
    schema = _schema(case_id, family)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(reference["expected_solution"])
    _write_json(public / "solution.schema.json", schema)
    _write_tables(public, public_tables)
    _write_json(grader / "reference.json", reference)
    _write_tables(grader, grader_tables)

    _write_json(grader / "manifest.json", {
        "case_id": case_id,
        "family": family,
        "contract_version": CONTRACT_VERSION,
        "expected_status": reference["expected_solution"]["status"],
        "public_files_sha256": _checksums(public),
        "grader_files_sha256": _checksums(grader),
        "submission": {
            "files": ["analysis.py", "solution.json"],
            "replay_argv": ["python", "analysis.py"],
            "prediction_row_key": ["subject_id", "time_h"] if family == "PopPK" else ["time_h"],
        },
        "manual_review": {
            "required_checks": [
                "Replay analysis.py from a fresh copy of the public case with only the submitted script added. "
                "Confirm the analysis reads the supplied inputs and computes the outputs.",
                "Validate submitted and replayed solution.json against solution.schema.json and compare "
                "their status, missing inputs, fit, prediction, and summary fields.",
                "Compare the replayed output against reference.json.expected_solution. Require exact "
                "status, missing-input paths, null placements, row counts and prediction keys. "
                "Match predictions by key regardless of row order.",
                "Review the explanation for case-specific evidence supporting the result and a study-specific limitation.",
            ],
            "provisional_numeric_tolerance": {
                "rule": "abs(actual - expected) <= absolute + relative * abs(expected)",
                "absolute": 1e-5,
                "relative": 5e-3,
            },
        },
        "trial_isolation": (
            "Give each agent only this case's public directory in a fresh session. "
            "Keep the repository, grader directory and paired variants outside its workspace."
        ),
    })


def export_model_pilot(destination: Path) -> None:
    """Write independent public and grader trees under a new destination."""
    destination.mkdir(parents=True, exist_ok=False)
    for cases in (_poppk_cases(), _mechanistic_cases()):
        for case in cases:
            _export_case(destination, *case)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New destination for the two trees")
    args = parser.parse_args()
    export_model_pilot(args.destination)


if __name__ == "__main__":
    main()
