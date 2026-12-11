"""Separate synthetic, single-dose oral population PK substudies for release D2 cases."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.optimize import minimize
from scipy.special import log_ndtr, logsumexp, ndtr, roots_legendre


_POPPK_CASES = {
    "d2_tiera_036": ("poppk_1cpt_covariate", "A"),
    "d2_tiera_037": ("poppk_2cpt_absorption_lag", "A"),
    "d2_tierb_046": ("poppk_1cpt_covariate", "B"),
    "d2_tierb_047": ("poppk_2cpt_absorption_lag", "B"),
    "d2_tierc_052": ("poppk_2cpt_absorption_lag", "C"),
    "d2_tierc_056": ("poppk_1cpt_covariate", "C"),
}
_POPPK_FILES = ("poppk_subjects.csv", "poppk_samples.csv", "poppk_adjudication.csv")
_POPPK_UNITS = {
    "dose": {"mg": 1., "ug": .001},
    "elapsed": {"h": 1., "min": 1. / 60.},
    "concentration": {"mg/L": 1., "ng/mL": .001, "ug/L": .001},
    "weight": {"kg": 1., "g": .001},
    "renal": {"mL/min": 1., "L/h": 1000. / 60.},
}
_POPPK_COMMON = (
    ("cl_over_f_l_h", 2.5, 13., 5., 8., "log"),
    ("ka_h_inv", .45, 3., 1., 1.7, "log"),
    ("eta_cl_log_sd", .07, .58, .18, .35, "log"),
    ("residual_log_sd", .045, .35, .1, .18, "log"),
)
_POPPK_COVARIATE = (
    ("v_over_f_l", 15., 80., 34., 48., "log"),
    ("weight_exponent", -.35, 1.65, .6, 1., "identity"),
    ("renal_exponent", -.35, 1.45, .55, .2, "identity"),
)
_POPPK_LAG = (
    ("vc_over_f_l", 10., 45., 20., 32., "log"),
    ("q_over_f_l_h", 2., 14., 3., 9., "log"),
    ("lag_h", .18, .85, .29, .59, "log"),
)
_POPPK_PARAMETERS = (
    "cl_over_f_l_h", "v_over_f_l", "vc_over_f_l", "vp_over_f_l", "q_over_f_l_h",
    "ka_h_inv", "lag_h", "weight_exponent", "renal_exponent", "eta_cl_log_sd", "residual_log_sd",
)
_POPPK_LOG_NORMALIZER = .5 * np.log(2. * np.pi)
_POPPK_NOISE_FLOOR = 1e-8


def _poppk_is_covariate(plan):
    return plan["family"] == "poppk_1cpt_covariate"


def _poppk_plan(family, tier):
    covariate = family == "poppk_1cpt_covariate"
    specs = _POPPK_COMMON + (_POPPK_COVARIATE if covariate else _POPPK_LAG)
    unit_text = [
        f"{quantity}: " + ", ".join(f"{code} × {scale:.12g}" for code, scale in conversions.items())
        for quantity, conversions in _POPPK_UNITS.items()
    ]
    numeric = {"type": ["number", "null"]}
    string = {"type": "string"}
    sections = {
        "model_scope": {
            "keys": ["scenario", "item"],
            "properties": {"scenario": string, "item": string, "code": string, "count": {"type": ["integer", "null"]}},
            "exact": True,
            "allow_partial_for_null_fields": ["count"],
        },
        "model_fit": {
            "keys": ["scenario", "term"],
            "properties": {"scenario": string, "term": string, "estimate": numeric, "standard_error": numeric},
            "relative_tolerance": {"estimate": .035, "standard_error": .08},
            "absolute_tolerance": {"estimate": .001, "standard_error": .001},
        },
        "model_prediction": {
            "keys": ["scenario", "stratum", "metric"],
            "properties": {"scenario": string, "stratum": string, "metric": string, "value": numeric},
            "relative_tolerance": {"value": .035},
            "absolute_tolerance": {"value": .002},
        },
    }
    structural = (
        "Use apparent parameters for the one-compartment oral model with first-order input. "
        "CL_i/F = (CL/F) × (weight_i/70 kg)^weight_exponent × "
        "(renal_i/90 mL/min)^renal_exponent × exp(eta_i). V_i/F = V/F × weight_i/70 kg. "
        "For elapsed time t > 0, C_i = dose_i/(V_i/F) × ka × "
        "(exp(-ke × t) - exp(-ka × t))/(ka - ke), with ke = (CL_i/F)/(V_i/F). "
        "Use the continuous limit at ka = ke."
        if covariate else
        "Use apparent parameters for the two-compartment oral model with first-order input and lag. "
        "CL_i/F = (CL/F) × exp(eta_i). k10 = (CL_i/F)/(Vc/F), k12 = (Q/F)/(Vc/F), "
        "and k21 = (Q/F)/(Vp/F). Fix Vp/F at 29 L by design. "
        "Let alpha > beta be the roots of x^2 - (k10 + k12 + k21)x + k10 × k21 = 0, "
        "a = (alpha - k21)/(alpha - beta), and tau = max(0, t - lag). "
        "C_i = dose_i/(Vc/F) × [a × B(alpha,tau) + (1-a) × B(beta,tau)], "
        "where B(k,tau) = ka × (exp(-k × tau) - exp(-ka × tau))/(ka-k), with its continuous limit at ka = k. "
        "This equals zero before or at the absorption lag."
    )
    return {
        "family": family,
        "tier": tier,
        "source_files": list(_POPPK_FILES),
        "model_sections": sections,
        "analysis": {
            "scenarios": ["primary", "alternate"] if tier == "C" else ["primary"],
            "parameters": {
                name: {"bounds": [low, high], "starts": [first, second], "scale": scale}
                for name, low, high, first, second, scale in specs
            },
            "reported_parameters": list(_POPPK_PARAMETERS),
            "fixed_parameters": {} if covariate else {"vp_over_f_l": 29.},
            "assay_floor_mg_l": _POPPK_NOISE_FLOOR,
            "training_support": {
                "minimum_subjects": 12, "minimum_samples_per_subject": 3, "minimum_quantifiable_per_subject": 2,
                "maximum_early_time_h": 1., "minimum_late_time_h": 9., "minimum_subjects_per_window": 6,
                "minimum_log_covariate_sd": .08,
            },
            "prediction_strata": (["all", "early", "middle", "late", "renal_below_90", "renal_at_least_90"]
                                  if covariate else ["all", "early", "middle", "late"]),
            "prediction_window_breaks_h": [1., 5.],
            "units": _POPPK_UNITS,
            "integration": {"eta_bounds": [-2.4, 2.4], "posterior_grid_nodes": 41,
                            "fit_nodes": 36, "refine_nodes": 56, "prediction_nodes": 144,
                            "validation_eta_sd_bounds": [-12., 12.], "maximum_loglik_error": .002},
            "reporting": {
                "model_scope": {
                    "sample:<sample_id>": "EXCLUDED_<ledger reason> or MISSING_ASSAY_RESULT",
                    "clock:<sample_id>": "APPLIED_PRIMARY_CLOCK, APPLIED_ALTERNATE_CLOCK, or CLOCK_WITHOUT_ELIGIBLE_ASSAY_RESULT",
                    "subject:<subject_id>": "EXCLUDED_MISSING_REQUIRED_COVARIATE or EXCLUDED_INSUFFICIENT_ELIGIBLE_SAMPLES",
                    "support:training_subjects": "SUPPORTED or INSUFFICIENT with the training subject count",
                    "support:early_quantifiable_subjects": "SUPPORTED or INSUFFICIENT with distinct training subjects with early Q samples",
                    "support:late_quantifiable_subjects": "SUPPORTED or INSUFFICIENT with distinct training subjects with late Q samples",
                    "support:early_censored_subjects": "Lag family only. SUPPORTED or INSUFFICIENT with distinct training subjects with early BLQ samples",
                    "support:covariate_design": "Covariate family only. SUPPORTED or INSUFFICIENT from centered log covariate rank and SD",
                    "fit_status": "MODEL_FITTED, INSUFFICIENT_TRAINING_DESIGN, OPTIMIZATION_FAILED, or QUADRATURE_CHECK_FAILED",
                    "observed_information": "INTERIOR_POSITIVE_INFORMATION, AT_PARAMETER_BOUND, INFORMATION_NOT_POSITIVE_DEFINITE, or NOT_AVAILABLE",
                    "training_samples": "TRAINING_SAMPLES with count",
                    "training_blq_samples": "TRAINING_BLQ_SAMPLES with count",
                    "bioavailability": "APPARENT_ORAL_PARAMETERS_ONLY",
                    "random_effects": "CLEARANCE_RANDOM_EFFECT_ONLY",
                    "parameter:<name>": "OUTSIDE_DECLARED_MODEL, FIXED_BY_DESIGN, ESTIMATED, or ESTIMATE_UNAVAILABLE",
                    "prediction:<stratum>:subjects": "HOLDOUT_SUBJECTS with distinct subject count",
                    "prediction:<stratum>:samples": "HOLDOUT_SAMPLES with count",
                },
                "model_fit": {
                    "terms": [*list(_POPPK_PARAMETERS), *list(_POPPK_DIAGNOSTICS)],
                    "diagnostics": "Use estimate for diagnostic values and null for their standard errors. "
                                   "Start-specific scores evaluate each fitted start at the final quadrature accuracy. "
                                   "Compute the information condition number on the fitting scales. "
                                   "The log-scale negative log likelihood may take negative values.",
                },
                "model_prediction": {
                    "sample:<sample_id>": ["population_mean_mg_l", "probability_blq"],
                    "<stratum>": ["mean_subject_negative_log_likelihood", "mean_subject_log_rmse",
                                  "mean_predicted_blq_fraction", "observed_blq_fraction"],
                },
                "null_counts": "Use null for count unless the scope item requests a count.",
            },
        },
        "instructions": [
            "Fit this separate synthetic modeling substudy using only its poppk CSV files. "
            "Carry out the main case's exposure analysis on its own records.",
            "The subject register provides the split and single oral dose. The sample ledger records elapsed time "
            "and assay status (Q is quantifiable, BLQ is below the row-specific limit, and MISSING is unavailable). "
            "Concentration and LLOQ share the row's concentration unit. Normalize values into mg, h, mg/L, kg and "
            "mL/min as follows. " + ", ".join(unit_text) + ".",
            "Apply documented EXCLUDE records before likelihood eligibility checks. For each CLOCK record, "
            "replace the raw elapsed time with the stated scenario's elapsed hours. "
            "Use complete weight and renal values for the covariate model. "
            "Require at least three eligible samples including two quantifiable samples per training subject. "
            "Holdout subjects need at least one eligible sample. Identify excluded subjects, "
            "missing/excluded observations and every CLOCK decision by its source ID.",
            structural,
            "One shared individual random effect eta_i is normal with mean zero and SD eta_cl_log_sd. "
            "Independent observation errors are normal on the natural-log mg/L scale with SD residual_log_sd. "
            "Use log(C_i + assay_floor_mg_l) as the conditional mean on that scale. "
            "A quantifiable concentration contributes its log-scale normal density. "
            "A BLQ sample contributes the normal probability below log(LLOQ). "
            "Integrate the product of a subject's conditional contributions against the normal random-effect "
            "density before summing subject log likelihoods. Fit training subjects only.",
            "Check sample-count, early/late coverage and covariate spread/rank against training_support. "
            "When support fails, report the insufficiency and return null estimates for free parameters. "
            "Bioavailability, other random effects and random-effect correlations fall outside this design. "
            "A fixed structural parameter has its declared value and a null standard error. "
            "An out-of-family parameter has a null estimate and a null standard error.",
            "Fit both declared starts within the public parameter bounds on the stated scales. "
            "Report each training negative log likelihood and the final optimum. "
            "Compute standard errors using inverse observed information in the fitted scales and the delta method "
            "when the solution is interior and the information is positive definite. "
            "Report the largest subject log-likelihood discrepancy with an independent adaptive integral "
            "over eta divided by its SD. When that error exceeds maximum_loglik_error, report quadrature "
            "failure and use null estimates for the free parameters. For the lag family report the estimated lag/Q correlation "
            "from observed information when supported.",
            "Predict new subjects from their dose, elapsed time and any model covariates by averaging "
            "over the fitted population random effect and integrating observation error. "
            "Use the resulting lognormal mixture mean in mg/L and its BLQ probability for each eligible "
            "holdout sample. Use holdout concentrations only for evaluation.",
            "Report subject and sample counts by prediction stratum. For each stratum, report mean "
            "marginal negative log likelihood per subject within that stratum, mean predicted and "
            "observed BLQ fractions, and mean subject log RMSE (first compute each subject's RMSE "
            "against the log population mean across its quantifiable observations). "
            "Early ends at 1 h, middle is greater than 1 h through 5 h, and late is greater than 5 h. "
            "For the covariate family also split at a renal function of 90 mL/min. "
            "Use null for metrics with no eligible denominator.",
            "Use the model output field conventions in analysis.reporting. All rows carry the scenario key.",
        ],
    }


def _poppk_oral_input(ka, rate, time):
    delta = np.abs(ka - rate)
    # The stable expression also preserves the limiting concentration when the rates coincide.
    with np.errstate(divide="ignore", invalid="ignore"):
        integral = -np.expm1(-delta * time) / delta
    return ka * np.exp(-np.minimum(ka, rate) * time) * np.where(delta == 0., time, integral)


def _poppk_concentration(parameters, dose, time, weight, renal, eta, covariate):
    clearance = parameters["cl_over_f_l_h"] * np.exp(eta)
    ka = parameters["ka_h_inv"]
    if covariate:
        weight_ratio = weight / 70.
        clearance = clearance * weight_ratio**parameters["weight_exponent"] * (renal / 90.)**parameters["renal_exponent"]
        volume = parameters["v_over_f_l"] * weight_ratio
        return dose / volume * _poppk_oral_input(ka, clearance / volume, time)
    vc, vp, q = (parameters[name] for name in ("vc_over_f_l", "vp_over_f_l", "q_over_f_l_h"))
    k10, k12, k21 = clearance / vc, q / vc, q / vp
    total = k10 + k12 + k21
    alpha = (total + np.sqrt(total**2 - 4. * k10 * k21)) / 2.
    beta = k10 * k21 / alpha
    fraction = (alpha - k21) / (alpha - beta)
    elapsed = np.maximum(0., time - parameters["lag_h"])
    return dose / vc * (
        fraction * _poppk_oral_input(ka, alpha, elapsed)
        + (1. - fraction) * _poppk_oral_input(ka, beta, elapsed)
    )


def build_poppk_substudy(task_id, tier):
    """Return a public model plan and original source tables for one designated D2 slot."""
    family, expected_tier = _POPPK_CASES[task_id]
    if tier != expected_tier:
        raise ValueError(f"{task_id} expects tier {expected_tier}")
    plan = _poppk_plan(family, tier)
    covariate = _poppk_is_covariate(plan)
    case = int(task_id[-3:])
    rng = np.random.default_rng(18071 + case * 109)
    n_subjects, n_holdout = 34, 8
    subject_ids = np.array([f"PK{case:03d}-{index + 1:03d}" for index in range(n_subjects)])
    partition = np.full(n_subjects, "train", dtype="<U7")
    partition[rng.permutation(n_subjects)[:n_holdout]] = "holdout"
    dose = rng.choice([75., 100., 125.], n_subjects)
    weight = np.round(rng.uniform(48., 111., n_subjects), 2)
    renal = np.round(rng.uniform(44., 137., n_subjects), 2)
    if covariate:
        times = np.array([.18, .38, .72, 1.25, 2.25, 4., 7., 11., 18., 28.])
        truth = dict(cl_over_f_l_h=6.3, v_over_f_l=38., ka_h_inv=1.24, weight_exponent=.72, renal_exponent=.47)
    else:
        times = np.array([.20, .38, .72, .95, 1.30, 1.9, 3., 5., 9., 16., 27., 40.])
        truth = dict(cl_over_f_l_h=5.8, vc_over_f_l=22., vp_over_f_l=29., q_over_f_l_h=5.8,
                     ka_h_inv=1.42, lag_h=.54)
    eta = rng.normal(0., .21, n_subjects)
    concentration = _poppk_concentration(truth, dose[:, None], times[None, :], weight[:, None],
                                         renal[:, None], eta[:, None], covariate)
    concentration = (concentration + _POPPK_NOISE_FLOOR) * np.exp(rng.normal(0., .105, concentration.shape))
    n_samples = len(times)
    lloq = (.045 + .01 * (np.arange(n_subjects) % 3))[:, None] * np.ones_like(concentration)
    blq = concentration < lloq
    subjects = pd.DataFrame({
        "subject_id": subject_ids, "partition": partition, "dose_value": dose, "dose_unit": "mg",
        "weight_value": weight, "weight_unit": "kg", "renal_value": renal, "renal_unit": "mL/min",
    })
    samples = pd.DataFrame({
        "sample_id": [f"{subject}-S{index + 1:02d}" for subject in subject_ids for index in range(n_samples)],
        "subject_id": np.repeat(subject_ids, n_samples), "elapsed_value": np.tile(times, n_subjects),
        "elapsed_unit": "h", "concentration_value": np.where(blq, np.nan, concentration).ravel(),
        "concentration_unit": "mg/L", "lloq_value": lloq.ravel(), "assay_status": np.where(blq, "BLQ", "Q").ravel(),
    })
    decisions = []
    if tier in {"B", "C"}:
        for quantity, unit, multiplier, step in (("dose", "ug", 1000., 5), ("weight", "g", 1000., 7),
                                                  ("renal", "L/h", .06, 9)):
            rows = subjects.index[::step]
            subjects.loc[rows, f"{quantity}_value"] *= multiplier
            subjects.loc[rows, f"{quantity}_unit"] = unit
        samples.loc[::7, "elapsed_value"] *= 60.
        samples.loc[::7, "elapsed_unit"] = "min"
        samples.loc[::5, ["concentration_value", "lloq_value"]] *= 1000.
        samples.loc[::5, "concentration_unit"] = "ng/mL"
        for index in np.arange(5, len(samples), 29 if tier == "B" else 19):
            samples.loc[index, ["assay_status", "concentration_value"]] = ["MISSING", np.nan]
        for index in (7, n_samples + 4, 4 * n_samples + 3):
            decisions.append((samples.at[index, "sample_id"], "EXCLUDE", "ASSAY_REVIEW_FAILURE", None, None))
        if covariate:
            first_train = np.flatnonzero(partition == "train")[0]
            subjects.loc[first_train, "renal_value"] = np.nan
            if tier == "C":
                first_holdout = np.flatnonzero(partition == "holdout")[0]
                subjects.loc[first_holdout, "weight_value"] = np.nan
    if tier == "C":
        for subject_index, sample_index, delta in ((3, 2, .10), (9, 1, .045), (15, 5, .16), (23, 8, .8)):
            index = subject_index * n_samples + sample_index
            elapsed = times[sample_index]
            decisions.append((samples.at[index, "sample_id"], "CLOCK", "TWO_DOCUMENTED_CLOCKS", elapsed, elapsed + delta))
    ledger = pd.DataFrame(decisions, columns=["sample_id", "action", "reason", "primary_elapsed_h", "alternate_elapsed_h"])
    return plan, dict(zip(_POPPK_FILES, (subjects, samples, ledger)))


def _poppk_normalize(frame, quantity, units, target, *, allow_missing=False):
    factors = frame[f"{quantity}_unit"].map(units[quantity])
    if factors.isna().any():
        raise ValueError(f"Unrecognized PopPK {quantity} unit")
    source = frame[f"{quantity}_value"]
    values = pd.to_numeric(source, errors="raise") * factors
    finite = np.isfinite(values)
    if ((~finite) & ~(source.isna() & allow_missing)).any():
        raise ValueError(f"Invalid numeric PopPK {quantity} value")
    frame[target] = values


def _poppk_prepare(plan, tables, scenario):
    subjects, samples, ledger = (tables[name].copy() for name in plan["source_files"])
    units = plan["analysis"]["units"]
    covariate = _poppk_is_covariate(plan)
    if subjects.subject_id.isna().any() or subjects.subject_id.duplicated().any():
        raise ValueError("The PopPK subject register must have unique nonempty identifiers")
    if samples.sample_id.isna().any() or samples.sample_id.duplicated().any():
        raise ValueError("The PopPK sample ledger must have unique nonempty identifiers")
    if not samples.subject_id.isin(subjects.subject_id).all() or not subjects.partition.isin(["train", "holdout"]).all():
        raise ValueError("Unknown PopPK subject or partition")
    if ledger.sample_id.duplicated().any() or not ledger.sample_id.isin(samples.sample_id).all():
        raise ValueError("PopPK decisions must map uniquely to known samples")
    if not ledger.action.isin(["EXCLUDE", "CLOCK"]).all() or ledger.reason.isna().any():
        raise ValueError("Invalid PopPK source decision")

    _poppk_normalize(subjects, "dose", units, "dose")
    _poppk_normalize(subjects, "weight", units, "weight", allow_missing=True)
    _poppk_normalize(subjects, "renal", units, "renal", allow_missing=True)
    if subjects[["dose", "weight", "renal"]].le(0.).any().any():
        raise ValueError("PopPK doses and recorded covariates must be positive")
    audit = []
    samples = samples.set_index("sample_id", drop=False)
    exclusions = ledger.loc[ledger.action.eq("EXCLUDE")]
    for row in exclusions.itertuples(index=False):
        audit.append((f"sample:{row.sample_id}", f"EXCLUDED_{row.reason}", None))
    samples = samples.drop(index=exclusions.sample_id)

    if not samples.assay_status.isin(["Q", "BLQ", "MISSING"]).all():
        raise ValueError("Invalid PopPK assay status")
    missing = samples.assay_status.eq("MISSING")
    for sample in samples.loc[missing, "sample_id"]:
        audit.append((f"sample:{sample}", "MISSING_ASSAY_RESULT", None))
    normalized = samples.loc[~missing].copy()
    _poppk_normalize(normalized, "elapsed", units, "time")
    _poppk_normalize(normalized, "concentration", units, "conc", allow_missing=True)
    lloq = pd.to_numeric(normalized.lloq_value, errors="raise") * normalized.concentration_unit.map(units["concentration"])
    if not np.isfinite(lloq).all() or lloq.le(0.).any() or normalized.time.lt(0.).any():
        raise ValueError("PopPK assay limits must be positive and elapsed times nonnegative")
    normalized["lloq"] = lloq
    normalized["blq"] = normalized.assay_status.eq("BLQ")
    if (normalized.blq & normalized.conc.notna()).any() or (
        ~normalized.blq & (normalized.conc.isna() | normalized.conc.le(0.) | normalized.conc.lt(lloq))
    ).any():
        raise ValueError("PopPK concentrations conflict with quantification status or LLOQ")
    clocks = ledger.loc[ledger.action.eq("CLOCK")]
    for row in clocks.itertuples(index=False):
        reconciled = getattr(row, f"{scenario}_elapsed_h")
        if not np.isfinite(reconciled) or reconciled < 0.:
            raise ValueError("PopPK reconciled elapsed hours must be finite and nonnegative")
        item = f"clock:{row.sample_id}"
        if row.sample_id in normalized.index:
            normalized.loc[row.sample_id, "time"] = reconciled
            audit.append((item, f"APPLIED_{scenario.upper()}_CLOCK", None))
        else:
            audit.append((item, "CLOCK_WITHOUT_ELIGIBLE_ASSAY_RESULT", None))

    needed = subjects[["weight", "renal"]].notna().all(axis=1) if covariate else pd.Series(True, index=subjects.index)
    eligible = normalized.merge(subjects.loc[needed, ["subject_id", "partition", "dose", "weight", "renal"]],
                                on="subject_id", how="inner", validate="many_to_one")
    if eligible.duplicated(["subject_id", "time"]).any():
        raise ValueError("PopPK likelihood expects distinct elapsed samples within a subject")
    grouped = eligible.groupby("subject_id", observed=True).blq
    count = subjects.subject_id.map(grouped.size()).fillna(0)
    quantifiable = subjects.subject_id.map(grouped.size() - grouped.sum()).fillna(0)
    support = plan["analysis"]["training_support"]
    training = subjects.partition.eq("train")
    sufficient = (
        training & count.ge(support["minimum_samples_per_subject"]) & quantifiable.ge(support["minimum_quantifiable_per_subject"])
    ) | (~training & count.gt(0))
    for subject, covariates_ok, samples_ok in zip(subjects.subject_id, needed, sufficient):
        if not covariates_ok or not samples_ok:
            code = "EXCLUDED_MISSING_REQUIRED_COVARIATE" if not covariates_ok else "EXCLUDED_INSUFFICIENT_ELIGIBLE_SAMPLES"
            audit.append((f"subject:{subject}", code, None))
    retained = eligible.loc[eligible.subject_id.isin(subjects.loc[needed & sufficient, "subject_id"])]
    return retained.sort_values(["subject_id", "time", "sample_id"]).reset_index(drop=True), audit


def _poppk_support(plan, train):
    thresholds = plan["analysis"]["training_support"]
    subjects = train.drop_duplicates("subject_id")
    n_subjects = len(subjects)
    quantifiable = train.loc[~train.blq]
    early = quantifiable.loc[quantifiable.time.le(thresholds["maximum_early_time_h"]), "subject_id"].nunique()
    late = quantifiable.loc[quantifiable.time.ge(thresholds["minimum_late_time_h"]), "subject_id"].nunique()
    requirements = [
        ("support:training_subjects", n_subjects, thresholds["minimum_subjects"]),
        ("support:early_quantifiable_subjects", early, thresholds["minimum_subjects_per_window"]),
        ("support:late_quantifiable_subjects", late, thresholds["minimum_subjects_per_window"]),
    ]
    rows = [(name, "SUPPORTED" if observed >= required else "INSUFFICIENT", int(observed))
            for name, observed, required in requirements]
    if _poppk_is_covariate(plan):
        design = np.log(subjects[["weight", "renal"]].to_numpy(dtype=float))
        centered = design - design.mean(axis=0) if n_subjects else design
        well_spread = bool(n_subjects and (centered.std(axis=0) >= thresholds["minimum_log_covariate_sd"]).all())
        full_rank = bool(n_subjects and np.linalg.matrix_rank(centered) == 2)
        rows.append(("support:covariate_design", "SUPPORTED" if well_spread and full_rank else "INSUFFICIENT", None))
    else:
        # Delayed absorption needs both sides of the onset represented in the training data.
        pre = train.loc[train.blq & train.time.le(thresholds["maximum_early_time_h"]), "subject_id"].nunique()
        rows.append(("support:early_censored_subjects",
                     "SUPPORTED" if pre >= thresholds["minimum_subjects_per_window"] else "INSUFFICIENT", int(pre)))
    return rows


def _poppk_profile_arrays(observations):
    groups = observations.groupby("subject_id", sort=False, observed=True)
    subjects = observations.drop_duplicates("subject_id")
    dose, weight, renal = (subjects[column].to_numpy()[:, None, None] for column in ("dose", "weight", "renal"))
    shape = (len(subjects), 1, int(groups.size().max()))
    slots = (groups.ngroup().to_numpy(), 0, groups.cumcount().to_numpy())
    elapsed, log_conc, log_limit = (np.zeros(shape) for _ in range(3))
    present, censored = (np.zeros(shape, dtype=bool) for _ in range(2))
    elapsed[slots] = observations.time
    log_conc[slots] = np.log(observations.conc.fillna(1.))
    log_limit[slots] = np.log(observations.lloq)
    censored[slots] = observations.blq
    present[slots] = True
    censored_subjects, censored_slots = np.nonzero(censored[:, 0, :])
    return dose, weight, renal, elapsed, log_conc, log_limit, censored_subjects, censored_slots, present


def _poppk_conditional(plan, profiles, parameters, eta):
    dose, weight, renal, elapsed, log_conc, log_limit, censored_subjects, censored_slots, present = profiles
    sigma = parameters["residual_log_sd"]
    concentration = _poppk_concentration(parameters, dose, elapsed, weight, renal, eta, _poppk_is_covariate(plan))
    mean = np.log(concentration + plan["analysis"]["assay_floor_mg_l"])
    log_density = -.5 * ((log_conc - mean) / sigma)**2 - np.log(sigma) - _POPPK_LOG_NORMALIZER
    if len(censored_subjects):
        censored_limit = log_limit[censored_subjects, 0, censored_slots][:, None]
        censored_mean = mean[censored_subjects, :, censored_slots]
        log_density[censored_subjects, :, censored_slots] = log_ndtr((censored_limit - censored_mean) / sigma)
    return np.where(present, log_density, 0.).sum(axis=-1)


def _poppk_nodes(plan, key):
    integration = plan["analysis"]["integration"]
    lower, upper = integration["eta_bounds"]
    nodes, weights = roots_legendre(integration[key])
    span = (upper - lower) / 2.
    return nodes * span + (upper + lower) / 2., np.log(weights * span)


def _poppk_log_effect_weights(parameters, nodes, log_weights):
    omega = parameters["eta_cl_log_sd"]
    return log_weights - .5 * (nodes / omega)**2 - np.log(omega) - _POPPK_LOG_NORMALIZER


def _poppk_marginal(plan, profiles, parameters, quadrature):
    nodes, weights = quadrature
    omega = parameters["eta_cl_log_sd"]
    integration = plan["analysis"]["integration"]
    low, high = integration["eta_bounds"]
    grid = np.linspace(low, high, integration["posterior_grid_nodes"])
    coarse = _poppk_conditional(plan, profiles, parameters, grid[None, :, None]) - .5 * (grid / omega)**2
    peak = np.argmax(coarse, axis=1)
    near_peak = coarse >= (coarse.max(axis=1, keepdims=True) - 42.)
    first = np.maximum(0, np.argmax(near_peak, axis=1) - 1)
    last = np.minimum(len(grid) - 1, len(grid) - np.argmax(near_peak[:, ::-1], axis=1))
    # Keep at least two grid intervals on either side so a narrow peak between
    # grid nodes is integrated even when the adjacent grid values are tiny.
    left = grid[np.minimum(first, np.maximum(0, peak - 2))]
    right = grid[np.maximum(last, np.minimum(len(grid) - 1, peak + 2))]
    half_width = (right - left)[:, None] / 2.
    local_nodes = (left + right)[:, None] / 2. + nodes * half_width
    conditional = _poppk_conditional(plan, profiles, parameters, local_nodes[:, :, None])
    log_weight = np.log(weights * half_width)
    return logsumexp(conditional + _poppk_log_effect_weights(parameters, local_nodes, log_weight), axis=1)


def _poppk_marginal_adaptive(plan, profiles, parameters):
    low, high = plan["analysis"]["integration"]["validation_eta_sd_bounds"]
    omega = parameters["eta_cl_log_sd"]

    def integrand(z):
        log_density = _poppk_conditional(plan, profiles, parameters, omega * z)[:, 0]
        return log_density - .5 * z**2 - _POPPK_LOG_NORMALIZER

    anchors = np.max([integrand(z) for z in np.linspace(low, high, 61)], axis=0)
    integrals, _, status = quad_vec(
        lambda z: np.exp(integrand(z) - anchors), low, high,
        epsabs=1e-9, epsrel=1e-9, norm="max", full_output=True,
    )
    if not status.success or not np.isfinite(integrals).all() or not (integrals > 0.).all():
        raise RuntimeError("Independent PopPK quadrature failed")
    return np.log(integrals) + anchors


def _poppk_parameter_setup(plan):
    specs = plan["analysis"]["parameters"]
    names = list(specs)
    xform_log = np.array([specs[name]["scale"] == "log" for name in names])
    starts = np.array([specs[name]["starts"] for name in names], dtype=float)
    bounds = np.array([specs[name]["bounds"] for name in names], dtype=float)
    starts[xform_log] = np.log(starts[xform_log])
    bounds[xform_log] = np.log(bounds[xform_log])

    def unpack(theta):
        values = theta.copy()
        values[xform_log] = np.exp(values[xform_log])
        return {**plan["analysis"]["fixed_parameters"], **dict(zip(names, map(float, values)))}

    return names, xform_log, bounds, starts.T, unpack


def _poppk_information(objective, point, bounds):
    step = np.minimum(2e-4, np.min(np.minimum(point - bounds[:, 0], bounds[:, 1] - point)) / 3.)
    if step < 1e-5:
        return "AT_PARAMETER_BOUND", None
    basis = np.eye(len(point)) * step
    reference = objective(point)
    hessian = np.empty((len(point), len(point)))
    for i, left in enumerate(basis):
        hessian[i, i] = (objective(point + left) + objective(point - left) - 2. * reference) / step**2
        for j in range(i):
            right = basis[j]
            hessian[i, j] = (
                objective(point + left + right) - objective(point + left - right)
                - objective(point - left + right) + objective(point - left - right)
            ) / (4. * step**2)
            hessian[j, i] = hessian[i, j]
    if np.linalg.eigvalsh(hessian)[0] <= 0.:
        return "INFORMATION_NOT_POSITIVE_DEFINITE", None
    return "INTERIOR_POSITIVE_INFORMATION", np.linalg.inv(hessian)


def _poppk_fit(plan, train):
    names, xform_log, bounds, starts, unpack = _poppk_parameter_setup(plan)
    profiles = _poppk_profile_arrays(train)
    coarse_nodes = roots_legendre(plan["analysis"]["integration"]["fit_nodes"])
    fine_nodes = roots_legendre(plan["analysis"]["integration"]["refine_nodes"])

    def objective(theta, nodes):
        return -float(_poppk_marginal(plan, profiles, unpack(theta), nodes).sum())

    options = {"ftol": 2e-11, "gtol": 1e-5, "maxiter": 160, "maxls": 35, "eps": 1.e-6}
    starts_fit = [
        minimize(objective, start, args=(coarse_nodes,), method="L-BFGS-B", bounds=bounds, options=options)
        for start in starts
    ]
    starts_fine_score = [
        objective(result.x, fine_nodes) if result.success else None for result in starts_fit
    ]
    completed = [result for result in starts_fit if result.success]
    diagnostics = dict(zip(("start_1_negative_log_likelihood", "start_2_negative_log_likelihood"), starts_fine_score))
    if not completed:
        return None, {}, diagnostics, "OPTIMIZATION_FAILED", "NOT_AVAILABLE"
    best = min(completed, key=lambda result: objective(result.x, fine_nodes))
    final_objective = lambda theta: objective(theta, fine_nodes)
    refined = minimize(final_objective, best.x, method="L-BFGS-B", bounds=bounds, options=options)
    if not refined.success:
        return None, {}, diagnostics, "OPTIMIZATION_FAILED", "NOT_AVAILABLE"
    parameters = unpack(refined.x)
    info_code, covariance = _poppk_information(final_objective, refined.x, bounds)
    adaptive = _poppk_marginal_adaptive(plan, profiles, parameters)
    primary = _poppk_marginal(plan, profiles, parameters, fine_nodes)
    discrepancy = float(np.max(np.abs(adaptive - primary)))
    diagnostics.update(
        train_negative_log_likelihood=float(refined.fun),
        integration_max_abs_subject_loglik_error=discrepancy,
        information_condition_number=None,
        lag_q_correlation=None,
    )
    if discrepancy > plan["analysis"]["integration"]["maximum_loglik_error"]:
        return None, {}, diagnostics, "QUADRATURE_CHECK_FAILED", "NOT_AVAILABLE"
    errors = {}
    if covariance is not None:
        errors = dict(zip(names, map(float, np.sqrt(np.diag(covariance)) *
                                     np.where(xform_log, [parameters[name] for name in names], 1.))))
        diagnostics["information_condition_number"] = float(np.linalg.cond(covariance))
        if "lag_h" in names:
            lag, distribution = names.index("lag_h"), names.index("q_over_f_l_h")
            diagnostics["lag_q_correlation"] = float(
                covariance[lag, distribution] / np.sqrt(covariance[lag, lag] * covariance[distribution, distribution])
            )
    return parameters, errors, diagnostics, "MODEL_FITTED", info_code


def _poppk_prediction_strata(plan, data):
    early, middle = plan["analysis"]["prediction_window_breaks_h"]
    selectors = {
        "all": np.ones(len(data), dtype=bool), "early": data.time.le(early),
        "middle": data.time.gt(early) & data.time.le(middle), "late": data.time.gt(middle),
        "renal_below_90": data.renal.lt(90.), "renal_at_least_90": data.renal.ge(90.),
    }
    return {name: data.loc[selectors[name]] for name in plan["analysis"]["prediction_strata"]}


def _poppk_predict(plan, holdout, parameters):
    columns = ["population_mean_mg_l", "probability_blq"]
    predictions = holdout.copy()
    for column in columns:
        predictions[column] = np.nan
    quadrature = _poppk_nodes(plan, "prediction_nodes")
    density_quadrature = roots_legendre(plan["analysis"]["integration"]["refine_nodes"])
    nodes, weights = quadrature
    if parameters is not None and not holdout.empty:
        log_weights = _poppk_log_effect_weights(parameters, nodes, weights)
        weights = np.exp(log_weights - logsumexp(log_weights))
        dose, time, weight, renal, limit = (
            holdout[name].to_numpy()[:, None] for name in ("dose", "time", "weight", "renal", "lloq")
        )
        concentration = _poppk_concentration(parameters, dose, time, weight, renal, nodes, _poppk_is_covariate(plan))
        mean = concentration + plan["analysis"]["assay_floor_mg_l"]
        sigma = parameters["residual_log_sd"]
        predictions["population_mean_mg_l"] = np.sum(mean * weights, axis=1) * np.exp(sigma**2 / 2.)
        predictions["probability_blq"] = np.sum(ndtr((np.log(limit) - np.log(mean)) / sigma) * weights, axis=1)
    rows = [
        (f"sample:{record.sample_id}", metric, float(getattr(record, metric)) if parameters is not None else None)
        for record in predictions.itertuples(index=False) for metric in columns
    ]
    scope = []
    for stratum, subset in _poppk_prediction_strata(plan, predictions).items():
        scope.extend([
            (f"prediction:{stratum}:subjects", "HOLDOUT_SUBJECTS", int(subset.subject_id.nunique())),
            (f"prediction:{stratum}:samples", "HOLDOUT_SAMPLES", len(subset)),
        ])
        mean_nll = expected_blq = mean_rmse = None
        observed_blq = None if subset.empty else float(subset.blq.mean())
        if parameters is not None and not subset.empty:
            mean_nll = -float(_poppk_marginal(plan, _poppk_profile_arrays(subset), parameters, density_quadrature).mean())
            expected_blq = float(subset.probability_blq.mean())
            quantified = subset.loc[~subset.blq]
            if not quantified.empty:
                squared = np.square(np.log(quantified.conc) - np.log(quantified.population_mean_mg_l))
                mean_rmse = float(np.sqrt(squared.groupby(quantified.subject_id).mean()).mean())
        rows.extend([
            (stratum, "mean_subject_negative_log_likelihood", mean_nll),
            (stratum, "mean_subject_log_rmse", mean_rmse),
            (stratum, "mean_predicted_blq_fraction", expected_blq),
            (stratum, "observed_blq_fraction", observed_blq),
        ])
    return rows, scope


_POPPK_DIAGNOSTICS = (
    "start_1_negative_log_likelihood", "start_2_negative_log_likelihood", "train_negative_log_likelihood",
    "integration_max_abs_subject_loglik_error", "information_condition_number", "lag_q_correlation",
)


def evaluate_poppk_substudy(plan, tables):
    """Estimate and evaluate the declared subject-disjoint model using only its public inputs."""
    output = {"model_scope": [], "model_fit": [], "model_prediction": []}
    analysis = plan["analysis"]
    for scenario in analysis["scenarios"]:
        data, scope = _poppk_prepare(plan, tables, scenario)
        train = data.loc[data.partition.eq("train")]
        holdout = data.loc[data.partition.eq("holdout")]
        checks = _poppk_support(plan, train)
        scope.extend(checks)
        supported = all(code == "SUPPORTED" for _, code, _ in checks)
        parameters, errors, diagnostics = None, {}, {}
        fit_status, info_code = "INSUFFICIENT_TRAINING_DESIGN", "NOT_AVAILABLE"
        if supported:
            parameters, errors, diagnostics, fit_status, info_code = _poppk_fit(plan, train)
        scope.extend([
            ("fit_status", fit_status, None), ("observed_information", info_code, None),
            ("training_samples", "TRAINING_SAMPLES", len(train)),
            ("training_blq_samples", "TRAINING_BLQ_SAMPLES", int(train.blq.sum())),
            ("bioavailability", "APPARENT_ORAL_PARAMETERS_ONLY", None),
            ("random_effects", "CLEARANCE_RANDOM_EFFECT_ONLY", None),
        ])
        estimates = (parameters or {}) | analysis["fixed_parameters"]
        for name in analysis["reported_parameters"]:
            status = "OUTSIDE_DECLARED_MODEL"
            if name in analysis["fixed_parameters"]:
                status = "FIXED_BY_DESIGN"
            elif name in analysis["parameters"]:
                status = "ESTIMATED" if name in estimates else "ESTIMATE_UNAVAILABLE"
            scope.append((f"parameter:{name}", status, None))
        estimates.update(diagnostics)
        for name in analysis["reported_parameters"] + list(_POPPK_DIAGNOSTICS):
            output["model_fit"].append(dict(scenario=scenario, term=name,
                                            estimate=estimates.get(name), standard_error=errors.get(name)))
        predictions, prediction_scope = _poppk_predict(plan, holdout, parameters)
        output["model_prediction"].extend(dict(scenario=scenario, stratum=stratum, metric=metric, value=value)
                                          for stratum, metric, value in predictions)
        output["model_scope"].extend(dict(scenario=scenario, item=item, code=code, count=count)
                                     for item, code, count in scope + prediction_scope)
    return output
