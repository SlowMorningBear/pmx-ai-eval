"""Separately reconstruct exposure and source-linked task verification checks."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.stats import beta, norm, t

RAW = {
    "Subj_Identifier": "USUBJID", "Period_Num": "PERIOD", "Trt_Arm_Raw": "TRT",
    "Nom_Hr": "NOMTIME", "Act_Time_hr": "TIME", "Dose_mg_Raw": "AMT",
    "Ev_Flag": "EVID", "CONC_ng_mL": "DV", "LLOQ_Flag_Raw": "BLOQ", "BodyWt_kg": "WT",
}


def _vectorized_observed_exposure(raw, window, periods):
    """Calculate AUC and peak on the independently resolved observed subset."""
    keys = ["USUBJID", "PERIOD"]
    observations = raw.loc[raw["PERIOD"].isin(periods) & raw["EVID"].eq(0) & raw["TIME"].ge(0),
                           keys + ["TIME", "DV", "BLOQ"]].copy()
    quantified = observations["DV"].gt(0) & observations["TIME"].gt(0)
    first_quant = observations["TIME"].where(quantified).groupby(
        [observations[k] for k in keys], sort=False
    ).transform("min")
    observations.loc[observations["BLOQ"].eq(1) & observations["TIME"].lt(first_quant), "DV"] = 0.
    points = observations.dropna(subset=["DV"]).groupby(keys + ["TIME"], as_index=False, sort=True)["DV"].mean()
    original = observations[keys].drop_duplicates()
    recorded_t0 = pd.MultiIndex.from_frame(points.loc[points["TIME"].eq(0), keys])
    add_t0 = original.loc[~pd.MultiIndex.from_frame(original).isin(recorded_t0)].assign(TIME=0., DV=0.)
    ordered = pd.concat([points, add_t0], ignore_index=True).sort_values(keys + ["TIME"])
    x0 = ordered.groupby(keys, sort=False)["TIME"].shift()
    y0 = ordered.groupby(keys, sort=False)["DV"].shift()
    x1 = ordered["TIME"]
    y1 = ordered["DV"]
    dx = x1 - x0
    portion = ((window - x0) / dx).clip(0, 1).fillna(0)
    log_down = y1.gt(0) & y0.gt(y1)
    # Numerically independent expression using log1p and expm1.
    log_ratio = np.log1p((y1.loc[log_down] - y0.loc[log_down]) / y0.loc[log_down])
    last_increment = (dx * (y0 + y1) * .5).fillna(0)
    cap = y0 + portion * (y1 - y0)
    window_increment = (dx * portion * (y0 + cap) * .5).fillna(0)
    last_increment.loc[log_down] = (dx.loc[log_down] * y0.loc[log_down]) * np.expm1(log_ratio) / log_ratio
    window_increment.loc[log_down] = (dx.loc[log_down] * y0.loc[log_down]) * np.expm1(log_ratio * portion.loc[log_down]) / log_ratio
    ordered = ordered.assign(AUCLAST=last_increment, AUC_FIXED=window_increment, CMAX=y1.where(x1.gt(0)))
    calc = ordered.groupby(keys, sort=True).agg(
        AUCLAST=("AUCLAST", "sum"), AUC_FIXED=("AUC_FIXED", "sum"), CMAX=("CMAX", "max"),
        last_time=("TIME", "max"), n_points=("TIME", "size"),
    )
    calc.loc[calc["last_time"].lt(window), "AUC_FIXED"] = np.nan
    calc.loc[calc["n_points"].lt(2), "AUCLAST"] = np.nan
    calc["CMAX"] = calc["CMAX"].where(calc["CMAX"].gt(0))
    return calc


def _verify_crossover(gold, detail, profile, plan):
    reported = detail.get("crossover")
    if reported is None:
        return "insufficient_pairs"
    primary = profile.loc[
        profile["COHORT"].eq("RANDOMIZED") & profile["AMT"].eq(profile["PRESCRIBED_DOSE_MG"])
        & profile["AUC_FIXED"].gt(0) & profile["AUCLAST"].gt(0) & profile["CMAX"].gt(0)
        & profile["PREDOSE"].notna()
    ]
    if plan["dose_comparison"] == "BE":
        primary = primary.loc[primary["PREDOSE"].le(.05 * primary["CMAX"])]
    primary = primary.loc[primary.groupby("USUBJID")["PERIOD"].transform("nunique").eq(2)].sort_values("USUBJID")
    # Subject fixed effects + period + treatment: independently matches the
    # sequence-mean implementation even when the RT/TR sample counts differ.
    dummy = pd.get_dummies(primary["USUBJID"], dtype=float).to_numpy()
    X = np.column_stack((dummy, primary["PERIOD"].eq(2), primary["TRT"].eq(plan["test_treatment"])))
    dof = len(X) - X.shape[1]
    for key, endpoint in (("auc", "AUCLAST"), ("cmax", "CMAX")):
        z = np.log(primary[endpoint].to_numpy(float))
        b = np.linalg.lstsq(X, z, rcond=None)[0]
        residual = z - X @ b
        se = np.sqrt(np.linalg.pinv(X.T @ X)[-1, -1] * (residual @ residual) / dof)
        limits = np.exp(b[-1] + np.array([-1, 1]) * t.ppf(.95, dof) * se)
        np.testing.assert_allclose(
            [reported[key]["gmr"], reported[key]["ci90_lower"], reported[key]["ci90_upper"]],
            [np.exp(b[-1]), *limits], rtol=1e-8, atol=1e-8,
        )
        np.testing.assert_allclose([gold[f"{key}_{name}"] for name in ("gmr", "ci90_lower", "ci90_upper")],
                                   [np.exp(b[-1]), *limits], rtol=1e-5, atol=5.1e-7)
    assert int(gold["n_primary_pairs"]) == primary["USUBJID"].nunique()
    inside = all(.8 <= reported[key]["ci90_lower"] and reported[key]["ci90_upper"] <= 1.25
                 for key in ("auc", "cmax"))
    expected = ("MEETS_PRESPECIFIED_BE_CRITERIA" if inside else "BE_CRITERIA_NOT_ESTABLISHED"
                ) if plan["dose_comparison"] == "BE" else "EXPOSURE_RATIOS_ONLY"
    assert gold["decision"] == expected
    return "fixed_subject_ols"


def _verify_pta(detail, profiles, plan, metrics):
    scenarios = detail["exposure_scenario"]
    first = profiles.loc[
        profiles["PERIOD"].eq(1) & profiles["COHORT"].ne("EXPLORATORY_LEAD_IN")
        & (profiles["AMT"] - profiles["PRESCRIBED_DOSE_MG"]).abs().le(.01)
        & profiles["AUC_FIXED"].gt(0),
    ].sort_values("USUBJID")
    supplied = plan["scenario"]
    basis = "ASSIGNED_DOSE_LEVEL" if "ASSIGNED_DOSE_LEVEL" in first else "PRESCRIBED_DOSE_MG"
    eligible = []
    generator = np.random.default_rng(supplied["seed"])
    simulation_size = supplied["virtual_subjects"]
    critical = norm.ppf((1 + supplied["confidence_level"]) / 2)
    alpha = (1 - supplied["confidence_level"]) / 2
    for i, estimate in enumerate(scenarios["candidates"], 1):
        dose_level = estimate["dose_level"]
        values = first.loc[np.isclose(first[basis], dose_level, atol=.01, rtol=0), "AUC_FIXED"].to_numpy()
        size = len(values)
        assert size == estimate["source_subjects"]
        prefix = f"candidate_{i}_"
        interval_fields = [
            f"{prefix}{label}_ci95_{side}_pct"
            for label in ("cohort_exact", "virtual_wilson") for side in ("lower", "upper")
        ]
        has_scored_intervals = interval_fields[0] in metrics
        if not size:
            assert estimate["empirical_attainment_pct"] is None
            assert estimate["virtual_pta_pct"] is None
            if has_scored_intervals:
                assert all(metrics[key] is None for key in interval_fields)
            continue
        hits = values >= supplied["target_auc_h_ng_ml"]
        n = int(hits.sum())
        low = float(beta.ppf(alpha, n, size - n + 1)) if n else 0.
        high = float(beta.ppf(1 - alpha, n + 1, size - n)) if n < size else 1.
        np.testing.assert_allclose(estimate["cohort_exact_ci_pct"], np.array([low, high]) * 100)
        assert abs(estimate["empirical_attainment_pct"] - 100*n/size) < 1e-10
        virtual = float(generator.choice(hits, size=simulation_size, replace=True).mean())
        denominator = 1 + critical**2 / simulation_size
        center = (virtual + critical**2 / (2 * simulation_size)) / denominator
        width = critical * np.sqrt(virtual * (1 - virtual) / simulation_size
                                   + critical**2 / (4 * simulation_size**2)) / denominator
        np.testing.assert_allclose(estimate["virtual_pta_pct"], 100 * virtual, atol=1e-10)
        wilson = 100 * np.clip([center - width, center + width], 0, 1)
        np.testing.assert_allclose(estimate["virtual_wilson_ci_pct"], wilson, atol=1e-10)
        if has_scored_intervals:
            np.testing.assert_allclose([metrics[key] for key in interval_fields],
                                       [100 * low, 100 * high, *wilson], atol=1e-8)
        if low >= supplied["minimum_attainment"]:
            eligible.append(dose_level)
    assert scenarios["selected_exercise_dose_level"] == (min(eligible) if eligible else None)
    return "observed_exact_binomial"


def _verify_terminal(raw, profiles, period):
    """Cross-check the terminal criteria using an independent polynomial fit."""
    keys = ["USUBJID", "PERIOD"]
    observations = raw.loc[raw["EVID"].eq(0) & raw["PERIOD"].isin(period)
                           & raw["TIME"].gt(0) & raw["DV"].notna()]
    times = observations.groupby(keys + ["TIME"])["DV"].mean()
    reference = profiles.set_index(keys)
    count = 0
    for key, series in times.groupby(level=keys, sort=False):
        if key not in reference.index:
            continue
        measured = reference.loc[key]
        elapsed = series.index.get_level_values("TIME").to_numpy(float)
        concentration = series.to_numpy(float)
        after_peak = (elapsed > elapsed[np.argmax(concentration)]) & (concentration > 0)
        x, y = elapsed[after_peak][-3:], concentration[after_peak][-3:]
        valid_auc = np.nan
        if len(x) == 3 and np.isfinite(measured["AUCLAST"]):
            log_y = np.log(y)
            coefficient = np.polynomial.polynomial.polyfit(x - x[0], log_y, 1)
            total = np.sum((log_y - log_y.mean())**2)
            residual = np.sum((log_y - np.polynomial.polynomial.polyval(x - x[0], coefficient))**2)
            if coefficient[1] < 0 and total > 0 and (1 - residual / total) >= .8:
                tail = y[-1] / -coefficient[1]
                if tail / (measured["AUCLAST"] + tail) <= .2:
                    valid_auc = float(measured["AUCLAST"] + tail)
        count += int(np.isfinite(valid_auc))
        np.testing.assert_allclose(measured["AUCINF"], valid_auc, rtol=1e-9, atol=1e-7, equal_nan=True)
    return count


def _diagnostic_numeric_prediction(times, dose, parameters, candidate=None):
    """Integrate central and peripheral amounts with a higher-order solver."""
    cl = parameters["clearance_l_h"]
    vc = parameters["central_volume_l"]
    ka = parameters["ka_h_inv"]
    model = candidate or {}
    lag = model.get("lag_h", 0.)
    q = model.get("q_over_cl", 0.) * cl
    vp = model.get("vp_over_vc", 1.) * vc
    km = model.get("km_mg_l")

    def input_profile(amount, delay):
        positive = times > delay
        result = np.zeros(len(times))
        if positive.any():
            t_obs = times[positive] - delay

            def derivative(t_elapsed, amounts):
                central, peripheral = amounts
                c = max(central, 0.) / vc
                clearance = cl * c if km is None else cl * km * c / (km + c)
                exchange = q * (c - peripheral / vp)
                return (amount * ka * np.exp(-ka * t_elapsed) - clearance - exchange, exchange)

            fit = solve_ivp(derivative, (0., t_obs.max()), (0., 0.), method="DOP853",
                            rtol=1e-9, atol=1e-11, dense_output=True)
            assert fit.success
            result[positive] = fit.sol(t_obs)[0] * 1000 / vc
        return result

    concentrations = input_profile(dose, lag)
    if "secondary_input_h" in model:
        concentrations += input_profile(dose * model["secondary_input_fraction"], model["secondary_input_h"])
    return concentrations


def _verify_diagnostic(raw, detail, plan, metrics):
    design = plan["diagnostic"]
    diagnostics = detail["diagnostic"]
    p = raw.loc[raw["PERIOD"].eq(design["period"])]
    post = p.loc[p["EVID"].eq(0) & p["TIME"].gt(0) & p["NOMTIME"].gt(0)]
    np.testing.assert_allclose(diagnostics["period1_postdose_blq_pct"], 100 * post["BLOQ"].mean())
    recipients = p.loc[p["EVID"].eq(1) & p["AMT"].eq(design["dose_mg"]), "USUBJID"]
    eligible = post.loc[post["USUBJID"].isin(recipients) & post["WT"].between(*design["fit_weight_range_kg"])
                        & (post["BLOQ"].eq(1) | post["DV"].gt(0))]
    ordered = sorted(eligible["USUBJID"].unique(), key=lambda subject: (sha256(subject.encode()).hexdigest(), subject))
    holdout = set(ordered[:len(ordered)//4])
    assert diagnostics["holdout_subject_count"] == len(holdout)
    assert diagnostics["training_subject_count"] == len(ordered) - len(holdout)
    observations = eligible.loc[eligible["USUBJID"].isin(holdout)]
    training = eligible.loc[~eligible["USUBJID"].isin(holdout)]
    enhanced = "training_censored_bin_count" in metrics
    if enhanced:
        assert metrics["training_censored_bin_count"] == training.groupby("NOMTIME")["BLOQ"].mean().ge(.5).sum()
        assert metrics["holdout_censored_bin_count"] == observations.groupby("NOMTIME")["BLOQ"].mean().ge(.5).sum()
    if diagnostics["fit_status"] != "AGGREGATE_FIT_COMPLETE":
        assert diagnostics["heldout_candidate_log_rmse"] is None
        return "independent_diagnostic_eligibility"
    observed = []
    for _, part in observations.groupby("NOMTIME", sort=True):
        values = part["DV"].fillna(0.).to_numpy(float)
        observed.append((float(np.median(part["TIME"])), float(np.median(values)), part["BLOQ"].mean() >= .5))
    times, medians, censor = map(np.asarray, zip(*observed))
    dose = design["dose_mg"]
    limit = design["lloq_ng_ml"]
    assert len(observed) == diagnostics["holdout_bin_count"]
    models = [
        ("starter", design["starter"], None),
        ("candidate", diagnostics["candidate_parameters"], design["candidate"]),
    ]
    if enhanced:
        models.append(("refitted_baseline", diagnostics["refitted_baseline_parameters"], None))

    def independent_residuals(elapsed, observations, is_censored, parameters, model):
        estimate = _diagnostic_numeric_prediction(elapsed, dose, parameters, model)
        clipped = np.maximum(estimate, limit * .01)
        residuals = np.empty(len(elapsed))
        residuals[is_censored] = np.log(np.maximum(1., clipped[is_censored] / limit))
        residuals[~is_censored] = np.log(clipped[~is_censored] / observations[~is_censored])
        return residuals

    for label, parameters, model in models:
        residuals = independent_residuals(times, medians, censor, parameters, model)
        actual = np.linalg.norm(residuals) / np.sqrt(len(residuals))
        np.testing.assert_allclose(metrics[f"heldout_{label}_log_rmse"], actual, atol=3e-5, rtol=3e-5)
        np.testing.assert_allclose(diagnostics[f"heldout_{label}_log_rmse"], actual, atol=3e-5, rtol=3e-5)
        if enhanced and label == "candidate":
            if (~censor).any():
                quant_rmse = np.sqrt(np.mean(residuals[~censor]**2))
                np.testing.assert_allclose(metrics["holdout_candidate_quantified_log_rmse"], quant_rmse, atol=3e-5)
            else:
                assert metrics["holdout_candidate_quantified_log_rmse"] is None
            train = training.assign(DV=training["DV"].fillna(0.)).groupby("NOMTIME")
            train_residuals = independent_residuals(train["TIME"].median().to_numpy(), train["DV"].median().to_numpy(),
                                                    train["BLOQ"].mean().ge(.5).to_numpy(), parameters, model)
            loss = .2**2 * (np.hypot(1., train_residuals / .2) - 1).sum()
            np.testing.assert_allclose(metrics["training_candidate_soft_l1_loss"], loss, atol=3e-5)
    return "independent_blq_and_numeric_holdout_prediction"


def _geom(values):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    return float(np.exp(np.log(x).mean())) if len(x) else None


def _verify_unresolved_tails(raw, review, limit):
    keys = ["USUBJID", "PERIOD"]
    post = raw.loc[raw["EVID"].eq(0) & raw["DV"].gt(0) & raw["TIME"].gt(0) & raw["NOMTIME"].gt(0)]
    nominal = post.sort_values(keys + ["NOMTIME", "TIME"])
    earlier = nominal.groupby(keys)["NOMTIME"].shift()
    inverted = nominal["NOMTIME"].gt(earlier) & nominal.groupby(keys)["TIME"].diff().lt(0)
    flagged = nominal.loc[inverted, keys + ["NOMTIME"]].assign(earlier=earlier[inverted], signal="SAMPLE_ORDER_INVERSION")

    time = post.sort_values(keys + ["TIME", "NOMTIME"])
    groups = time.groupby(keys)
    max_rows = time.loc[groups["DV"].idxmax(), keys + ["TIME", "DV"]].set_index(keys)
    time = time.join(max_rows.rename(columns={"TIME": "tpeak", "DV": "peak"}), on=keys)
    intervals = time.groupby(keys)[["TIME", "DV", "NOMTIME"]].shift()
    rise = (intervals["TIME"].gt(time["tpeak"]) & time["TIME"].gt(intervals["TIME"])
            & time["DV"].ge(1.5 * intervals["DV"])
            & time["DV"].sub(intervals["DV"]).ge(np.maximum(limit, .02 * time["peak"])))
    rising = time.loc[rise, keys + ["NOMTIME"]].assign(earlier=intervals.loc[rise, "NOMTIME"], signal="POST_PEAK_RISE")
    independent = set(pd.concat([flagged, rising])[keys + ["earlier", "NOMTIME", "signal"]].itertuples(index=False, name=None))
    reported = {(r["usubjid"], r["period"], r["earlier_nominal_h"], r["later_nominal_h"], r["signal"])
                for r in review["findings"]}
    assert independent == reported

    affected = pd.MultiIndex.from_frame(rising[keys])
    subset = time.loc[time["TIME"].ge(time["tpeak"]) & pd.MultiIndex.from_frame(time[keys]).isin(affected)].copy()
    subset["capped"] = subset["DV"].mask(rise, intervals["DV"])
    totals = {}
    for endpoint in ["DV", "capped"]:
        shifted = subset.groupby(keys)[["TIME", endpoint]].shift()
        dt = subset["TIME"] - shifted["TIME"]
        fraction = (subset[endpoint] - shifted[endpoint]) / shifted[endpoint]
        interval_mean = ((subset[endpoint] + shifted[endpoint]) / 2).where(
            fraction.ge(0), shifted[endpoint] * fraction / np.log1p(fraction)
        )
        totals[endpoint] = (dt * interval_mean).groupby([subset[k] for k in keys]).sum()
    sensitivity = review["sensitivity"]
    assert sensitivity["n_profiles"] == len(totals["DV"])
    for name, endpoint in [("observed", "DV"), ("capped", "capped")]:
        actual = sensitivity[f"{name}_tail_auc_gmean_h_ng_ml"]
        expected = _geom(totals[endpoint])
        if expected is None:
            assert actual is None
        else:
            np.testing.assert_allclose(actual, expected, atol=5.1e-5, rtol=1e-10)


def _verify_domain_summaries(metrics, detail, profiles, raw, plan, assignments):
    domain = plan["domain"]
    first = profiles.loc[profiles["PERIOD"].eq(1) & profiles["COHORT"].ne("EXPLORATORY_LEAD_IN")].copy()
    first["NORMALIZED"] = first["AUC_FIXED"] / first["AMT"]

    def equal(a, b):
        if b is None or pd.isna(b):
            assert a is None
        else:
            np.testing.assert_allclose(a, b, rtol=2e-5, atol=2e-6)

    if domain == "D1":
        equal(metrics["gmean_cmax_ng_ml"], _geom(first["CMAX"]))
        equal(metrics["gmean_auclast_h_ng_ml"], _geom(first["AUCLAST"]))
        equal(metrics["gmean_auc_window_h_ng_ml"], _geom(first["AUC_FIXED"]))
        use = raw.loc[raw["USUBJID"].isin(first["USUBJID"])]
        assert metrics["n_reliable_aucinf"] == _verify_terminal(use, first, [1])
        return "independent_exposure_summaries"
    if domain == "D2":
        values = first.loc[first["NORMALIZED"].gt(0) & first["WT"].gt(0) & first["CRCL"].gt(0)]
        equal(metrics["gmean_auc_window_per_mg"], _geom(values["NORMALIZED"]))
        assert metrics["n_evaluable_window_auc"] == len(values)
        x = np.column_stack([np.ones(len(values)), np.log(values["WT"] / 70), np.log(values["CRCL"] / 90)])
        if len(x) >= 10 and np.linalg.matrix_rank(x) == 3:
            Q, R = np.linalg.qr(x)
            b = np.linalg.solve(R, Q.T @ np.log(values["NORMALIZED"].to_numpy()))
            equal(metrics["log_crcl_exposure_association_adjusted_for_log_wt"], b[-1])
        return "independent_exposure_regression"
    if domain == "D3":
        cohort = first.loc[first["COHORT"].eq("RANDOMIZED")].set_index("USUBJID")
        subset = raw.loc[raw["EVID"].eq(0) & raw["PERIOD"].eq(1) & raw["PD_BIOMARKER"].notna()
                         & raw["USUBJID"].isin(cohort.index)]
        base = subset.loc[subset["NOMTIME"].eq(0)].set_index("USUBJID")["PD_BIOMARKER"]
        idr = plan["mechanism"] == "pkpd_idr_hysteresis"
        extrema = subset.loc[subset["TIME"].gt(0)].sort_values(
            ["PD_BIOMARKER", "TIME"], ascending=[idr, True], kind="stable"
        ).drop_duplicates("USUBJID").set_index("USUBJID")
        difference = extrema["PD_BIOMARKER"] - base
        delta = extrema["TIME"] - cohort["TMAX_H"]
        equal(metrics["median_change_from_pd_baseline"], difference.median())
        equal(metrics["median_pd_extremum_minus_pk_tmax_h"], delta.median())
        assert metrics["n_paired_baseline_and_postdose"] == difference.notna().sum()
        return "independent_longitudinal_pd_summary"
    if domain == "D4":
        key = "PED_COHORT" if plan["population"] == "pediatric" else "ORGAN_GROUP"
        if key == "PED_COHORT":
            groups = np.where(first[key].eq("ADULT_REF"), "adult", "child")
            rates = first.groupby(groups)["NORMALIZED"].apply(_geom)
            equal(metrics["pediatric_to_adult_auc_window_per_mg_ratio"], rates.get("child") / rates.get("adult"))
        else:
            rates = first.groupby(key)["NORMALIZED"].apply(_geom)
            for name in ("MILD", "MODERATE", "SEVERE"):
                equal(metrics[f"{name.lower()}_to_normal_auc_window_per_mg_ratio"], rates[name] / rates["NORMAL"])
        assert metrics["dose_decision"] == "NO_CLINICAL_TARGET_PRESPECIFIED"
        return "independent_special_population_ratios"
    if domain == "D5":
        return _verify_crossover(metrics, detail, profiles, plan)
    if domain == "D6":
        a = raw.loc[raw["PERIOD"].gt(1) & raw["EVID"].eq(0)]
        equal(metrics["gmean_cmax_ng_ml"], _geom(first["CMAX"]))
        equal(metrics["gmean_auc_window_h_ng_ml"], _geom(first["AUC_FIXED"]))
        a = a.drop(columns="ANALYSIS_COHORT", errors="ignore").merge(
            assignments[["USUBJID", "PERIOD", "ANALYSIS_COHORT"]],
            on=["USUBJID", "PERIOD"], validate="many_to_one",
        )
        positive = a.loc[a["ADA_STATUS"].eq(1)]
        if "n_exploratory_postbaseline_ada_subjects" in metrics:
            counts = positive.groupby("ANALYSIS_COHORT")["USUBJID"].nunique()
            assert metrics["n_observed_postbaseline_ada_subjects"] == counts.get("RANDOMIZED", 0)
            assert metrics["n_exploratory_postbaseline_ada_subjects"] == counts.get("EXPLORATORY_LEAD_IN", 0)
        else:
            assert metrics["n_observed_postbaseline_ada_subjects"] == positive["USUBJID"].nunique()
        trough = a.loc[a["PERIOD"].eq(2) & a["NOMTIME"].eq(0) & a["ANALYSIS_COHORT"].eq("RANDOMIZED"), "DV"]
        equal(metrics["gmean_cycle2_predose_ng_ml"], _geom(trough))
        return "independent_biologic_exposure_ada_summary"
    if domain == "D7":
        return _verify_diagnostic(raw, detail, plan, metrics)
    return _verify_pta(detail, profiles, plan, metrics)


def _audit_case(item):
    release, entry = item
    task = release / "tasks" / entry["task_id"]
    plan = json.loads((task / "docs/analysis_plan.json").read_text())
    gold = task / "grader/gold_solution"
    solution = json.loads((gold / "solution.json").read_text())
    detail = json.loads((gold / "analysis_summary.json").read_text())
    profile = pd.read_csv(gold / "analysis_subject_period.csv.gz")
    d = pd.read_csv(task / entry["data_file"], low_memory=False)
    raw = d.rename(columns=RAW)
    operators = pd.read_csv(task / "data/administration.csv")
    assignments = pd.read_csv(task / "data/assignment.csv")
    adjudication = pd.read_csv(task / "data/sample_adjudication.csv")
    keys = ["USUBJID", "PERIOD"]
    assert len(raw) == entry["n_rows"] and raw["USUBJID"].nunique() == entry["n_subjects"]
    assert not operators.duplicated(keys).any() and not assignments.duplicated(keys).any()
    assert (operators["ADMINISTERED_DOSE_MG"] >= 0).all()
    assert operators["ROUTE"].eq(plan["route"]).all()
    if plan["route"] == "IV":
        assert operators["INFUSION_DURATION_H"].gt(0).all()
        assert operators["DOSE_START_H"].ge(0).all()
    if plan["regimen"] == "repeat_dose":
        spacing = operators.sort_values(keys).groupby("USUBJID")["DOSE_START_H"].diff().dropna()
        assert (spacing >= plan["infusion_duration_h"]).all()
    dose_in_data = raw.loc[raw["EVID"] == 1, keys + ["AMT"]].merge(operators, on=keys, validate="one_to_one", how="left")
    np.testing.assert_allclose(dose_in_data["AMT"], dose_in_data["ADMINISTERED_DOSE_MG"], atol=1e-9)
    id_map = pd.MultiIndex.from_frame(raw.loc[raw["EVID"].eq(0), keys+["NOMTIME"]])
    valid_rejects = pd.MultiIndex.from_frame(adjudication[keys+["NOMTIME"]])
    assert valid_rejects.isin(id_map).all()
    reject = pd.Series(pd.MultiIndex.from_frame(raw[keys+["NOMTIME"]]).isin(valid_rejects), index=raw.index) & raw["EVID"].eq(0)
    assert int(reject.sum()) == solution["operations_review"]["n_confirmed_samples_excluded"] == len(adjudication)
    assert operators["ADMINISTERED_DOSE_MG"].ne(operators["PRESCRIBED_DOSE_MG"]).sum() == solution["operations_review"]["n_documented_dose_modifications"]
    num = pd.to_numeric(raw["DV"], errors="coerce")
    assert num.loc[raw["BLOQ"].eq(0)].dropna().ge(0).all()
    raw = raw.assign(DV=num.where(raw["BLOQ"].eq(0)))
    calc = _vectorized_observed_exposure(raw.loc[~reject], plan["exposure_window_h"], [1, 2] if plan["domain"] == "D5" else [1])
    reference = profile.set_index(keys).sort_index()
    cols = ["AUCLAST", "AUC_FIXED", "CMAX"]
    np.testing.assert_allclose(calc.reindex(reference.index)[cols], reference[cols], rtol=1e-8, atol=1e-7, equal_nan=True)
    for group in detail["cohort_summaries"]:
        eligible = profile.loc[profile["COHORT"].eq(group["cohort"]) & profile["TRT"].eq(group["assigned_treatment"])
                               & profile["PERIOD"].eq(group["period"])]
        values = calc.reindex(pd.MultiIndex.from_frame(eligible[keys]))
        assert group["subjects"] == len(eligible)
        assert group["n_evaluable_window_auc"] == values["AUC_FIXED"].notna().sum()
        assert group["n_evaluable_cmax"] == values["CMAX"].notna().sum()
        for endpoint, reported in (("AUC_FIXED", "gmean_auc_window_h_ng_ml"), ("CMAX", "gmean_cmax_ng_ml")):
            check = _geom(values[endpoint])
            if check is None:
                assert group[reported] is None
            else:
                np.testing.assert_allclose(group[reported], check, atol=5.1e-7, rtol=1e-9)
    assert profile["USUBJID"].isin(operators["USUBJID"]).all()
    primary = profile.loc[profile["PERIOD"].eq(1) & profile["COHORT"].ne("EXPLORATORY_LEAD_IN")]
    dose_normalized = primary[["CMAX", "AUC_FIXED"]].div(primary["AMT"], axis=0)
    med_pk = dose_normalized.median()
    variability = dose_normalized["CMAX"].quantile([.1, .9])
    tmax = primary["TMAX_H"].quantile([.1, .9])
    bio = plan["domain"] == "D6" or plan["mechanism"] == "mab_tmdd_time_varying_cl"
    if bio:
        bands = (45., 200., 3500., 95000.) if plan["route"] == "SC" else (130., 600., 5000., 130000.)
    else:
        bands = (.1, 300., 1., 1500.)
    verdict = bands[0] <= med_pk.CMAX <= bands[1] and bands[2] <= med_pk.AUC_FIXED <= bands[3]
    second_predose = raw.loc[raw["PERIOD"].eq(2) & raw["NOMTIME"].eq(0) & raw["EVID"].eq(0), "DV"]
    if bio and plan["regimen"] == "repeat_dose":
        assert second_predose.gt(0).any()
    if "pk_tail_review" in solution:
        _verify_unresolved_tails(raw.loc[~reject], solution["pk_tail_review"], plan["lloq_ng_ml"])
    independent = _verify_domain_summaries(solution["metrics"], detail, profile, raw.loc[~reject], plan, assignments)
    return {
        "task_id": entry["task_id"], "domain": plan["domain"], "tier": plan["tier"], "mechanism": plan["mechanism"],
        "route": plan["route"], "dose_units": plan["dose_basis"], "assigned_dose_min_mg": operators["PRESCRIBED_DOSE_MG"].min(),
        "assigned_dose_max_mg": operators["PRESCRIBED_DOSE_MG"].max(), "n_verified_profiles": len(profile),
        "n_confirmed_samples": len(adjudication), "n_dose_changes": solution["operations_review"]["n_documented_dose_modifications"],
        "n_exploratory": solution["operations_review"]["n_exploratory_subjects"], "tmax_median_h": primary["TMAX_H"].median(),
        "median_cmax_ng_ml_per_mg": med_pk.CMAX, "median_auc_window_h_ng_ml_per_mg": med_pk.AUC_FIXED,
        "cmax_per_mg_p90_p10_ratio": variability.loc[.9] / variability.loc[.1],
        "tmax_p90_p10_ratio": tmax.loc[.9] / tmax.loc[.1],
        "window_h": plan["exposure_window_h"], "median_second_predose_ng_ml": second_predose.median(),
        "dose_peak_auc_scale": "IN_BROAD_BAND" if verdict else "REVIEW", "independent_verification": independent,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    arg = parser.parse_args()
    catalog = json.loads((arg.release_root / "catalog.json").read_text())["tasks"]
    with ProcessPoolExecutor(max_workers=arg.jobs) as pool:
        report = pd.DataFrame(pool.map(_audit_case, [(arg.release_root, e) for e in catalog]))
    report.to_csv(arg.out, index=False)
    print(report.groupby(["domain", "dose_peak_auc_scale"]).size().to_string())
    print(f"Verified {len(report)} datasets and {report['n_verified_profiles'].sum():,} subject-period profiles")


if __name__ == "__main__":
    main()
