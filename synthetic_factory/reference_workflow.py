"""Reference estimands derived only from the exported synthetic study records."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from synthetic_factory.decision_claims import decision_memo
from synthetic_factory.clinical_crossover import CrossoverProfile, analyze_crossover
from synthetic_factory.diagnostic_challenge import evaluate_diagnostic_challenge
from synthetic_factory.reference_exposure import assemble_analysis, finite_ratio, gmean, standardize_records
from synthetic_factory.tail_review import review_pk_tails
from synthetic_factory.trial_scenarios import evaluate_exposure_scenarios


def _finite_metric(value):
    if pd.isna(value) or not np.isfinite(value):
        return None
    return round(float(value), 6)


def _crossover_summary(profiles, plan):
    randomized = profiles.loc[profiles["COHORT"].eq("RANDOMIZED")]
    eligible = randomized.loc[
        randomized["AMT"].eq(randomized["PRESCRIBED_DOSE_MG"])
        & randomized["AUC_FIXED"].gt(0) & randomized["AUCLAST"].gt(0)
        & randomized["CMAX"].gt(0) & randomized["PREDOSE"].notna()
    ]
    if plan["dose_comparison"] == "BE":
        eligible = eligible.loc[eligible["PREDOSE"].le(.05 * eligible["CMAX"])]
    eligible = eligible.loc[eligible.groupby("USUBJID")["PERIOD"].transform("nunique").eq(2)]
    roles = {plan["reference_treatment"]: "R", plan["test_treatment"]: "T"}
    entries = [
        CrossoverProfile(row.USUBJID, row.SEQUENCE, int(row.PERIOD), roles[row.TRT], row.AUCLAST, row.CMAX)
        for row in eligible.itertuples(index=False)
    ]
    seq = eligible.drop_duplicates("USUBJID")["SEQUENCE"].value_counts()
    n = int(len(entries) // 2)
    design = plan["dose_comparison"].lower()
    if min(int(seq.get("RT", 0)), int(seq.get("TR", 0))) < 2 or (design == "be" and n < 12):
        return {
            "n_primary_pairs": n, "auc_gmr": None, "auc_ci90_lower": None, "auc_ci90_upper": None,
            "cmax_gmr": None, "cmax_ci90_lower": None, "cmax_ci90_upper": None,
            "decision": "INSUFFICIENT_PAIRED_EVIDENCE",
        }, {}
    result = analyze_crossover(entries, design=design).to_dict()
    summary = {"n_primary_pairs": n}
    for name in ("auc", "cmax"):
        for stat in ("gmr", "ci90_lower", "ci90_upper"):
            summary[f"{name}_{stat}"] = _finite_metric(result[name][stat])
    summary["decision"] = (
        ("MEETS_PRESPECIFIED_BE_CRITERIA" if result["be_criteria_met"] else "BE_CRITERIA_NOT_ESTABLISHED")
        if design == "be" else "EXPOSURE_RATIOS_ONLY"
    )
    return summary, {"crossover": result}


def calculate_metrics(joined, profiles, primary, plan, *, include_evidence=False):
    domain = plan["domain"]
    first = primary.loc[primary["PERIOD"].eq(1) & primary["AMT"].gt(0)].copy()
    first["AUC_PER_MG"] = first["AUC_FIXED"] / first["AMT"]
    if domain == "D1":
        return {
            "gmean_cmax_ng_ml": gmean(first["CMAX"]),
            "gmean_auclast_h_ng_ml": gmean(first["AUCLAST"]),
            "gmean_auc_window_h_ng_ml": gmean(first["AUC_FIXED"]),
            "n_reliable_aucinf": int(first["AUCINF"].notna().sum()),
        }, {}
    if domain == "D2":
        viable = first.loc[first["AUC_PER_MG"].gt(0) & first["WT"].gt(0) & first["CRCL"].gt(0)]
        exponent = None
        if len(viable) >= 10:
            x = np.column_stack((np.ones(len(viable)), np.log(viable["WT"] / 70), np.log(viable["CRCL"] / 90)))
            if np.linalg.matrix_rank(x) == x.shape[1]:
                exponent = _finite_metric(np.linalg.lstsq(x, np.log(viable["AUC_PER_MG"]), rcond=None)[0][-1])
        return {
            "n_evaluable_window_auc": int(len(viable)),
            "gmean_auc_window_per_mg": gmean(viable["AUC_PER_MG"]),
            "log_crcl_exposure_association_adjusted_for_log_wt": exponent,
            "model_scope": "DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN",
        }, {}
    if domain == "D3":
        usable = joined.loc[
            joined["PERIOD"].eq(1) & joined["ANALYSIS_COHORT"].eq("RANDOMIZED")
            & joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["PD_BIOMARKER"].notna()
        ]
        baseline = usable.loc[usable["NOMTIME"].eq(0)].set_index("USUBJID")["PD_BIOMARKER"]
        post = usable.loc[usable["TIME"].gt(0)].sort_values("TIME")
        idr = plan["mechanism"] == "pkpd_idr_hysteresis"
        extreme = post.groupby("USUBJID")["PD_BIOMARKER"]
        ix = extreme.idxmin() if idr else extreme.idxmax()
        selected = post.loc[ix].set_index("USUBJID")
        change = selected["PD_BIOMARKER"] - baseline
        tmax = first.set_index("USUBJID")["TMAX_H"]
        lag = selected["TIME"] - tmax
        return {
            "n_paired_baseline_and_postdose": int(change.notna().sum()),
            "median_change_from_pd_baseline": _finite_metric(change.median()),
            "median_pd_extremum_minus_pk_tmax_h": _finite_metric(lag.median()),
            "gmean_auc_window_per_mg": gmean(first["AUC_PER_MG"]),
        }, {}
    if domain == "D4":
        if plan["population"] == "pediatric":
            adult = first.loc[first["PED_COHORT"].eq("ADULT_REF"), "AUC_PER_MG"]
            pediatric = first.loc[~first["PED_COHORT"].eq("ADULT_REF"), "AUC_PER_MG"]
            metrics = {
                "n_adult_evaluable": int(adult.notna().sum()),
                "n_pediatric_evaluable": int(pediatric.notna().sum()),
                "pediatric_to_adult_auc_window_per_mg_ratio": finite_ratio(gmean(pediatric), gmean(adult)),
            }
        else:
            normal = gmean(first.loc[first["ORGAN_GROUP"].eq("NORMAL"), "AUC_PER_MG"])
            metrics = {
                f"{group.lower()}_to_normal_auc_window_per_mg_ratio": finite_ratio(
                    gmean(first.loc[first["ORGAN_GROUP"].eq(group), "AUC_PER_MG"]), normal
                ) for group in ("MILD", "MODERATE", "SEVERE")
            }
        metrics["dose_decision"] = "NO_CLINICAL_TARGET_PRESPECIFIED"
        return metrics, {}
    if domain == "D5":
        return _crossover_summary(primary, plan)
    if domain == "D6":
        trough = joined.loc[
            joined["PERIOD"].eq(2) & joined["NOMTIME"].eq(0)
            & joined["ANALYSIS_COHORT"].eq("RANDOMIZED") & joined["SAMPLE_DISPOSITION"].eq("RETAIN")
        ]
        ada = joined.loc[
            joined["PERIOD"].gt(1) & joined["EVID"].eq(0)
            & joined["SAMPLE_DISPOSITION"].eq("RETAIN") & joined["ADA_STATUS"].eq(1)
        ]
        return {
            "gmean_cmax_ng_ml": gmean(first["CMAX"]),
            "gmean_auc_window_h_ng_ml": gmean(first["AUC_FIXED"]),
            "gmean_cycle2_predose_ng_ml": gmean(trough["DV"]),
            "n_observed_postbaseline_ada_subjects": int(ada.loc[
                ada["ANALYSIS_COHORT"].eq("RANDOMIZED"), "USUBJID"
            ].nunique()),
            "n_exploratory_postbaseline_ada_subjects": int(ada.loc[
                ada["ANALYSIS_COHORT"].eq("EXPLORATORY_LEAD_IN"), "USUBJID"
            ].nunique()),
            "rp2d_status": "NO_COMPARATIVE_BENEFIT_RISK_ENDPOINTS",
        }, {}
    if domain == "D7":
        analysis = joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN")].copy()
        analysis["AMT"] = np.where(analysis["EVID"].eq(1), analysis["ADMINISTERED_DOSE_MG"], 0)
        # The diagnostics exercise needs the recorded dosing events as well
        # as the independently adjudicated observations.
        distinct = analysis.drop_duplicates(["USUBJID", "PERIOD"]).copy()
        distinct["AMT"] = distinct["ADMINISTERED_DOSE_MG"]
        distinct["EVID"] = 1
        diagnostic_data = pd.concat([analysis, distinct], ignore_index=True)
        diagnostic = evaluate_diagnostic_challenge(
            diagnostic_data, plan["mechanism"], **({"include_evidence": True} if include_evidence else {})
        )
        keys = ("period1_postdose_blq_pct", "training_subject_count", "holdout_subject_count",
                "training_censored_bin_count", "holdout_censored_bin_count",
                "fit_status", "heldout_starter_log_rmse", "heldout_candidate_log_rmse",
                "heldout_refitted_baseline_log_rmse", "holdout_candidate_quantified_log_rmse",
                "training_candidate_soft_l1_loss", "identifiability_limit")
        return {k: diagnostic[k] for k in keys}, {"diagnostic": diagnostic}
    if domain == "D8":
        scenario = evaluate_exposure_scenarios(
            first.loc[first["AUC_FIXED"].gt(0)], plan["mechanism"], scenario=plan["scenario"],
        )
        metrics = {"attainment_decision": scenario["decision"], "selected_scenario_dose": scenario.get("selected_exercise_dose_level", scenario["selected_exercise_dose_mg"])}
        for i, candidate in enumerate(scenario["candidates"], 1):
            metrics[f"candidate_{i}_observed_subjects"] = candidate["source_subjects"]
            metrics[f"candidate_{i}_observed_attainment_pct"] = candidate["empirical_attainment_pct"]
            metrics[f"candidate_{i}_virtual_pta_pct"] = candidate["virtual_pta_pct"]
            for name, interval_key in (("cohort_exact", "cohort_exact_ci_pct"), ("virtual_wilson", "virtual_wilson_ci_pct")):
                lo, hi = candidate[interval_key] or (None, None)
                metrics[f"candidate_{i}_{name}_ci95_lower_pct"] = lo
                metrics[f"candidate_{i}_{name}_ci95_upper_pct"] = hi
        return metrics, {"exposure_scenario": scenario}
    raise ValueError(f"Unknown task domain {domain}")


def evaluate_release_task(workspace, write_outputs=False, *, evidence_builder=None):
    workspace = Path(workspace)
    plan = json.loads((workspace / "docs" / "analysis_plan.json").read_text())
    data = standardize_records(pd.read_csv(workspace / plan["primary_data"], low_memory=False))
    assignment = pd.read_csv(workspace / "data" / "assignment.csv")
    doses = pd.read_csv(workspace / "data" / "administration.csv")
    resolution = pd.read_csv(workspace / "data" / "sample_adjudication.csv")
    joined, profiles, primary, counts = assemble_analysis(data, assignment, doses, resolution, plan)
    metrics, diagnostics = calculate_metrics(
        joined, profiles, primary, plan, include_evidence=evidence_builder is not None
    )
    actions = [
        {"usubjid": row.USUBJID, "period": int(row.PERIOD), "nominal_h": float(row.NOMTIME),
         "defect_type": "CONFIRMED_SAMPLE_DISCREPANCY", "action_taken": "EXCLUDE_SAMPLE",
         "rationale": str(row.REASON)}
        for row in resolution.itertuples(index=False)
    ]
    solution = {
        "task_id": plan["task_id"], "metrics": metrics, "operations_review": counts, "data_exclusion_log": actions,
        "assumptions_and_deviations": ["Used the prespecified synthetic analysis plan, reported administration records, "
                                      "and the documented sample adjudications. Unresolved records were retained."],
        "regulatory_conclusion": "Results describe the prespecified synthetic exercise and its observed analysis population.",
        "execution_metadata": {"script_path": "run_analysis.py", "seed": plan["seed"], "software_stack": "Python, NumPy, pandas and SciPy"},
    }
    if evidence_builder is not None:
        solution["benchmark_evidence"] = evidence_builder(workspace, joined, profiles, primary, assignment, diagnostics, plan)
        if "decision_scope" in solution["benchmark_evidence"]:
            solution["regulatory_conclusion"] = decision_memo(solution["benchmark_evidence"])
        if "diagnostic" in diagnostics:
            diagnostics["diagnostic"].pop("_pk_evidence", None)
    if plan["tier"] in {"B", "C"}:
        # The unresolved screen and sensitivity both use the adjudicated
        # observation set. Known ineligible specimens stay in the source file.
        valid_samples = joined.loc[joined["SAMPLE_DISPOSITION"].eq("RETAIN")]
        solution["pk_tail_review"] = review_pk_tails(valid_samples, plan["lloq_ng_ml"])
    if write_outputs:
        (workspace / "solution.json").write_text(json.dumps(solution, indent=2, allow_nan=False) + "\n")
        (workspace / "script_metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n")
        cohort_summary = []
        for (cohort, treatment, period), group in profiles.groupby(["COHORT", "TRT", "PERIOD"], sort=True):
            cohort_summary.append({
                "cohort": str(cohort), "assigned_treatment": str(treatment), "period": int(period),
                "subjects": int(group["USUBJID"].nunique()),
                "n_evaluable_window_auc": int(group["AUC_FIXED"].notna().sum()),
                "n_evaluable_cmax": int(group["CMAX"].notna().sum()),
                "gmean_auc_window_h_ng_ml": gmean(group["AUC_FIXED"]),
                "gmean_cmax_ng_ml": gmean(group["CMAX"]),
            })
        (workspace / "analysis_summary.json").write_text(
            json.dumps({"operations_review": counts, "cohort_summaries": cohort_summary, **diagnostics},
                       indent=2, allow_nan=False) + "\n"
        )
        profiles.to_csv(workspace / "analysis_subject_period.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
        joined.loc[joined["SAMPLE_DISPOSITION"].ne("RETAIN"),
                   ["SOURCE_ROW", "USUBJID", "PERIOD", "NOMTIME", "TIME", "SAMPLE_DISPOSITION"]].to_csv(
            workspace / "sample_disposition.csv", index=False,
        )
    return solution
