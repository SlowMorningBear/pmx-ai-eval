"""Shared evidence requirements and reference calculations for the rubric 3 release."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from synthetic_factory.ada_landmarks import ada_landmark_contract, ada_landmark_evidence
from synthetic_factory.clinical_support import clinical_support_contract, clinical_support_evidence
from synthetic_factory.crossover_robustness import crossover_robustness_contract, crossover_robustness_evidence
from synthetic_factory.d7_support import d7_support_contract, d7_support_evidence
from synthetic_factory.decision_sensitivity import decision_sensitivity_contract, decision_sensitivity_evidence
from synthetic_factory.domain_evidence import domain_evidence, domain_evidence_contract
from synthetic_factory.nca_sensitivity import nca_sensitivity_contract, nca_sensitivity_evidence
from synthetic_factory.pk_domain_evidence import pk_evidence, pk_evidence_contract
from synthetic_factory.reference_exposure import gmean
from synthetic_factory.trial_delivery import prospective_evidence
from synthetic_factory.decision_claims import decision_evidence
from synthetic_factory.meal import meal_evidence
from synthetic_factory.pediatric import pediatric_evidence
from synthetic_factory.source_review import source_evidence
from synthetic_factory.route151 import route151_evidence
from synthetic_factory.rp054 import rp_evidence
from synthetic_factory.diagnostic import diagnostic_evidence
from synthetic_factory.landmark import landmark_evidence
from synthetic_factory.reference_workflow import evaluate_release_task


PK_DOMAINS = {"D1", "D5", "D7"}
COMPLEX_CASES = {"advanced", "challenge"}
EVIDENCE_NUMBER = {"type": ["number", "null"]}
EVIDENCE_COUNT = {"type": "integer", "minimum": 0}
EVIDENCE_TEXT = {"type": "string"}


def expanded_sections(plan, difficulty):
    sections = {
        "window_analysis_set": {
            "dimension": "analysis_population",
            "instructions": (
                "List every assigned period-1 subject. Give the assigned analysis cohort and flags for a positive "
                "quantified Cmax and evaluable fixed-window AUC in the non-exploratory, positive-administration "
                "population, before any endpoint-specific additional cohort restriction."
            ),
            "keys": ["usubjid"],
            "properties": {"usubjid": EVIDENCE_TEXT, "assigned_cohort": EVIDENCE_TEXT,
                           "eligible_cmax": {"type": "boolean"}, "eligible_window_auc": {"type": "boolean"}},
        },
    }
    if difficulty != "foundational":
        sections.update(pk_evidence_contract(plan) if plan["domain"] in PK_DOMAINS else domain_evidence_contract(plan))
    if not any(section["dimension"] == "diagnostics" for section in sections.values()):
        sections["window_exposure_diagnostic"] = {
            "dimension": "diagnostics",
            "instructions": (
                "Report one row with diagnostic PERIOD1_WINDOW for the non-exploratory positive-administration "
                "period-1 profiles with positive quantified Cmax. Count those with and without positive "
                "fixed-window AUC. Report their geometric mean Cmax in ng/mL in each group, or null for an empty group."
            ),
            "keys": ["diagnostic"],
            "properties": {"diagnostic": {"const": "PERIOD1_WINDOW"}, "n_with_window": EVIDENCE_COUNT,
                           "n_without_window": EVIDENCE_COUNT, "cmax_with_window_ng_ml": EVIDENCE_NUMBER,
                           "cmax_without_window_ng_ml": EVIDENCE_NUMBER},
            "relative_tolerance": {"cmax_with_window_ng_ml": .01, "cmax_without_window_ng_ml": .01},
        }
    if difficulty in COMPLEX_CASES:
        sections["dose_match_sensitivity"] = {
            "dimension": "diagnostics",
            "instructions": (
                "In the non-exploratory period-1 population, summarize all profiles with positive administered "
                "dose and positive fixed-window AUC by assigned treatment. Within each treatment, summarize "
                "the observed AUC per administered mg and the same summary restricted to actual amount equal "
                "to prescribed amount. Use geometric means and report the dose-matched divided by observed ratio. "
                "Where the restricted set is empty, return null for its mean and the ratio. This compares "
                "observed analysis populations and describes sensitivity to dose restriction."
            ),
            "keys": ["assigned_treatment"],
            "properties": {"assigned_treatment": EVIDENCE_TEXT, "n_observed": EVIDENCE_COUNT,
                           "n_dose_matched": EVIDENCE_COUNT, "observed_gmean_auc_per_mg": EVIDENCE_NUMBER,
                           "dose_matched_gmean_auc_per_mg": EVIDENCE_NUMBER, "dose_match_ratio": EVIDENCE_NUMBER},
            "relative_tolerance": {"observed_gmean_auc_per_mg": .01, "dose_matched_gmean_auc_per_mg": .01,
                                   "dose_match_ratio": .01},
        }
    for extra_contract in (nca_sensitivity_contract, clinical_support_contract, crossover_robustness_contract,
                           decision_sensitivity_contract, ada_landmark_contract, d7_support_contract):
        sections.update(extra_contract(plan))
    return sections


def _expanded_exposure_evidence(primary, assignment, difficulty, diagnostic_needed):
    first = primary.loc[primary["PERIOD"].eq(1) & primary["AMT"].gt(0)].copy()
    cmax = first.loc[first["CMAX"].gt(0)]
    window = first.loc[first["AUC_FIXED"].gt(0)]
    cmax_ids, window_ids = set(cmax["USUBJID"]), set(window["USUBJID"])
    assigned = assignment.loc[assignment["PERIOD"].eq(1)].sort_values("USUBJID")
    result = {
        "window_analysis_set": [
            {"usubjid": row.USUBJID, "assigned_cohort": row.ANALYSIS_COHORT,
             "eligible_cmax": row.USUBJID in cmax_ids, "eligible_window_auc": row.USUBJID in window_ids}
            for row in assigned.itertuples(index=False)
        ],
    }
    if diagnostic_needed:
        with_window = cmax["USUBJID"].isin(window_ids)
        result["window_exposure_diagnostic"] = [{
            "diagnostic": "PERIOD1_WINDOW", "n_with_window": int(with_window.sum()),
            "n_without_window": int((~with_window).sum()),
            "cmax_with_window_ng_ml": gmean(cmax.loc[with_window, "CMAX"]),
            "cmax_without_window_ng_ml": gmean(cmax.loc[~with_window, "CMAX"]),
        }]
    if difficulty in COMPLEX_CASES:
        rows = []
        for treatment, records in window.groupby("TRT", sort=True):
            restricted = records.loc[records["AMT"].eq(records["PRESCRIBED_DOSE_MG"])]
            observed = gmean(records["AUC_FIXED"] / records["AMT"])
            matched = gmean(restricted["AUC_FIXED"] / restricted["AMT"])
            rows.append({"assigned_treatment": str(treatment), "n_observed": len(records),
                         "n_dose_matched": len(restricted), "observed_gmean_auc_per_mg": observed,
                         "dose_matched_gmean_auc_per_mg": matched,
                         "dose_match_ratio": matched / observed if matched is not None and observed else None})
        result["dose_match_sensitivity"] = rows
    return result


def build_expanded_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan, *, model_evaluator=None):
    contract = json.loads((workspace / "docs/evaluation_contract.json").read_text(encoding="utf-8"))
    if contract.get("pediatric_review") == "ped_bridge_v1" and plan["task_id"] == "d4_tierc_107":
        first = primary.loc[primary.PERIOD.eq(1) & primary.AMT.gt(0) & primary.AUC_FIXED.notna()]
        original = [dict(usubjid=str(r.USUBJID), stratum="ADULT" if r.PED_COHORT=="ADULT_REF"
                         else "PEDIATRIC") for r in first.itertuples(index=False)]
        return {"stratified_exposure_population": original, **pediatric_evidence(workspace, plan)}
    difficulty = contract["difficulty"]
    evidence = _expanded_exposure_evidence(
        primary, assignment, difficulty, "window_exposure_diagnostic" in contract["sections"]
    )
    if difficulty != "foundational":
        builder = pk_evidence if plan["domain"] in PK_DOMAINS else domain_evidence
        evidence.update(builder(joined, profiles, primary, assignment, diagnostics, plan))
    for extra_builder in (nca_sensitivity_evidence, clinical_support_evidence, decision_sensitivity_evidence,
                          d7_support_evidence):
        evidence.update(extra_builder(joined, profiles, primary, assignment, diagnostics, plan))
    evidence.update(crossover_robustness_evidence(primary, assignment, plan, joined=joined))
    evidence.update(ada_landmark_evidence(joined, assignment, plan))
    if contract.get("pediatric_review") == "ped_bridge_v1":
        evidence.update(pediatric_evidence(workspace, plan))
    if contract.get("meal_substudy") == "meal_113_v1":
        evidence.update(meal_evidence(workspace))
    if contract.get("source_review") == "source_review_v1":
        evidence.update(source_evidence(workspace, plan))
    if contract.get("route_substudy") == "route151_v1":
        evidence.update(route151_evidence(workspace))
    if contract.get("repeat_pk_substudy") == "rp054_v1":
        evidence.update(rp_evidence(workspace))
    if contract.get("diagnostic_substudy") == "diagnostic_174_v1":
        evidence.update(diagnostic_evidence(workspace))
    if contract.get("landmark_substudy") == "landmark_088_v1":
        evidence.update(landmark_evidence(workspace))
    if contract.get("trial_substudy") == "trial_v1":
        evidence.update(prospective_evidence(workspace, joined, primary, assignment, plan))
    if contract.get("decision_review") == "claims_v2":
        evidence.update(decision_evidence(evidence, plan))
    if "modeled_substudy" in contract:
        model_plan = json.loads((workspace / "docs/model_plan.json").read_text(encoding="utf-8"))
        tables = {name: pd.read_csv(workspace / "data/model" / name, float_precision="round_trip")
                  for name in model_plan["source_files"]}
        evidence.update(model_evaluator(model_plan, tables))
    return evidence


def evaluate_expanded_task(workspace, write_outputs=False):
    return evaluate_release_task(workspace, write_outputs, evidence_builder=build_expanded_evidence)
