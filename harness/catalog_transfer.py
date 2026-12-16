"""Replay a catalog submission after controlled source revisions."""

from __future__ import annotations

import argparse
import csv
import gzip
from hashlib import sha256
from io import StringIO
import json
from math import isclose, log
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import pandas as pd

from harness.pediatric_transfer import PED_CHANGES, revise_pediatric
from synthetic_factory.meal_release import meal_sections
from synthetic_factory.pediatric_release import pediatric_sections
from harness.model_transfers import MODELED_CHANGES, revise_model_sources, verify_model_revision
from harness.regression import suite_fingerprint
from harness.replay_references import replay_reference
from harness.scorers.regulatory_grader import (
    _ReplayError, _declared_analysis_files, _read_json_object, copy_public_inputs,
    grade_transferred_workspace, grade_workspace,
)
from harness.transfer_baseline import transfer_baseline
from harness.decision_transfer import RENAL, TRIAL, RENAL_CHANGES, numerical_qualification, revise_renal, submitted_qc
from synthetic_factory.expanded_workflow import evaluate_expanded_task
from synthetic_factory.source_release import SOURCE_CASES, source_sections
from synthetic_factory.reference_exposure import standardize_records
from synthetic_factory.release_substudy import evaluate_modeled_task
from synthetic_factory.repeat_nca import repeat_evidence
from synthetic_factory.trial_controls import revise_trial
from synthetic_factory.landmark_controls import revise_landmark
from synthetic_factory.landmark_release import split_event_credit
from synthetic_factory.repeat_release import split_pair_credit


ROOT = Path(__file__).resolve().parent.parent
SOURCE_CHANGES = {"withdraw_retraction": None, "advance_retraction": None}
CHANGES = {
    RENAL: RENAL_CHANGES,
    "d1_tierc_020": SOURCE_CHANGES,
    "d6_tierc_151": {"withdraw_panel": None, "high_level_failure": None, "ada_interference": None},
    "d2_tierc_054": {"validation_dose": None, "validation_assay": None},
    "d3_tierc_088": {"shift_reduction": None, "prior_event": None},
    "d1_tiera_006": {"withdraw_seventh_dose": "RC003"},
    "d5_tierc_128": {**SOURCE_CHANGES, "confirmed_sample_loss": (2, 3), "reconciled_administered_dose": (4,)},
    "d5_tierc_132": {"confirmed_sample_loss": (1, 2), "reconciled_administered_dose": (3,)},
    "d7_tierc_174": {"validation_shift": 1.5, "correct_calibration_dose": 80},
    "d7_tierc_178": {"heldout_assay_rescale": 1.25},
    "d8_tierc_199": {"break_dependence": None},
    "d8_tierc_200": {"break_dependence": None, "inflate_validation": None},
    "d5_tiera_113": {"late_meal": None},
    **PED_CHANGES,
    **MODELED_CHANGES,
}
MANIFEST = "transfer_manifest.json"
GOLD = Path("grader/gold_solution")


def _write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _load_ledger(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream)
        return rows.fieldnames, list(rows)


def _save_ledger(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns)
        writer.writeheader()
        writer.writerows(rows)


def _task_digest(task):
    digest = sha256()
    for path in sorted(task.rglob("*")):
        if path.is_symlink():
            raise ValueError("Transfer bundles require regular files and directories.")
        if path.is_file():
            digest.update(path.relative_to(task).as_posix().encode() + b"\0")
            digest.update(sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def _apply_crossover_change(task, variant, subject_numbers):
    data = task / "data"
    plan = _read_json_object(task / "docs/analysis_plan.json")
    subject_ids = {f"PMX-{plan['task_id'].replace('_', '-').upper()}-{n:04d}" for n in subject_numbers}
    _, assignment = _load_ledger(data / "assignment.csv")
    keys = {(row["USUBJID"], int(row["PERIOD"])) for row in assignment
            if row["USUBJID"] in subject_ids and row["ANALYSIS_COHORT"] == "RANDOMIZED"
            and row["ASSIGNED_TREATMENT"] == plan["test_treatment"]}
    if len(keys) != len(subject_ids) or {subject for subject, _ in keys} != subject_ids:
        raise ValueError("The transfer expects one randomized test period per selected subject.")

    if variant == "confirmed_sample_loss":
        observations = standardize_records(pd.read_csv(task / plan["primary_data"], low_memory=False))
        path = data / "sample_adjudication.csv"
        columns, rows = _load_ledger(path)
        existing = {(row["USUBJID"], int(row["PERIOD"]), float(row["NOMTIME"])) for row in rows
                    if row["DECISION"] == "EXCLUDE_SAMPLE"}
        edited = 0
        for subject, period in sorted(keys):
            samples = observations.loc[observations["USUBJID"].eq(subject) & observations["PERIOD"].eq(period)
                                       & observations["EVID"].eq(0), "NOMTIME"]
            nominal = sorted(set(samples) - {time for s, p, time in existing if (s, p) == (subject, period)})
            if not nominal or not samples.notna().all() or not samples.ge(0).all():
                raise ValueError(f"Transfer sample loss has no eligible nominal keys for {subject}/{period}.")
            for time in nominal:
                rows.append({"USUBJID": subject, "PERIOD": period, "NOMTIME": time, "DECISION": "EXCLUDE_SAMPLE",
                             "SOURCE": "SYNTHETIC_TRANSFER_LAB_RECONCILIATION",
                             "REASON": "Confirmed accession discrepancy affects the submitted period specimens."})
            edited += len(nominal)
    else:
        path = data / "administration.csv"
        columns, rows = _load_ledger(path)
        edited = 0
        for row in rows:
            if (row["USUBJID"], int(row["PERIOD"])) in keys:
                dose = float(row["PRESCRIBED_DOSE_MG"])
                if dose <= 0 or float(row["ADMINISTERED_DOSE_MG"]) != dose:
                    raise ValueError("The corrected administration must be positive and initially dose matched.")
                row.update(ADMINISTERED_DOSE_MG=str(.8 * dose), ADMINISTRATION_STATUS="MODIFIED",
                           MODIFICATION_REASON="SYNTHETIC_TRANSFER_ADMINISTRATION_RECONCILIATION")
                edited += 1
        if edited != len(keys):
            raise ValueError("The correction must match one administration row per targeted period.")
    _save_ledger(path, columns, rows)
    return {"source": path.relative_to(task).as_posix(), "ledger_rows_edited": edited,
            "test_periods": [{"usubjid": s, "period": p} for s, p in sorted(keys)]}


def _apply_holdout_change(task, baseline_evidence, multiplier):
    plan = _read_json_object(task / "docs/analysis_plan.json")
    specification = plan["diagnostic"]
    held_out = {row["usubjid"] for row in baseline_evidence["population"] if row["split"] == "HOLDOUT"}
    path = task / plan["primary_data"]
    observations = standardize_records(pd.read_csv(path, low_memory=False))
    keys = ["USUBJID", "PERIOD", "NOMTIME"]
    adjudicated = pd.read_csv(task / "data/sample_adjudication.csv")
    excluded = pd.MultiIndex.from_frame(adjudicated.loc[adjudicated["DECISION"].eq("EXCLUDE_SAMPLE"), keys])
    affected = observations["USUBJID"].isin(held_out) & observations["PERIOD"].eq(specification["period"])
    affected &= observations["EVID"].eq(0) & observations["TIME"].gt(0) & observations["NOMTIME"].gt(0)
    affected &= observations["WT"].between(*specification["fit_weight_range_kg"])
    affected &= observations["BLOQ"].eq(0) & observations["DV"].gt(0) & observations["DV"].lt(float("inf"))
    affected &= ~pd.MultiIndex.from_frame(observations[keys]).isin(excluded)
    scaled = (observations.loc[affected, "DV"] * multiplier).to_dict()
    if not scaled:
        raise ValueError("The holdout revision requires eligible quantified concentrations.")
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        columns, rows = reader.fieldnames, list(reader)
    if len(rows) != len(observations):
        raise ValueError("The concentration CSV and analysis row indexing disagree.")
    for index, value in scaled.items():
        rows[index]["CONC_ng_mL"] = repr(value)
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream, columns)
    writer.writeheader()
    writer.writerows(rows)
    path.write_bytes(gzip.compress(stream.getvalue().encode(), mtime=0))
    return {"source": plan["primary_data"], "observation_rows_edited": len(scaled), "multiplier": multiplier}


def _verify_holdout_change(original, revised, multiplier):
    before, after = (solution["benchmark_evidence"] for solution in (original, revised))
    if any(before[key] != after[key] for key in ("population", "training_bins", "km_support_summary")):
        raise ValueError("The holdout concentration change must preserve the split and training results.")
    for old, new in zip(before["km_support"], after["km_support"], strict=True):
        if any(value != new[field] for field, value in old.items() if not field.startswith("holdout_")):
            raise ValueError("The fixed-Km fits must be invariant to holdout concentration changes.")
    residual_fields = ("starter_log_residual", "candidate_log_residual", "refitted_baseline_log_residual")
    quantified_bins = 0
    for old, new in zip(before["holdout_bins"], after["holdout_bins"], strict=True):
        if old["censored"]:
            if old != new:
                raise ValueError("Censored holdout bins must be invariant to quantified assay rescaling.")
        else:
            quantified_bins += 1
            concentration = "quantified_median_ng_ml"
            if (any(value != new[field] for field, value in old.items()
                    if field not in (*residual_fields, concentration))
                    or not isclose(old[concentration] * multiplier, new[concentration], rel_tol=1e-10)
                    or any(not isclose(old[field] - log(multiplier), new[field], abs_tol=1e-10)
                           for field in residual_fields)):
                raise ValueError("Quantified residuals must shift by exactly minus the log of the scale factor.")
    if not quantified_bins:
        raise ValueError("The source revision must change at least one scored holdout bin.")
    return quantified_bins


def _withdraw_seventh_dose(target, original, subject):
    path = target / "data/repeat/doses.csv"
    fields, rows = _load_ledger(path)
    index, = [r for r in rows if r["subject"] == subject and r["day"] == "7" and r["status"] == "GIVEN"]
    index.update(status="NOT_GIVEN", amount_mg="0", actual_h="")
    _save_ledger(path, fields, rows)
    tables = repeat_evidence(target)
    before = original["benchmark_evidence"]
    for key, values in tables.items():
        if key == "repeat_inference":
            continue
        if ([r for r in values if r["subject"] != subject] !=
                [r for r in before[key] if r["subject"] != subject]):
            raise ValueError("A revised dose changed another participant.")
    n = tables["repeat_inference"][0]["n_pairs"]
    if n != before["repeat_inference"][0]["n_pairs"] - 1:
        raise ValueError("Expected withdrawal of one eligible pair.")
    revised = {**original, "benchmark_evidence": {**before, **tables}}
    return revised, {"dose_id": index["dose_id"], "observed_pairs": n}


def _diagnostic_change(task, target, variant, change):
    path = target / "data/diagnostic/samples.csv"
    columns, rows = _load_ledger(path)
    validation = variant == "validation_shift"
    edited = 0
    for row in rows:
        if validation and row["partition"] == "validation" and row["blq"] == "0":
            row["concentration"] = str(float(row["concentration"])*change)
        elif not validation and row["partition"] == "calibration" and row["actual_mg"] == "65":
            row["actual_mg"] = str(change)
        else:
            continue
        edited += 1
    _save_ledger(path, columns, rows)
    original = evaluate_expanded_task(task)
    revised = evaluate_expanded_task(target)
    before, after = [x["benchmark_evidence"] for x in (original, revised)]
    changed = {key for key in before if before[key] != after[key]}
    expected = {"diag_fit", "diag_choice"}
    if not validation:
        expected.update(["diag_vpc", "diag_residual"])
    if not edited or changed != expected or original["metrics"] != revised["metrics"]:
        raise ValueError(f"Unexpected changes in {variant} {changed}")
    if validation:
        for table, field in (("diag_fit", "validation_nll"), ("diag_choice", "validation_gain")):
            for a, b in zip(before[table], after[table], strict=True):
                if any(b[k] != v for k, v in a.items() if k != field):
                    raise ValueError("Validation outcomes leaked into calibration")
                if a[field] is not None and a[field] == b[field]:
                    raise ValueError("Revised outcomes did not affect validation")
    truth = _read_json_object(task / "grader/ground_truth.json")
    return _verify_variant(task, target, variant, dict(records_changed=edited, change=change), truth, revised)


def _route_revision(task, target, variant):
    root = target/"data/route151"
    edit = {}
    if variant == "withdraw_panel":
        for name in ("bridge", "qualification"):
            (root/(name+".csv")).unlink()
        edit["removed_panel"] = "CV7"
    elif variant == "high_level_failure":
        path = root/"bridge.csv"
        columns, rows = _load_ledger(path)
        edit["pairs"] = ["HIGH-1", "HIGH-2", "HIGH-3"]
        for row in rows:
            if row["pair"] in edit["pairs"]:
                row["sc"] = str(2*float(row["iv"]))
        _save_ledger(path, columns, rows)
    else:
        path = root/"ada.csv"
        columns, rows = _load_ledger(path)
        edit["record"] = "B060-W12"
        row, = [r for r in rows if r["record"] == edit["record"]]
        if (row["result"], row["drug_interference"]) != ("POS", "0"):
            raise ValueError("Expected an interpretable positive")
        row["drug_interference"] = "1"
        _save_ledger(path, columns, rows)
    original = evaluate_expanded_task(task)
    revised = evaluate_expanded_task(target)
    before, after = [result["benchmark_evidence"] for result in (original, revised)]
    changed = {key for key in before if before[key] != after[key]}
    if variant == "ada_interference":
        expected = {"route_ada", "route_risk"}
        affected = [(x, y) for x, y in zip(before["route_risk"], after["route_risk"], strict=True) if x != y]
        if (len(affected) != 2 or {r["visit"] for r, _ in affected} != {"W12", "ANY"} or
                any(x["positives"]-y["positives"] != 1 or y["unknown"]-x["unknown"] != 1
                    or x["upper"] != y["upper"] for x, y in affected)):
            raise ValueError("ADA revision must move one positive into the unknown set")
    else:
        expected = {"route_bridge", "route_compare"}
        bridge, = after["route_bridge"]
        if variant == "high_level_failure":
            if (bridge["status"], bridge["passing"], bridge["high_pass"]) != ("FAILED", 30, 8):
                raise ValueError("High stratum must fail despite overall passing percentage")
        elif bridge["status"] != "MISSING":
            raise ValueError("Missing assay bridge")
        for x, y in zip(before["route_compare"], after["route_compare"], strict=True):
            if y != dict(x, status="NO_BRIDGE", ratio=None, lower=None, upper=None, df=None):
                raise ValueError("Unsupported comparison or changed endpoint population")
    if changed != expected or original["metrics"] != revised["metrics"]:
        raise ValueError(f"Unexpected changes {changed}")
    truth = _read_json_object(task/"grader/ground_truth.json")
    return _verify_variant(task, target, variant, edit, truth, revised)


def _source_revision(task, target, variant):
    """Change the presence or effective time of a signed retraction in a staged copy."""
    path = target/"data/source/history.csv"
    fields, rows = _load_ledger(path)
    retraction, = [r for r in rows if r["status"] == "UNRESOLVED"]
    change = {"source": "data/source/history.csv", "event": retraction["source_id"],
              "test_periods": [], "ledger_rows_edited": 1}
    if variant == "withdraw_retraction":
        rows.remove(retraction)
        view = "B"
    else:
        cfg = _read_json_object(target/"docs/source_plan.json")
        retraction["effective_utc"] = cfg["views"]["A"]["through"]
        view = "A"
    _save_ledger(path, fields, rows[::-1])
    original = transfer_baseline(task)
    revised = evaluate_expanded_task(target)
    a, b = original["benchmark_evidence"], revised["benchmark_evidence"]
    changed = {k for k in a if a[k] != b[k]}
    if changed != {"source_samples", "source_decisions", "source_periods", "source_summary"}:
        raise ValueError(f"Unexpected source transfer changes {changed}")
    if any(original[k] != revised[k] for k in ("metrics", "operations_review", "data_exclusion_log")):
        raise ValueError("Source review affected historical decisions")
    for table in changed:
        pairs = [(x, y) for x, y in zip(a[table], b[table], strict=True) if x != y]
        if table == "source_summary":
            if any(x["view"] != view or x["n"] != y["n"] for x, y in pairs):
                raise ValueError("Unrelated estimate or denominator changed")
            if not any(x["estimate"] != y["estimate"] for x, y in pairs):
                raise ValueError("No changed exposure")
            continue
        for old, new in pairs:
            if (old["subject"] != retraction["USUBJID"] or old["period"] != int(retraction["PERIOD"])
                    or old["subject"] != new["subject"] or old["period"] != new["period"]):
                raise ValueError("Unrelated profile changed")
            if table == "source_samples":
                field = "keep_"+view.lower()
                if (old["nominal"] != float(retraction["NOMTIME"]) or
                        dict(old, **{field: view == "A"}) != new):
                    raise ValueError("Withdrawal affected other samples or views")
            elif table == "source_periods" and old["view"] != view:
                # S excludes the specimen under both decisions but must cite the active event.
                if old["view"] != "S" or dict(old, sources=new["sources"]) != new:
                    raise ValueError("Unrelated endpoint changed")
        if table != "source_samples":
            views = [view, "S"] if view == "B" else [view]
            if sorted(x["view"] for x, _ in pairs) != views:
                raise ValueError("Unexpected views in "+table)
        elif len(pairs) != 1:
            raise ValueError("Unexpected change count in "+table)
    change.update(view=view, observed_pairs=revised["metrics"].get("n_primary_pairs"))
    truth = _read_json_object(task/"grader/ground_truth.json")
    return _verify_variant(task, target, variant, change, truth, revised)


def _meal_revision(task, target, variant):
    """Change only meal start. Preserve the observed endpoints and the original DDI."""
    original = transfer_baseline(task)
    path = target/"data/meal/meal.csv"
    fields, rows = _load_ledger(path)
    affected, = [r for r in rows if r["subject"]=="MEAL001" and r["observed"]=="FED"]
    if affected["start_utc"]!="2026-01-12T07:30:00Z":
        raise ValueError("Unexpected starting meal record")
    affected["start_utc"] = "2026-01-12T07:40:00Z"
    _save_ledger(path, fields, rows)
    revised = evaluate_expanded_task(target)
    a, b = original["benchmark_evidence"], revised["benchmark_evidence"]
    if any(original[k]!=revised[k] for k in original if k!="benchmark_evidence"):
        raise ValueError("The meal edit affected the original DDI")
    changed = {k for k in a if a[k]!=b[k]}
    if changed!={"meal_periods","meal_pairs","meal_summary","meal_effects"}:
        raise ValueError(f"Unexpected meal changes {changed}")
    period, = [y for x,y in zip(a["meal_periods"], b["meal_periods"], strict=True) if x!=y]
    if period["dose_id"]!=affected["dose_id"] or period["reason"]!="FED_LEAD":
        raise ValueError("Wrong meal exclusion")
    for old, new in zip(a["meal_pairs"], b["meal_pairs"], strict=True):
        if (old!=new)!=(new["subject"]=="MEAL001") or new["included"]!=(new["subject"]!="MEAL001"):
            raise ValueError("Unexpected paired membership")
    if any((r["FC"],r["CF"],r["df"])!=(12,11,21) for r in b["meal_effects"]):
        raise ValueError("Incorrect sequence adjustment")
    edit = dict(source="data/meal/meal.csv", meal_id=affected["meal_id"], ledger_rows_edited=1,
                changed_field="start_utc", paired_subjects=23)
    return _verify_variant(task, target, variant, edit, _read_json_object(task/"grader/ground_truth.json"), revised)


def _prepare_variant(task, target, variant, change):
    target.mkdir(parents=True)
    copy_public_inputs(task, target)
    if task.name == RENAL:
        truth = _read_json_object(task / "grader/ground_truth.json")
        revised, edit = revise_renal(task, target, variant, truth)
        return _verify_variant(task, target, variant, edit, truth, revised)
    if variant == "late_meal":
        return _meal_revision(task, target, variant)
    if task.name in PED_CHANGES:
        revised, edit = revise_pediatric(task, target, variant)
        truth = _read_json_object(task/"grader/ground_truth.json")
        return _verify_variant(task, target, variant, edit, truth, revised)
    if variant in SOURCE_CHANGES:
        return _source_revision(task, target, variant)
    if variant in {"withdraw_panel", "high_level_failure", "ada_interference"}:
        return _route_revision(task, target, variant)
    if variant in {"validation_dose", "validation_assay"}:
        from harness.rp054_transfer import confirm_054, revise_054
        original = _read_json_object(task / GOLD / "solution.json")
        revised, edit = revise_054(task, target, variant, original)
        truth = _read_json_object(task / "grader/ground_truth.json")
        receipt = _verify_variant(task, target, variant, edit, truth, revised)
        confirm_054(task, target, original, revised, receipt)
        return receipt
    if variant in {"validation_shift", "correct_calibration_dose"}:
        return _diagnostic_change(task, target, variant, change)
    if variant in {"shift_reduction", "prior_event"}:
        original = evaluate_expanded_task(task)
        subject = revise_landmark(target, variant)
        revised = evaluate_expanded_task(target)
        before, after = original["benchmark_evidence"], revised["benchmark_evidence"]
        changed = {name for name in before if before[name] != after[name]}
        expected = ({"landmark_history"} if variant == "shift_reduction" else
                    {"landmark_safety", "landmark_arms", "landmark_safety_model"})
        if changed != expected or original["metrics"] != revised["metrics"]:
            raise ValueError(f"Wrong evidence changes for {variant}: {changed}")
        if variant == "prior_event":
            if before["landmark_safety_model"][0]["n"] - after["landmark_safety_model"][0]["n"] != 1:
                raise ValueError("Expected removal of one incident event")
        else:
            a, = [r for r in before["landmark_history"] if r["subject"] == subject]
            b, = [r for r in after["landmark_history"] if r["subject"] == subject]
            if a["auc14"] != b["auc14"] or b["first_modified_day"] != 22:
                raise ValueError("A later correction must not change exposure through day 14")
        truth = _read_json_object(task / "grader/ground_truth.json")
        split_event_credit(truth, revised)
        return _verify_variant(task, target, variant, {"subject": subject}, truth, revised)
    holdout = variant == "heldout_assay_rescale"
    modeled = task.name in MODELED_CHANGES
    evaluate = evaluate_modeled_task if modeled else evaluate_expanded_task
    trial = variant in {"break_dependence", "inflate_validation"}
    # Exact source-invariance checks must use the same numeric runtime on both sides.
    original = evaluate(task) if modeled or holdout or trial else _read_json_object(task / GOLD / "solution.json")
    if trial:
        revise_trial(target / "data/trial", variant)
        revised = evaluate(target)
        reason = "OUTCOME_LINK_UNSUPPORTED" if variant == "break_dependence" else "BRIDGE_UNSUPPORTED"
        tables = revised["benchmark_evidence"]
        if (tables["trial_support"][0]["reasons"] != reason
                or any(row["count"] is not None for row in tables["trial_selection"])
                or original["metrics"] != revised["metrics"]):
            raise ValueError("Trial revision violated the observed evidence boundary")
        if variant == "break_dependence" and tables["trial_exposure"] != original["benchmark_evidence"]["trial_exposure"]:
            raise ValueError("Outcome revision changed exposure")
        if variant == "inflate_validation" and tables["trial_exposure"][-1]["mean_auc"] is not None:
            raise ValueError("Failed bridge did not suppress projection")
        truth = _read_json_object(task / "grader/ground_truth.json")
        return _verify_variant(task, target, variant, {"blocked_by": reason}, truth, revised)
    if variant == "withdraw_seventh_dose":
        revised, edit = _withdraw_seventh_dose(target, original, change)
        truth = _read_json_object(task / "grader/ground_truth.json")
        split_pair_credit(truth, revised)
        return _verify_variant(task, target, variant, edit, truth, revised)
    if modeled:
        edit = revise_model_sources(target, variant, change)
    elif holdout:
        edit = _apply_holdout_change(target, original["benchmark_evidence"], change)
    else:
        edit = _apply_crossover_change(target, variant, change)
    revised = evaluate(target)
    before, after = original["metrics"], revised["metrics"]
    initial, current = original["operations_review"], revised["operations_review"]
    if modeled:
        edit.update(verify_model_revision(original, revised, variant, edit["observation_rows_edited"]))
    elif holdout:
        edit["quantified_bins_changed"] = _verify_holdout_change(original, revised, change)
    else:
        if (before["n_primary_pairs"] - after["n_primary_pairs"] != len(change)
                or before["decision"] != after["decision"]
                or initial["n_randomized_subjects"] != current["n_randomized_subjects"]):
            raise ValueError(f"{variant} must remove only the targeted primary pairs while preserving study scope.")
        edit["observed_pairs"] = after["n_primary_pairs"]

    truth = _read_json_object(task / "grader/ground_truth.json")
    truth.update(expected_metrics=after, expected_operations_review=current,
                 expected_sample_actions=revised["data_exclusion_log"], expected_pk_tail_review=revised["pk_tail_review"])
    # In the sample-loss variant this period's records are source-adjudicated, including any prior unresolved flags.
    if variant == "confirmed_sample_loss":
        keys = {(row["usubjid"], row["period"]) for row in edit["test_periods"]}
        truth["retained_pk_issues"] = [row for row in truth["retained_pk_issues"]
                                      if (row["usubjid"], row["period"]) not in keys]
    return _verify_variant(task, target, variant, edit, truth, revised)


def _verify_variant(task, target, variant, edit, truth, revised):
    gold = target / GOLD
    gold.mkdir(parents=True)
    _write_json(gold / "solution.json", revised)
    _write_json(target / "grader/ground_truth.json", truth)
    shutil.copy2(task / GOLD / "run_analysis.py", gold)
    report = replay_reference(target)
    if report["final_score"] != 100 or report["hard_gates_triggered"] or report["failure_classes"]:
        raise ValueError(f"{variant} revised reference did not pass a clean replay.")
    return {**edit, "task_sha256": _task_digest(target), "reference_score": report["final_score"]}


def prepare(repo, task_id, destination):
    if task_id not in CHANGES:
        raise ValueError(f"No catalog transfers configured for {task_id}.")
    if destination.exists():
        raise FileExistsError(destination)
    task = repo / "tasks" / task_id
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".pmx-transfer-", dir=destination.parent) as directory:
        staged = Path(directory) / "bundle"
        (staged / "baseline").mkdir(parents=True)
        copy_public_inputs(task, staged / "baseline")
        variants = {name: _prepare_variant(task, staged / "evaluator" / name, name, change)
                    for name, change in CHANGES[task_id].items()}
        manifest = {"format": 1, "rubric_version": 3, "task_id": task_id,
                    "baseline_sha256": suite_fingerprint(repo, [task_id]), "variants": variants}
        _write_json(staged / MANIFEST, manifest)
        staged.rename(destination)
    return manifest


def _joint_evidence(result, task_id, required):
    """Report joint evidence completeness without changing official task points."""
    issues = {}
    reports = {"baseline": result["baseline"], **result["variants"]}
    for source in ("baseline", *CHANGES[task_id]):
        report = reports.get(source, {})
        detail = report.get("details", {})
        checks = detail.get("evidence_checks", {})
        if detail.get("replay_status") != "completed" or report.get("hard_gates_triggered"):
            issues[source] = ["REPLAY_NOT_CLEAN"]
            continue
        failed = [name for name in required if checks.get(name, {}).get("status") != "PASS"]
        if failed:
            issues[source] = failed
    return {"passed": not issues, "issues": issues}


def _diagnostic_qualification(result):
    return _joint_evidence(result, "d7_tierc_174",
                           ("diag_support", "diag_fit", "diag_choice", "diag_residual", "diag_vpc"))


def _qualify_transfer(result, repo=ROOT):
    task_id = result["task_id"]
    if task_id in (RENAL, TRIAL):
        truth = _read_json_object(repo / "tasks" / task_id / "grader/ground_truth.json")
        result["decision_evidence_qualification"] = numerical_qualification(
            result, CHANGES[task_id], truth["evidence_rubric"], truth["expected_operations_review"])
    if task_id in {"d7_tierc_179", "d7_tierc_180"}:
        result["pbpk_qualification"] = _joint_evidence(result, task_id, (
            "model_scope", "model_fit", "model_prediction", "model_events"))
    if task_id in {"d3_tierc_082", "d3_tierc_085"}:
        result["qsp_qualification"] = _joint_evidence(result, task_id, (
            "model_scope", "model_fit", "model_prediction", "model_profile", "model_envelope", "model_release"))
    if task_id == "d5_tiera_113":
        result["meal_qualification"] = _joint_evidence(result, task_id, tuple(meal_sections()))
    if task_id in PED_CHANGES:
        result["pediatric_qualification"] = _joint_evidence(
            result, task_id, tuple(pediatric_sections(task_id.endswith("107"))))
    if task_id in SOURCE_CASES:
        result["source_qualification"] = _joint_evidence(result, task_id, tuple(source_sections()))
    if task_id == "d7_tierc_174":
        result["diagnostic_qualification"] = _diagnostic_qualification(result)
    if task_id == "d6_tierc_151":
        result["route_qualification"] = _joint_evidence(result, task_id, (
            "route_samples", "route_profiles", "route_summary", "route_bridge",
            "route_compare", "route_ada", "route_risk"))


def grade(repo, bundle, submission):
    manifest = _read_json_object(bundle / MANIFEST)
    task_id = manifest["task_id"]
    variants = manifest["variants"]
    if (manifest["format"] != 1 or manifest["rubric_version"] != 3 or task_id not in CHANGES
            or set(variants) != CHANGES[task_id].keys()
            or manifest["baseline_sha256"] != suite_fingerprint(repo, [task_id])):
        raise ValueError("The transfer bundle and benchmark checkout must match.")
    for name, variant in variants.items():
        if variant["task_sha256"] != _task_digest(bundle / "evaluator" / name):
            raise ValueError(f"The frozen transfer files changed for {name}.")

    result = {"task_id": task_id, "baseline_sha256": manifest["baseline_sha256"], "variants": {}}
    with TemporaryDirectory(prefix="pmx-transfer-submission-") as directory:
        workspace = Path(directory)
        declared_issue = None
        if (submission / "solution.json").is_file():
            shutil.copy2(submission / "solution.json", workspace)
            try:
                payload = _read_json_object(workspace / "solution.json")
                files = _declared_analysis_files(payload, submission.resolve())
            except (OSError, ValueError, _ReplayError) as error:
                declared_issue = str(error)
            else:
                hashes = {}
                for target, source in files.items():
                    destination = workspace / target
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(source, destination)
                    hashes[target.as_posix()] = sha256(destination.read_bytes()).hexdigest()
                result["script_sha256"] = hashes.pop(next(iter(hashes)))
                if hashes:
                    result["supporting_code_sha256"] = hashes
        baseline = grade_workspace(repo / "tasks" / task_id, workspace, execute_script=True, rubric_version=3)
        if declared_issue is not None and "ANALYSIS_REPLAY_FAILED" in baseline["hard_gates_triggered"]:
            baseline["details"]["error"] = declared_issue
        result["baseline"] = baseline
        if baseline["hard_gates_triggered"] or baseline["details"].get("replay_status") != "completed":
            _qualify_transfer(result, repo)
            return {**result, "status": "BASELINE_FAILED"}
        if task_id in (RENAL, TRIAL):
            truth = _read_json_object(repo / "tasks" / task_id / "grader/ground_truth.json")
            result["submitted_qc_issues"] = submitted_qc(truth, payload)
        for name in variants:
            result["variants"][name] = grade_transferred_workspace(bundle / "evaluator" / name, workspace)
    _qualify_transfer(result, repo)
    complete = all(report["details"].get("replay_status") == "completed" for report in result["variants"].values())
    return {**result, "status": "COMPLETED" if complete else "REVISED_REPLAY_FAILED"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("prepare", help="Freeze the original public task and its evaluator-only revisions")
    make.add_argument("--task", choices=CHANGES, required=True)
    make.add_argument("--out", type=Path, required=True)
    score = commands.add_parser("grade", help="Replay one reviewed submission on its baseline and each revision")
    score.add_argument("--bundle", type=Path, required=True)
    score.add_argument("--submission", type=Path, required=True)
    score.add_argument("--out", type=Path, required=True)
    score.add_argument("--execute-script", action="store_true", required=True)
    args = parser.parse_args()
    try:
        if args.command == "prepare":
            summary = prepare(ROOT, args.task, args.out)
        else:
            report = grade(ROOT, args.bundle, args.submission)
            args.out.parent.mkdir(parents=True, exist_ok=True)
            _write_json(args.out, report)
            summary = {"status": report["status"], "baseline_score": report["baseline"]["final_score"],
                       "revised_scores": {name: r["final_score"] for name, r in report["variants"].items()},
                       "report": str(args.out.resolve())}
    except (KeyError, OSError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
