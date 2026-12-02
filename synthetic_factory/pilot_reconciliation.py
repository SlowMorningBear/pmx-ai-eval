"""Resolve independently reported source records for the operational PK pilot."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from synthetic_factory.reference_exposure import gmean, summarize_exposure


def _authority(records, field, fallback):
    verified = records.loc[records["verified"].eq(1)].sort_values("record_id")
    if verified.empty:
        return fallback[field], fallback["record_id"], "REPORTED_ONLY"
    if verified[field].nunique() != 1:
        return np.nan, None, "CONFLICT"
    row = verified.iloc[0]
    return row[field], row["record_id"], "VERIFIED"


def _dose_decisions(table):
    doses, actions = [], []
    for event, rows in table.groupby("dose_event_id", sort=True):
        recorded = rows.loc[rows["source"].eq("EDC")].iloc[0]
        amount, amount_id, amount_status = _authority(rows, "amount_mg", recorded)
        start, time_id, time_status = _authority(rows, "start_study_h", recorded)
        for field, value, source, state in (
            ("AMOUNT", amount, amount_id, amount_status), ("CLOCK", start, time_id, time_status),
        ):
            column = "amount_mg" if field == "AMOUNT" else "start_study_h"
            if state == "CONFLICT":
                actions.append(_action("DOSE", event, f"UNRESOLVED_{field}", None))
            elif state == "VERIFIED" and value != recorded[column]:
                actions.append(_action("DOSE", event, f"USE_VERIFIED_{field}", source))
        doses.append({
            "dose_event_id": event, "dose_mg": amount, "dose_study_h": start,
            "amount_source_id": amount_id, "clock_source_id": time_id,
            "amount_status": amount_status, "clock_status": time_status,
        })
    return pd.DataFrame(doses), actions


def _action(record_type, record_id, action, source_record_id):
    return dict(record_type=record_type, record_id=record_id, action=action, source_record_id=source_record_id)


def _sample_decisions(collections, results, batch_qc):
    clocks = []
    actions = []
    for specimen, rows in collections.groupby("specimen_id", sort=True):
        recorded = rows.loc[rows["source"].eq("EDC")].iloc[0]
        clock, source, status = _authority(rows, "collection_study_h", recorded)
        if status == "CONFLICT":
            clock, source = recorded["collection_study_h"], recorded["record_id"]
            actions.append(_action("SPECIMEN", specimen, "RETAIN_UNRESOLVED_CLOCK", source))
        elif status == "VERIFIED" and clock != recorded["collection_study_h"]:
            actions.append(_action("SPECIMEN", specimen, "USE_VERIFIED_CLOCK", source))
        clocks.append((specimen, clock, source, status == "CONFLICT"))
    clocks = pd.DataFrame(clocks, columns=["specimen_id", "sample_study_h", "sample_clock_source_id", "clock_conflict"])

    evidence = results.merge(batch_qc, on="batch_id", validate="many_to_one")
    lab = evidence.loc[evidence["result_type"].eq("INITIAL")].set_index("specimen_id", verify_integrity=True)
    qualifying = evidence.loc[
        evidence["result_type"].eq("RETEST") & evidence["approved"].eq(1) & evidence["qc_status"].eq("PASS")
    ].set_index("specimen_id", verify_integrity=True)
    chosen = []
    for specimen, initial in lab.iterrows():
        result = initial
        status = "USE_INITIAL"
        if initial["qc_status"] == "FAIL":
            if specimen in qualifying.index:
                result = qualifying.loc[specimen]
                status = "USE_APPROVED_RETEST"
            else:
                status = "EXCLUDE_FAILED_INITIAL"
        elif initial["qc_status"] == "INVESTIGATE":
            status = "RETAIN_INVESTIGATIONAL_BATCH"
        if status != "USE_INITIAL":
            citation = result["result_id"] if status == "USE_APPROVED_RETEST" else initial["qc_record_id"]
            actions.append(_action("SPECIMEN", specimen, status, citation))
        chosen.append({
            "specimen_id": specimen, "lab_status": status,
            "selected_result_id": result["result_id"] if status != "EXCLUDE_FAILED_INITIAL" else None,
            "DV": result["concentration_ng_ml"] if status != "EXCLUDE_FAILED_INITIAL" else np.nan,
            "BLOQ": result["blq"] if status != "EXCLUDE_FAILED_INITIAL" else 0,
        })
    return clocks.merge(pd.DataFrame(chosen), on="specimen_id", validate="one_to_one"), actions


def evaluate_operational_pilot(workspace, write_outputs=True):
    workspace = Path(workspace)
    plan = json.loads((workspace / "docs" / "pilot_plan.json").read_text())

    def load(name):
        return pd.read_csv(workspace / "data" / f"{name}.csv")

    doses, dose_actions = _dose_decisions(load("dose_records"))
    samples, sample_actions = _sample_decisions(load("collection_records"), load("lab_results"), load("batch_qc"))
    specimens = load("specimens").merge(samples, on="specimen_id", validate="one_to_one")
    assigned = load("assignment").merge(doses, on="dose_event_id", validate="one_to_one")
    joined = specimens.merge(assigned, on="dose_event_id", validate="many_to_one")
    identity = load("specimen_adjudication").set_index("specimen_id")["record_id"]
    joined["identity_exclusion"] = joined["specimen_id"].isin(identity.index)
    joined["primary_included"] = ~joined["identity_exclusion"] & joined["lab_status"].ne("EXCLUDE_FAILED_INITIAL")
    joined["unresolved_specimen"] = joined["clock_conflict"] | joined["lab_status"].eq("RETAIN_INVESTIGATIONAL_BATCH")
    joined["TIME"] = (joined["sample_study_h"] - joined["dose_study_h"]).round(6)
    joined["DV"] = joined["DV"].where(joined["BLOQ"].eq(0))
    excluded = joined.loc[~joined["primary_included"]]
    exclusions = []
    for row in excluded.itertuples(index=False):
        reason = "CONFIRMED_SPECIMEN_IDENTITY" if row.identity_exclusion else "FAILED_ASSAY_WITHOUT_ELIGIBLE_RETEST"
        if row.identity_exclusion:
            sample_actions.append(_action("SPECIMEN", row.specimen_id, "EXCLUDE_IDENTITY", identity[row.specimen_id]))
        exclusions.append(dict(
            usubjid=row.usubjid, period=int(row.period), nominal_h=float(row.nominal_h),
            defect_type=reason, action_taken="EXCLUDE_SAMPLE_ONLY", rationale=reason,
        ))

    profiles = []
    for event, rows in joined.groupby("dose_event_id", sort=True):
        fact = rows.iloc[0]
        included = rows.loc[rows["primary_included"]]
        follow_up = plan["regimen"] == "repeat_dose" and fact["period"] > 1
        usual = summarize_exposure(included, plan["window_h"], follow_up)
        sensitivity = summarize_exposure(
            included.loc[~included["unresolved_specimen"]], plan["window_h"], follow_up,
        )
        profiles.append({
            "dose_event_id": event, "usubjid": fact["usubjid"], "period": int(fact["period"]),
            "cohort": fact["cohort"], "dose_mg": fact["dose_mg"], "planned_mg": fact["planned_mg"],
            "auc": usual["AUC_FIXED"], "cmax": usual["CMAX"], "auc_sensitivity": sensitivity["AUC_FIXED"],
        })
    profile = pd.DataFrame(profiles)
    primary = profile.loc[profile["period"].eq(1) & profile["cohort"].ne("EXPLORATORY_LEAD_IN")]
    paired = primary.dropna(subset=["auc", "auc_sensitivity"])
    normalized = primary.loc[primary["dose_mg"].gt(0)]
    metrics = {
        "n_first_period_auc": int(primary["auc"].notna().sum()),
        "first_period_auc_gmean_h_ng_ml": gmean(primary["auc"]),
        "n_first_period_auc_per_mg": int(normalized["auc"].notna().sum()),
        "first_period_auc_per_mg_gmean": gmean(normalized["auc"] / normalized["dose_mg"]),
        "first_period_cmax_gmean_ng_ml": gmean(primary["cmax"]),
        "n_paired_sensitivity_auc": len(paired),
        "paired_primary_auc_gmean_h_ng_ml": gmean(paired["auc"]),
        "paired_sensitivity_auc_gmean_h_ng_ml": gmean(paired["auc_sensitivity"]),
    }
    if plan["domain"] == "D5":
        eligible = profile.loc[
            profile["cohort"].eq("RANDOMIZED") & profile["auc"].gt(0) & profile["cmax"].gt(0)
            & profile["dose_mg"].eq(profile["planned_mg"])
        ]
        metrics["n_randomized_complete_prescribed_pairs"] = int(eligible.groupby("usubjid")["period"].nunique().eq(2).sum())
    if plan["regimen"] == "repeat_dose":
        trough = joined.loc[joined["period"].eq(2) & joined["nominal_h"].eq(0)
                            & joined["cohort"].eq("RANDOMIZED") & joined["primary_included"]
                            & joined["TIME"].abs().le(plan["predose_clock_tolerance_h"])]
        metrics["cycle2_predose_gmean_ng_ml"] = gmean(trough["DV"])
    actions = sorted(dose_actions + sample_actions, key=lambda r: (r["record_type"], r["record_id"], r["action"]))
    counts = {str(action): int(count) for action, count in pd.Series([r["action"] for r in actions]).value_counts().items()}
    operations = {
        "n_dose_events": len(assigned),
        "n_exploratory_subjects": int(assigned.loc[assigned["cohort"].eq("EXPLORATORY_LEAD_IN"), "usubjid"].nunique()),
        "n_specimens": len(joined),
        "n_eligible_retests": counts.get("USE_APPROVED_RETEST", 0),
        "n_failed_specimens_without_retest": counts.get("EXCLUDE_FAILED_INITIAL", 0),
        "n_unresolved_specimens": int((joined["primary_included"] & joined["unresolved_specimen"]).sum()),
        "n_unresolved_dose_amounts": counts.get("UNRESOLVED_AMOUNT", 0),
        "n_unresolved_dose_clocks": counts.get("UNRESOLVED_CLOCK", 0),
        "n_confirmed_collection_corrections": counts.get("USE_VERIFIED_CLOCK", 0),
    }
    solution = {
        "task_id": plan["task_id"], "metrics": metrics, "operations_review": operations, "record_actions": actions,
        "data_exclusion_log": exclusions,
        "assumptions_and_deviations": ["Applied the prospective source precedence and separate observed-record sensitivity."],
        "regulatory_conclusion": "Synthetic evidence describes the specified PK analysis populations.",
        "execution_metadata": {"script_path": "run_analysis.py", "seed": plan["seed"], "software_stack": "Python, NumPy and pandas"},
    }
    if write_outputs:
        for name, value in (("solution", solution), ("script_metrics", metrics)):
            (workspace / f"{name}.json").write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
        profile.to_csv(workspace / "subject_period_exposure.csv", index=False)
        joined[["specimen_id", "dose_event_id", "sample_clock_source_id", "selected_result_id", "lab_status",
                "TIME", "primary_included", "unresolved_specimen"]].to_csv(workspace / "specimen_disposition.csv", index=False)
        assigned.to_csv(workspace / "dose_disposition.csv", index=False)
    return solution
