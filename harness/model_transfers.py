"""Controlled source changes for the PopPK, QSP, and PBPK catalog models."""

from __future__ import annotations

import json

import pandas as pd


MODELED_CHANGES = {
    "d2_tierc_056": {"poppk_holdout_quantified_rescale": 1.30},
    "d3_tierc_082": {"qsp_calibration_sample_loss": "downstream_ratio", "qsp_late_loss": 10},
    "d3_tierc_085": {"qsp_late_loss": 13},
    "d7_tierc_180": {"pbpk_meal_time_received": 16.25},
    "d7_tierc_179": {"pbpk_partition_result_received": 1.90},
}


def _table(task, filename):
    path = task / "data/model" / filename
    return path, pd.read_csv(path, dtype=str, keep_default_na=False)


def revise_model_sources(task, variant, change):
    if variant == "poppk_holdout_quantified_rescale":
        path, assays = _table(task, "poppk_samples.csv")
        _, subjects = _table(task, "poppk_subjects.csv")
        _, adjudications = _table(task, "poppk_adjudication.csv")
        eligible = subjects.loc[subjects.partition.eq("holdout") & subjects.weight_value.ne("")
                                & subjects.renal_value.ne(""), "subject_id"]
        exclusions = adjudications.loc[adjudications.action.eq("EXCLUDE"), "sample_id"]
        mask = (assays.subject_id.isin(eligible) & ~assays.sample_id.isin(exclusions) & assays.assay_status.eq("Q"))
        assays.loc[mask, "concentration_value"] = (assays.loc[mask, "concentration_value"].astype(float)
                                                    .mul(change).map(repr))
    elif variant == "qsp_late_loss":
        path, assays = _table(task, "qsp_calibration.csv")
        mask = assays.time.astype(float).gt(change) & assays.status.isin(["QUANTIFIED", "BELOW_LIMIT"])
        assays.loc[mask, ["status", "reported_value", "assay_limit"]] = ["NOT_COLLECTED", "", ""]
    elif variant == "qsp_calibration_sample_loss":
        path, assays = _table(task, "qsp_calibration.csv")
        plan = json.loads((task / "docs/model_plan.json").read_text(encoding="utf-8"))
        times = assays.time.astype(float)
        targets = {(row["schedule_id"], row["time"]) for row in plan["prediction_targets"]}
        prospective = pd.MultiIndex.from_arrays([assays.schedule_id, times]).isin(targets)
        eligible = (assays.schedule_id.isin(plan["calibration_schedules"]) & ~prospective
                    & assays.endpoint.eq(change) & assays.status.eq("QUANTIFIED") & times.gt(0))
        mask = eligible & times.gt(times[eligible].min())
        assays.loc[mask, ["status", "reported_value", "assay_limit"]] = ["NOT_COLLECTED", "", ""]
    elif variant == "pbpk_meal_time_received":
        path, assays = _table(task, "pbpk_events.csv")
        mask = (assays.scenario_id.eq("HOLDOUT_02") & assays.source_id.eq("HOLDOUT_02-MEAL02")
                & assays.event_type.eq("MEAL") & assays.event_index.eq("2")
                & assays.record_status.eq("ACCEPTED") & assays.actual_time_h.eq(""))
        if mask.sum() != 1:
            raise ValueError("Expected one missing actual meal clock")
        assays.loc[mask, "actual_time_h"] = repr(change)
    elif variant == "pbpk_partition_result_received":
        path, assays = _table(task, "pbpk_physiology.csv")
        mask = (assays.scenario_id.eq("HOLDOUT_02") & assays.parameter.eq("liver_partition")
                & assays.value.eq("") & assays.record_status.eq("ACCEPTED") & assays.unit.eq("ratio"))
        if mask.sum() != 1:
            raise ValueError("The PBPK transfer expects one pending liver partition result.")
        assays.loc[mask, "value"] = repr(change)
    else:
        raise ValueError(f"Unknown modeled transfer {variant}.")
    if not mask.any():
        raise ValueError(f"No eligible source records to revise for {variant}.")
    assays.to_csv(path, index=False)
    return {"source": path.relative_to(task).as_posix(), "observation_rows_edited": int(mask.sum())}


def verify_model_revision(original, revised, variant, edited):
    before, after = (solution["benchmark_evidence"] for solution in (original, revised))
    model_keys = {"model_scope", "model_fit", "model_prediction"}
    if variant.startswith("qsp_"):
        model_keys.update({"model_profile", "model_envelope", "model_release"})
    if variant.startswith("pbpk_"):
        model_keys.add("model_events")
    nonmodel_keys = before.keys() - model_keys
    if any(original[field] != revised[field] for field in ("metrics", "operations_review", "data_exclusion_log")) or any(
        before[key] != after[key] for key in nonmodel_keys
    ):
        raise ValueError("A modeled source revision must preserve the base study analysis.")
    if variant == "poppk_holdout_quantified_rescale":
        if before["model_fit"] != after["model_fit"] or before["model_scope"] != after["model_scope"]:
            raise ValueError("PopPK holdout changes must preserve the fitted model and eligibility.")
        metrics = {"mean_subject_log_rmse", "mean_subject_negative_log_likelihood"}
        strata = []
        for old, new in zip(before["model_prediction"], after["model_prediction"], strict=True):
            if old != new:
                keys = ("scenario", "stratum", "metric")
                if old["metric"] not in metrics or any(old[key] != new[key] for key in keys):
                    raise ValueError("PopPK rescaling must affect only residual and predictive likelihood metrics.")
                if old["value"] is None or new["value"] is None:
                    raise ValueError("The affected PopPK metric must remain supported.")
                strata.append({key: old[key] for key in keys})
        if {row["scenario"] for row in strata} != {"primary", "alternate"}:
            raise ValueError("PopPK validation loss must respond in both clock scenarios.")
        return {"holdout_loss_rows_changed": len(strata)}
    if variant == "qsp_late_loss":
        counts = {row["statistic"]: row["estimate"] for row in after["model_fit"]}
        previous = {row["statistic"]: row["estimate"] for row in before["model_fit"]}
        if sum(previous[k]-counts[k] for k in ("quantified_rows", "censored_rows")) != edited:
            raise ValueError("Unexpected QSP calibration counts")
        if after["model_profile"] == before["model_profile"] or after["model_envelope"] == before["model_envelope"]:
            raise ValueError("Stale QSP results")
        def decisions(evidence):
            return {(r["schedule_id"], r["time"], r["endpoint"]): r["decision"]
                    for r in evidence["model_release"]}
        old, new = decisions(before), decisions(after)
        if old.keys() != new.keys() or len(new) != len(after["model_release"]):
            raise ValueError("QSP release keys changed")
        lost = sum(old[k] == "QUALIFIED" and new[k] == "WITHHOLD" for k in old)
        gained = sum(old[k] == "WITHHOLD" and new[k] == "QUALIFIED" for k in old)
        expected = (7, 0) if after["model_scope"][0]["model_id"] == "signaling_feedback" else (2, 2)
        if (lost, gained) != expected or set(new.values()) != {"QUALIFIED", "WITHHOLD"}:
            raise ValueError("Unexpected QSP support changes")
        return {"lost": lost, "gained": gained, "preserved": len(new)-lost-gained}
    if variant == "qsp_calibration_sample_loss":
        if after["model_scope"][0]["profile_assessment"] != "INSUFFICIENT_CALIBRATION":
            raise ValueError("The QSP transfer must trip the prespecified minimum calibration support.")
        old_counts = {row["statistic"]: row["estimate"] for row in before["model_fit"]}
        counts = {"quantified_rows": old_counts["quantified_rows"] - edited,
                  "censored_rows": old_counts["censored_rows"]}
        if any(row["estimate"] != counts.get(row["statistic"]) or row["support_min"] is not None
               or row["support_max"] is not None for row in after["model_fit"]):
            raise ValueError("Insufficient QSP calibration permits only counts in the fit table.")
        for old, new in zip(before["model_prediction"], after["model_prediction"], strict=True):
            if any(old[key] != new[key] for key in ("schedule_id", "time", "endpoint")) or any(
                new[key] is not None for key in ("estimate", "support_min", "support_max")
            ):
                raise ValueError("The QSP prediction grid must be retained with unestimated values.")
        for table in ("model_profile", "model_envelope", "model_release"):
            for a, b in zip(before[table], after[table], strict=True):
                expected = {k: v if k in {"grid", "schedule_id", "time", "endpoint"} else
                            "UNAVAILABLE" if k == "decision" else None for k, v in a.items()}
                if b != expected:
                    raise ValueError("An unavailable profile must suppress all forecast results.")
        return {"prediction_rows_withheld": len(after["model_prediction"])}
    if variant in {"pbpk_partition_result_received", "pbpk_meal_time_received"}:
        scenario = "HOLDOUT_02"
        if before["model_fit"] != after["model_fit"]:
            raise ValueError("A new PBPK holdout source must preserve calibration.")
        for old, new in zip(before["model_scope"], after["model_scope"], strict=True):
            if old["scenario_id"] == scenario:
                expected = {**old, "status": "PREDICTION_CONDITIONAL", "source_issue": None}
                if old["status"] != "PREDICTION_UNSUPPORTED" or new != expected:
                    raise ValueError("The revised PBPK scenario must now support conditional predictions.")
            elif old != new:
                raise ValueError("Other PBPK scenarios must retain their original scope.")
        emitted = 0
        for old, new in zip(before["model_prediction"], after["model_prediction"], strict=True):
            if old["scenario_id"] == scenario:
                if new["scenario_id"] != scenario or old["time_h"] != new["time_h"] or any(
                    value is None for value in new.values()
                ) or abs(new["mass_residual_mg"]) > 1e-5:
                    raise ValueError("The new PBPK profiles must populate the requested grid and conserve mass.")
                emitted += 1
            elif old != new:
                raise ValueError("The already supported PBPK predictions must be preserved.")
        if not emitted:
            raise ValueError("The PBPK revision must emit a newly supported scenario.")
        clocks = 0
        for old, new in zip(before["model_events"], after["model_events"], strict=True):
            if old["scenario_id"] != scenario:
                if new != old:
                    raise ValueError("Unrelated event changed")
                continue
            if (new["source_id"],new["scenario_id"]) != (old["source_id"],scenario):
                raise ValueError("Revised event identity changed")
            if new["actual_time_h"] != old["actual_time_h"]:
                if (variant != "pbpk_meal_time_received" or old["source_id"] != "HOLDOUT_02-MEAL02"
                        or old["actual_time_h"] is not None or new["actual_time_h"] != 16.25):
                    raise ValueError("Unexpected event clock change")
                clocks += 1
            for field in ("gut_delta_mg","fecal_delta_mg","liver_mg","plasma_mg_l","bile_delta_mg"):
                absent = field=="bile_delta_mg" and variant=="pbpk_partition_result_received"
                if old[field] is not None or (new[field] is None) != absent:
                    raise ValueError("Unexpected event support")
        if clocks != int(variant == "pbpk_meal_time_received"):
            raise ValueError("Incorrect number of restored clocks")
        return {"prediction_rows_enabled": emitted, "clocks_restored": clocks}
    raise ValueError(f"Unknown modeled transfer {variant}.")
