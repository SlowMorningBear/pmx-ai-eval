"""Reconcile the bank's public contracts with rubric groups and frozen replay receipts."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from pathlib import Path

from harness.bank_inventory import ROOT

COVERAGE = ROOT / "docs/coverage"
CALIBRATION = ROOT / "docs/calibration"
REPEAT_TABLES = {"repeat_windows", "repeat_pairs", "repeat_ratios", "repeat_inference"}
MEAL_TABLES = {"meal_periods","meal_pk","meal_pairs","meal_summary","meal_effects","meal_decision"}
PED_TABLES = {"ped_subjects", "ped_flow", "ped_contrast", "ped_decision"}
SOURCE_TABLES = {"source_samples", "source_decisions", "source_periods", "source_population", "source_summary"}
ROUTE_TABLES = {"route_samples", "route_profiles", "route_summary", "route_bridge",
                "route_compare", "route_ada", "route_risk"}
RP_TABLES = {"rp_doses", "rp_samples", "rp_fit", "rp_subject", "rp_choice", "rp_forecast"}
DIAGNOSTIC_TABLES = {"diag_support", "diag_fit", "diag_choice", "diag_residual", "diag_vpc"}
LANDMARK_TABLES = {"landmark_history", "landmark_response", "landmark_safety",
                   "landmark_response_model", "landmark_safety_model", "landmark_arms"}
TRIAL_TABLES = {"trial_donors", "trial_support", "trial_validation", "trial_exposure",
                "trial_selection", "trial_rates", "trial_sensitivity"}
DECISION_TABLES = {"decision_claims", "decision_scope"}
PBPK_EVENT_GROUP = {"model_events"}
FORECAST_GROUPS = {"model_profile", "model_envelope", "model_release"}
MODEL_GROUPS = {"model_scope", "model_fit", "model_prediction"}
# Work products use the master plan's job numbers. A screen gets its own scope.
PRIMARY = {
    "D1": ("02", "period-1 NCA", "n_reliable_aucinf"),
    "D2": ("03.screen", "descriptive exposure association", "model_scope"),
    "D3": ("04", "sampled PD change and lag", "n_paired_baseline_and_postdose"),
    "D4": ("06", "observed exposure contrast", "dose_decision"),
    "D5": ("07", "paired crossover inference", "decision"),
    "D6": ("08", "observed ADA and exposure", "rp2d_status"),
    "D7": ("09", "aggregate structural PK validation", "identifiability_limit"),
    "D8": ("11", "direct cohort attainment", "attainment_decision"),
}
MODELS = {
    "poppk": ("03.fit", "subject-marginal PopPK", "subject_id/sample_id"),
    "qsp": ("05", "QSP schedule calibration", "schedule_id/time/endpoint"),
    "pbpk": ("10", "reduced PBPK projection", "source_id/scenario_id"),
}


def read_json(path):
    return json.loads(path.read_bytes())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def case_rows(task, report, jobs):
    name = task["task_id"]
    base = ROOT / "tasks" / name
    plan = read_json(base / "docs/analysis_plan.json")
    truth = read_json(base / "grader/ground_truth.json")
    gold = read_json(base / "grader/gold_solution/solution.json")
    schema = read_json(base / "solution_schema.json")["properties"]
    details = report["details"]
    receipts = details["evidence_checks"]
    groups = truth["evidence_rubric"]["groups"]
    sections = schema["benchmark_evidence"]["properties"]
    tables = {g["evidence"] for g in groups if "evidence" in g}
    metric_keys = {m for g in groups for m in g.get("metrics", [])}
    required = {m for g in groups for m in g.get("required_metrics", [])}
    metric_keys.update(required)
    metrics = truth["expected_metrics"]
    check(name == report["task_id"] == plan["task_id"] == truth["task_id"], name)
    check(report["rubric_version"] == truth["evidence_rubric"]["version"] == 3
          and report["final_score"] == 100 and details["replay_status"] == "completed", name)
    check(tables == sections.keys() == gold["benchmark_evidence"].keys(), name + " evidence")
    check(metric_keys == metrics.keys() == details["metric_checks"].keys(), name + " metrics")
    check(set(receipts) == {g["id"] for g in groups} and len(groups) == len(receipts), name)
    for group in groups:
        receipt = receipts[group["id"]]
        check(receipt["credit"] == 1 and receipt["dimension"] == group["dimension"]
              and receipt["weight"] == group["weight"], name + " score group")
        if "evidence" in group:
            if group.get("required_metrics"):
                check(set(group["required_metrics"]) == receipt["metric_status"].keys(), name)
            rows = gold["benchmark_evidence"][group["evidence"]]
            check(len(rows) == receipt["matched_rows"] == receipt["expected_rows"], name)
        else:
            check(set(group["metrics"]) == receipt["metric_status"].keys(), name)
    ops = details["operations_review"]["checks"]
    check(all(ops.values()) and ops.keys() == truth["expected_operations_review"].keys()
          == schema["operations_review"]["properties"].keys(), name + " operations")
    public = "prompt.md + solution_schema.json"
    contract = base / "docs/evaluation_contract.json"
    if contract.exists():
        check(read_json(contract)["sections"].keys() == tables, name + " public sections")
        public = "docs/evaluation_contract.json + solution_schema.json"

    domain = task["domain"]
    job, product, decision = PRIMARY[domain]
    family = task["modeled_substudy"]
    modeled = family != "none"
    check((tables & MODEL_GROUPS) == (MODEL_GROUPS if modeled else set()), name + " model")
    pbpk_audit = name in {"d7_tierc_179", "d7_tierc_180"}
    check(tables & PBPK_EVENT_GROUP == (PBPK_EVENT_GROUP if pbpk_audit else set()), name + " event evidence")
    audit = name in {"d3_tierc_082", "d3_tierc_085"}
    check((tables & FORECAST_GROUPS) == (FORECAST_GROUPS if audit else set()), name + " QSP audit")
    # These conservative grouping keys identify reusable analysis designs, not
    # independent replications. Primary route and regimen never describe the model cohort.
    design = {"D1": plan["route"], "D4": plan.get("population"),
              "D5": plan["dose_comparison"], "D7": metrics.get("identifiability_limit"),
              "D8": plan["regimen"]}.get(domain, "shared")
    repeat_plan = base / "docs/repeat_plan.json"
    repeat = [g["id"] for g in groups if g.get("evidence") in REPEAT_TABLES]
    check(tables & REPEAT_TABLES == (REPEAT_TABLES if repeat_plan.exists() else set()), name + " repeat")
    trial = (base / "docs/trial_plan.md").is_file()
    check(tables & TRIAL_TABLES == (TRIAL_TABLES if trial else set()), name + " trial")
    landmark = (base / "docs/landmark_plan.md").is_file()
    check(tables & LANDMARK_TABLES == (LANDMARK_TABLES if landmark else set()), name + " landmark")
    diagnostic = (base / "docs/diagnostic_plan.md").is_file()
    check(tables & DIAGNOSTIC_TABLES == (DIAGNOSTIC_TABLES if diagnostic else set()), name + " diagnostics")
    repeated_pk = (base/"docs/repeat_pk.json").is_file()
    check(tables & RP_TABLES == (RP_TABLES if repeated_pk else set()), name + " repeat PK")
    route_study = (base/"docs/route151.md").is_file()
    check(tables & ROUTE_TABLES == (ROUTE_TABLES if route_study else set()), name + " route tables")
    versioned = (base/"docs/source_plan.json").is_file()
    check(tables & SOURCE_TABLES == (SOURCE_TABLES if versioned else set()), name + " source tables")
    pediatric = (base/"docs/pediatric.json").is_file()
    ped_tables = PED_TABLES | ({"ped_projection"} if plan["route"] == "IV" else set())
    check(tables & (PED_TABLES | {"ped_projection"}) == (ped_tables if pediatric else set()),
          name + " pediatric tables")
    meal = name == "d5_tiera_113"
    check(tables & MEAL_TABLES == (MEAL_TABLES if meal else set()), name + " meal tables")
    decision_review = name in {"d4_tierc_110", "d8_tierc_200"}
    check(tables & DECISION_TABLES == (DECISION_TABLES if decision_review else set()), name + " ledger")
    extras = DECISION_TABLES | PBPK_EVENT_GROUP | MEAL_TABLES | ped_tables | SOURCE_TABLES | ROUTE_TABLES | RP_TABLES | DIAGNOSTIC_TABLES | MODEL_GROUPS | FORECAST_GROUPS | REPEAT_TABLES | TRIAL_TABLES | LANDMARK_TABLES
    core = [g["id"] for g in groups if g.get("evidence") not in extras]
    sources = plan["primary_data"] + "|data/assignment.csv|data/administration.csv|data/sample_adjudication.csv"
    common = dict(task_id=name, contract_version=task["bundle_sha256"], domain=domain,
                  source_tier=task["source_tier"], design_difficulty=task["design_difficulty"],
                  reporting_band=task["reporting_band"], split=task["split"],
                  primary_route=plan["route"], primary_regimen=plan["regimen"],
                  dose_basis=plan["dose_basis"], primary_population=plan.get("population", "parallel"),
                  tail_review="pk_tail_review" in details,
                  scorer_lineage="rubric-3", evidence_commit="350fb2649f83226abb6609dda73287b841286014",
                  evidence_path=f"tasks/{name}/grader/ground_truth.json", public_contract=public, review_record="docs/coverage/gaps.md")

    if repeat:
        common["evidence_commit"] = "1aaa55235c4cb9eee010e53cabf76c31b2477df4"

    if trial:
        common["evidence_commit"] = "12eeb12c758125b5198c1504e2f078bcaf486ec8"

    if landmark:
        common["evidence_commit"] = "f11a30e84a1edd9e8bee61660e4424ade1af8472"

    if diagnostic:
        common["evidence_commit"] = "de0164044309611b648a26c4838e3e5b33804ca2"

    if repeated_pk:
        common["evidence_commit"] = "822f8408ae366748f41ae2408d36aef073683746"

    if route_study:
        common["evidence_commit"] = "14b1fbbc30b0696a2f256d063fc06ee2d9079b25"

    if versioned:
        common["evidence_commit"] = "230dce9976254f566f03f24aa82c0a91072a34b7"

    if pediatric:
        common["evidence_commit"] = "0962df1482d582dc5f12caf4750f96f425767823"

    if pbpk_audit:
        common["evidence_commit"] = "e22eef5bf66315248bcfbf990932d5458449828b"
        common["review_record"] = "docs/coverage/reviews/pbpk/README.md"
    if audit:
        common["evidence_commit"] = "f41dc8f8d2dc5d6267b6cc66f51f1b9e548119ee"
        common["review_record"] = "docs/coverage/reviews/qsp/README.md"
    if meal:
        common["evidence_commit"] = "349c524c0572063e1d530e58bb7457f4b8bc9f89"

    def record(code, scope, product, design_id, source, keys, groups, targets, result):
        return dict(common, job_id=code, primary_job=scope == "primary", scope=scope,
                    work_product=product, design_id=design_id, source_files=source,
                    source_keys=keys, score_group="|".join(sorted(groups)),
                    scored_fields="|".join(sorted(targets)), reference_signal=result,
                    metrics_required_by_table="|".join(sorted(required))
                    if scope == "primary" else "", coverage_state="graded", **jobs[code])

    yield record("01", "cross-cutting", "ledger reconciliation", plan["dose_comparison"],
                 sources, "subject/period/nominal time", ["operations_review"], ops,
                 "confirmed exclusions=" + str(len(truth["expected_sample_actions"])))
    yield record(job, "primary", product, domain + "/" + design, sources, "subject/period",
                 core, metric_keys, f"{decision}={metrics[decision]}")
    if decision_review:
        check(read_json(contract).get("decision_review")=="claims_v2",name+" decision version")
        oral = name.endswith("200")
        files = sources + ("|data/trial/crossover.csv|data/trial/crossover_source.json|data/trial/outcomes.csv.gz" if oral else "")
        scope, = gold["benchmark_evidence"]["decision_scope"]
        item = record("12.claims", "cross-cutting", "decision ledger and supported interpretation",
                      "fixed_cohort_shortfall" if oral else "renal_tipping_factor",
                      files, "source calculation ID", DECISION_TABLES, DECISION_TABLES,
                      scope["projection"] if oral else scope["direction"])
        item.update(evidence_commit="61e67f4b7080d29c013df97b0f5fcc0b38e0bfa8",
                    review_record="docs/coverage/reviews/decision_v2/README.md")
        yield item
    if meal:
        cfg = read_json(base/"docs/meal.json")
        check(cfg["version"] == read_json(contract).get("meal_substudy") == "meal_113_v1", name + " meal version")
        files = ["data/meal/"+f for f in cfg["sources"]]
        check(all((base/f).is_file() for f in files+["docs/meal.md"]), name + " meal sources")
        ids = {g["id"] for g in groups if g.get("evidence") in MEAL_TABLES}
        check(ids == MEAL_TABLES, name + " meal groups")
        signal = gold["benchmark_evidence"]["meal_decision"][0]["joint"]
        item = record("07.food", "substudy", "fed vs fasted exposure", cfg["version"],
                      "|".join(files), "subject/period/dose_id/specimen", ids, MEAL_TABLES, signal)
        item.update(public_contract=public+" + docs/meal.md + docs/meal.json",
                    review_record="docs/coverage/reviews/meal/README.md")
        yield item
    if pediatric:
        files = ["data/pediatric/"+f for f in ("subjects.csv", "administration.csv", "samples.csv",
                                                "adjudication.csv", "adult_source.json")]
        check(all((base/f).is_file() for f in files+["docs/pediatric.md"]), name + " pediatric files")
        check(read_json(contract).get("pediatric_review") == read_json(base/"docs/pediatric.json")["version"]
              == "ped_bridge_v1", name + " pediatric version")
        ids = {g["id"] for g in groups if g.get("evidence") in ped_tables}
        check(ids == ped_tables, name + " pediatric scoring")
        signal = "|".join(r["stratum"]+"="+r["status"] for r in gold["benchmark_evidence"]["ped_decision"]
                          if r["study"]=="NEW")
        item = record("06.bridge", "substudy", "pediatric exposure support", "ped_bridge_v1/"+plan["route"],
                      sources+"|"+"|".join(files), "study/subject/stratum/specimen", ids, ped_tables, signal)
        item.update(public_contract=public+" + docs/pediatric.md + docs/pediatric.json",
                    review_record="docs/coverage/reviews/pediatric/README.md")
        yield item
    if versioned:
        source_plan = read_json(base/"docs/source_plan.json")
        check((base/source_plan["history"]).is_file() and (base/"docs/source_review.md").is_file(),
              name + " source files")
        check(read_json(contract).get("source_review") == source_plan["version"] == "source_review_v1",
              name + " source version")
        ids = {g["id"] for g in groups if g.get("evidence") in SOURCE_TABLES}
        check(ids == SOURCE_TABLES, name + " source groups")
        flow = {r["view"]: r["excluded"] for r in gold["benchmark_evidence"]["source_summary"]}
        signal = "|".join(f"{key}={flow[key]}" for key in ("A", "B", "S"))
        item = record("01.history", "cross-cutting", "dated specimen adjudication",
                      domain + "/" + design, sources+"|"+source_plan["history"],
                      "subject/period/nominal time/field/source ID", ids, SOURCE_TABLES, signal)
        item.update(public_contract=public + " + docs/source_review.md + docs/source_plan.json",
                    review_record="docs/coverage/reviews/source/README.md")
        yield item
    if repeat:
        course = read_json(repeat_plan)
        files = ["data/repeat/" + f for f in course["source_files"]]
        check(all((base / f).is_file() for f in files + ["docs/repeat_plan.md"]), name + " repeat sources")
        check(set(repeat) == REPEAT_TABLES | {"repeat_history"}, name + " repeat groups")
        summary, = gold["benchmark_evidence"]["repeat_inference"]
        item = record("02.repeat", "substudy", "paired 24-hour oral NCA", course["version"],
                      "|".join(files), "subject/day/dose_id/sample_id", repeat, REPEAT_TABLES,
                      f"n_pairs={summary['n_pairs']}")
        item.update(public_contract="docs/repeat_plan.md + docs/repeat_plan.json + solution_schema.json",
                    review_record=f"docs/coverage/reviews/{name}.md")
        yield item
    if trial:
        oral = plan["route"] == "ORAL"
        files = ["data/trial/outcomes.csv.gz"]
        if oral:
            files += ["data/trial/crossover.csv", "data/trial/crossover_source.json"]
        check(all((base / f).is_file() for f in files), name + " trial sources")
        check(read_json(contract).get("trial_substudy") == "trial_v1", name + " trial version")
        status, = gold["benchmark_evidence"]["trial_support"]
        item = record("11.trial", "substudy", "prospective regimen selection",
                      "trial_v1/" + ("oral_dropout" if oral else "iv_parallel"),
                      sources + "|" + "|".join(files), "subject/scenario/endpoint/choice",
                      TRIAL_TABLES, TRIAL_TABLES, f"selection_supported={status['selection_supported']}")
        item.update(public_contract=public + " + docs/trial_plan.md",
                    review_record="docs/coverage/reviews/trials/README.md")
        yield item
    if landmark:
        files = ["data/assignment.csv", "data/administration.csv"] + [
            f"data/landmark/{key}.csv" for key in ("participants", "administrations", "corrections", "events")]
        check(all((base / f).is_file() for f in files), name + " landmark sources")
        check(read_json(contract).get("landmark_substudy") == "landmark_088_v1", name + " landmark version")
        groups_088 = {g["id"] for g in groups if g.get("evidence") in LANDMARK_TABLES}
        check(groups_088 == LANDMARK_TABLES | {"landmark_event_trace"}, name + " landmark groups")
        signal = "|".join(key + "=" + str(gold["benchmark_evidence"]["landmark_"+key+"_model"][0]["n"])
                          for key in ("response", "safety"))
        item = record("04.landmark", "substudy", "day-14 exposure associations", "landmark_088_v1",
                      "|".join(files), "subject/record_id/event_id/day", groups_088, LANDMARK_TABLES, signal)
        item.update(public_contract=public + " + docs/landmark_plan.md",
                    review_record="docs/coverage/reviews/088/README.md")
        yield item
    if diagnostic:
        source = "data/diagnostic/samples.csv"
        check((base / source).is_file(), name + " diagnostic records")
        version = "diagnostic_174_v1"
        check(read_json(contract).get("diagnostic_substudy") == version, name + " diagnostic version")
        ids = {g["id"] for g in groups if g.get("evidence") in DIAGNOSTIC_TABLES}
        check(ids == DIAGNOSTIC_TABLES, name + " diagnostic groups")
        signal = "|".join(r["panel"]+"="+r["selected"] for r in gold["benchmark_evidence"]["diag_choice"])
        item = record("09.individual", "substudy", "individual residual model qualification", version,
                      source, "panel/subject/sample_id", ids, DIAGNOSTIC_TABLES, signal)
        item.update(public_contract=public + " + docs/diagnostic_plan.md",
                    review_record="docs/coverage/reviews/174/README.md")
        yield item
    if repeated_pk:
        version = "rp054_v1"
        files = [f"data/repeat_pk/{key}.csv" for key in ("participants", "administrations", "samples", "corrections")]
        check(all((base/f).is_file() for f in files), name + " repeat PK sources")
        check((base/"grader/validation/assays.csv").is_file(), name + " withheld assays")
        check(read_json(contract).get("repeat_pk_substudy") == version
              and read_json(base/"docs/repeat_pk.json")["version"] == version, name + " repeat version")
        ids = {g["id"] for g in groups if g.get("evidence") in RP_TABLES}
        check(ids == RP_TABLES, name + " repeat PK groups")
        selected = gold["benchmark_evidence"]["rp_choice"][0]["selected"]
        item = record("03.fit", "substudy", "repeated oral population PK", version,
                      "|".join(files), "subject/record/day", ids, RP_TABLES, "selected="+selected)
        item.update(public_contract=public + " + docs/repeat_pk.md + docs/repeat_pk.json",
                    generator_lineage="rp054_sources", review_record="docs/coverage/reviews/054/README.md",
                    next_action="Test fresh agents and separate adaptation from changing bioavailability")
        yield item
    if route_study:
        files = ["data/route151/"+key+".csv" for key in (
            "participants", "administrations", "pk", "corrections", "ada", "bridge", "qualification")]
        check(all((base/f).is_file() for f in files), name + " route sources")
        check(read_json(contract).get("route_substudy") == "route151_v1", name + " route version")
        ids = {g["id"] for g in groups if g.get("evidence") in ROUTE_TABLES}
        check(ids == ROUTE_TABLES, name + " route groups")
        bridge, = gold["benchmark_evidence"]["route_bridge"]
        signal = f'{bridge["status"]}|pairs={bridge["passing"]}/{bridge["pairs"]}'
        item = record("08.route", "substudy", "IV and SC exposure and timed ADA", "route151_v1",
                      "|".join(files), "subject/record/visit/pair", ids, ROUTE_TABLES, signal)
        item.update(public_contract=public + " + docs/route151.md",
                    review_record="docs/coverage/reviews/151/README.md")
        yield item
    if modeled:
        model = read_json(base / "docs/model_plan.json")
        declared = model["family"]
        if declared == "QSP":
            declared = "qsp_" + model["model_id"]
        check(declared == family, name + " family")
        files = ["data/model/" + f for f in model["source_files"]]
        check(all((base / f).is_file() for f in files), name + " substudy sources")
        code, label, keys = MODELS[family.split("_")[0]]
        scope = gold["benchmark_evidence"]["model_scope"]
        signals = sorted({row.get("code") or row.get("status") or row["profile_assessment"] for row in scope})
        groups = MODEL_GROUPS
        if pbpk_audit:
            groups = groups | PBPK_EVENT_GROUP
            keys += " and scenario_id/source_id"
            balance, = [g for g in truth["evidence_rubric"]["groups"] if g["id"]=="model_prediction"]
            check(balance.get("pbpk_balance_mg")==.0002, name + " amount closure")
            signals.append("accepted holdout events="+str(len(gold["benchmark_evidence"]["model_events"])))
        if audit:
            groups = groups | FORECAST_GROUPS
            keys += " and profile grid"
            signals.extend(sorted({r["decision"] for r in gold["benchmark_evidence"]["model_release"]}))
        yield record(code, "substudy", label, family, "|".join(files), keys, groups,
                     groups, "|".join(signals))


def csv_bytes(rows):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode()


def build():
    with (CALIBRATION / "bank_inventory.csv").open() as stream:
        tasks = list(csv.DictReader(stream))
    with (COVERAGE / "jobs.csv").open() as stream:
        jobs = {row.pop("job_id"): row for row in csv.DictReader(stream)}
    with gzip.open(CALIBRATION / "v3_full_reference_report.json.gz") as stream:
        results = json.load(stream)["results"]
    reports = {r["task_id"]: r["report"] for r in results}
    check(len(tasks) == len(reports) == len(results)
          and {t["task_id"] for t in tasks} == reports.keys(), "Different task rosters")
    rows = [row for task in tasks for row in case_rows(task, reports[task["task_id"]], jobs)]
    counts = defaultdict(Counter)
    for row in rows:
        counts[row["job_id"], row["design_id"], row["source_tier"]][row["reporting_band"]] += 1
    matrix = [dict(job_id=job, design_id=design, source_tier=tier,
                   easy=n["easy"], standard=n["standard"], hard=n["hard"], total=sum(n.values()))
              for (job, design, tier), n in sorted(counts.items())]
    return {"register.csv": csv_bytes(rows), "matrix.csv": csv_bytes(matrix)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate both coverage tables")
    args = parser.parse_args()
    for name, content in build().items():
        path = COVERAGE / name
        if args.write:
            path.write_bytes(content)
        elif path.read_bytes() != content:
            parser.error(f"Stale coverage file: {path}")
        print(f"{name}: {len(content.splitlines()) - 1} rows")


if __name__ == "__main__":
    main()
