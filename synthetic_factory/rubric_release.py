"""Build and verify rubric 3 task bundles in a staging directory."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from harness.replay_references import replay_reference
from harness.scorers.regulatory_grader import copy_public_inputs
from synthetic_factory.build_release import _compose_standalone
from synthetic_factory.expanded_workflow import expanded_sections
from synthetic_factory.decision_release import DECISION_TASKS, decision_sections, decision_prompt
from synthetic_factory.meal_release import install_meal, meal_sections
from synthetic_factory.pediatric_release import PED_CASES, install_pediatric, pediatric_sections
from synthetic_factory.source_release import SOURCE_CASES, install_source_review, source_sections
from synthetic_factory.route151_release import install_route151, route151_sections
from synthetic_factory.rp054_release import install_rp054, rp_sections
from synthetic_factory.diagnostic_sources import write_diagnostic
from synthetic_factory.diagnostic_release import diagnostic_sections
from synthetic_factory.landmark_sources import write_landmark
from synthetic_factory.landmark_release import landmark_sections, split_event_credit
from synthetic_factory.trial_release import TRIAL_MODULES, TRIAL_TASKS, install_trial, trial_sections
from synthetic_factory.repeat_release import extend_repeat_task, repeat_sections, split_pair_credit


REPLAY_INSTRUCTIONS = """
## Analysis replay

Set `execution_metadata.script_path` to the workspace-relative entry point, for example `run_analysis.py`.
The evaluator copies the entry point and declared helper code into a fresh copy of the inputs.
If the script uses local Python or R files, list each one in `execution_metadata.supporting_code`,
for example `["substudy.py", "lib/units.py"]`. Include any helpers imported by other helpers.
Use distinct workspace-relative .py or .R paths. Omit this field for a single-file analysis.
Generate both JSON outputs from scratch during replay.
"""
SUPPORTING_CODE = {
    "type": "array",
    "description": "Workspace-relative Python or R helper files needed by the entry point.",
    "items": {"type": "string", "minLength": 1},
    "uniqueItems": True,
}


COMMON_MODULES = [
    "reference_exposure", "tail_review", "clinical_crossover", "diagnostic_challenge",
    "trial_scenarios", "reference_workflow", "domain_evidence", "pk_domain_evidence",
    "nca_sensitivity", "clinical_support", "crossover_robustness", "decision_sensitivity", "ada_landmarks",
    "d7_support", "expanded_workflow",
]
MODEL_DIMENSIONS = {
    "model_scope": ("analysis_population", 3),
    "model_fit": ("calculation", 3),
    "model_prediction": ("diagnostics", 3),
}


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _unchanged(old, new):
    if type(old) is not type(new):
        return False
    if isinstance(old, dict):
        return old.keys() == new.keys() and all(_unchanged(old[key], new[key]) for key in old)
    if isinstance(old, list):
        return len(old) == len(new) and all(_unchanged(a, b) for a, b in zip(old, new))
    if isinstance(old, float):
        return math.isclose(old, new, rel_tol=1e-7, abs_tol=1e-9)
    return old == new


def _add_model(target, row, sections):
    from synthetic_factory.release_substudy import build_release_substudy

    family = row["conversion_family"]
    plan, tables = build_release_substudy(row["task_id"], row["tier"], family.split("_", 1)[0])
    plan["model_kind"] = family.split("_", 1)[0]
    if set(plan["source_files"]) != set(tables):
        raise ValueError(f"Model file declaration mismatch for {row['task_id']}.")
    destination = target / "data/model"
    destination.mkdir(exist_ok=True)
    if set(path.name for path in destination.iterdir()) - tables.keys():
        raise ValueError(f"Unexpected existing model data for {row['task_id']}.")
    for name, frame in tables.items():
        if Path(name).name != name or not name.endswith(".csv"):
            raise ValueError(f"Invalid model input filename {name!r}.")
        frame.to_csv(destination / name, index=False, float_format="%.17g")
    _save_json(target / "docs/model_plan.json", plan)
    dimensions = dict(MODEL_DIMENSIONS)
    if "model_events" in plan["model_sections"]:
        dimensions["model_events"] = ("calculation", 4)
    if "forecast_audit" in plan:
        dimensions.update(model_profile=("calculation", 4), model_envelope=("diagnostics", 4),
                          model_release=("diagnostics", 5))
    for name, (dimension, weight) in dimensions.items():
        sections[name] = {
            **plan["model_sections"][name], "dimension": dimension, "weight": weight,
            "instructions": f"Produce {name} for the separately scoped model substudy, as specified in model_plan.json.",
        }
    return family


def _evidence_schema(sections):
    tables = {}
    for name, section in sections.items():
        fields = section["properties"]
        tables[name] = {
            "type": "array",
            "items": {"type": "object", "properties": fields, "required": list(fields),
                      "additionalProperties": False},
        }
    return {"type": "object", "properties": tables, "required": list(tables), "additionalProperties": False}


def _rubric(sections, metrics, previous=None):
    prior_groups = (previous or {}).get("groups", [])
    by_id = {group["id"]: group for group in prior_groups}
    groups = []
    for name, section in sections.items():
        prior = by_id.get(name, {})
        group = {"id": name, "dimension": section["dimension"], "weight": section.get("weight", prior.get("weight", 1)),
                 "evidence": name, "keys": section["keys"], "reference_rows": True}
        for qualifier in ("relative_tolerance", "absolute_tolerance", "exact", "allow_partial_for_null_fields",
                          "required_metrics", "depends_on", "trial_comparison", "pbpk_balance_mg"):
            if qualifier in section:
                group[qualifier] = section[qualifier]
            elif qualifier in prior:
                group[qualifier] = prior[qualifier]
        groups.append(group)
    metric_groups = [group for group in prior_groups if "metrics" in group and group["id"] != "prespecified_metrics"]
    groups.extend(metric_groups)
    covered = {name for group in metric_groups for name in group["metrics"]}
    remaining = [name for name in metrics if name not in covered]
    if remaining:
        groups.append({"id": "prespecified_metrics", "dimension": "calculation", "weight": 2,
                       "metrics": remaining})
    return {"version": 3, "groups": groups}


def _stage_standard(task, target, plan, row, modeled, program, truth):
    task_id = row["task_id"]
    sections = expanded_sections(plan, row["proposed_difficulty"])
    public_contract = {"difficulty": row["proposed_difficulty"], "sections": sections}
    if task_id == "d5_tiera_113":
        install_meal(target)
        sections.update(meal_sections())
        public_contract["meal_substudy"] = "meal_113_v1"
    if task_id in PED_CASES:
        install_pediatric(target)
        iv = task_id == "d4_tierc_107"
        if iv:
            # Retain the narrower original 107 contract and its three metric groups.
            sections.clear()
            sections["stratified_exposure_population"] = dict(
                keys=["usubjid"], dimension="analysis_population", weight=3,
                instructions="Include all first-period subjects with evaluable AUC per actual mg. "
                             "Use ADULT for adult reference and PEDIATRIC for anyone else.",
                properties={"usubjid": {"type": "string"}, "stratum": {"type": "string"}})
        sections.update(pediatric_sections(iv))
        public_contract["pediatric_review"] = "ped_bridge_v1"
    if task_id in SOURCE_CASES:
        install_source_review(target)
        sections.update(source_sections())
        public_contract["source_review"] = "source_review_v1"
    if task_id == "d3_tierc_088":
        write_landmark(target)
        sections.update(landmark_sections())
        public_contract["landmark_substudy"] = "landmark_088_v1"
        metadata = target / "task.yaml"
        text = metadata.read_text()
        if "landmark_substudy:" not in text:
            metadata.write_text(text.replace("- docs/evaluation_contract.json",
                                             "- docs/evaluation_contract.json\n- docs/landmark_plan.md")
                                .rstrip()+"\nlandmark_substudy: landmark_088_v1\n")
    if task_id == "d6_tierc_151":
        install_route151(target)
        sections.update(route151_sections())
        public_contract["route_substudy"] = "route151_v1"
        public_contract["route_plan"] = dict(
            folder="data/route151", window_h=336, dose_mg=200, predose_h=[-12, 0],
            alpha=.10, contrast="SC/IV", method="parallel_log_Welch",
            panel_min_pairs=30, level_min_pairs=10, max_pair_pct=20, min_fraction=.80,
            min_level_fraction=.70, late_after_h=168, baseline_h=[-48, 0], baseline_end_inclusive=False,
            visit_windows_h={"W3": [456, 552], "W6": [936, 1080], "W12": [1920, 2112]})
    if task_id == "d2_tierc_054":
        install_rp054(target)
        # Rebuild the companion groups without inheriting obsolete cross-partition gates.
        truth["evidence_rubric"]["groups"] = [g for g in truth["evidence_rubric"]["groups"]
                                               if not g["id"].startswith("rp_")]
        sections.update(rp_sections())
        public_contract["repeat_pk_substudy"] = "rp054_v1"
    if task_id == "d7_tierc_174":
        write_diagnostic(target)
        sections.update(diagnostic_sections())
        public_contract["diagnostic_substudy"] = "diagnostic_174_v1"
        metadata = target / "task.yaml"
        text = metadata.read_text()
        if "diagnostic_substudy:" not in text:
            metadata.write_text(text.replace("- docs/evaluation_contract.json",
                                             "- docs/evaluation_contract.json\n- docs/diagnostic_plan.md")
                                .rstrip()+"\ndiagnostic_substudy: diagnostic_174_v1\n")
    if task_id in TRIAL_TASKS:
        install_trial(target)
        sections.update(trial_sections())
        public_contract["trial_substudy"] = "trial_v1"
    if modeled:
        public_contract["modeled_substudy"] = _add_model(target, row, sections)
    if task_id in DECISION_TASKS:
        sections.update(decision_sections(task_id))
        public_contract["decision_review"] = "claims_v2"
    _save_json(target / "docs/evaluation_contract.json", public_contract)
    schema = _read_json(task / "solution_schema.json")
    schema["properties"]["execution_metadata"]["properties"]["supporting_code"] = SUPPORTING_CODE
    schema["properties"]["benchmark_evidence"] = _evidence_schema(sections)
    _save_json(target / "solution_schema.json", schema)

    old_prompt = (task / "prompt.md").read_text()
    for previous in ("\n\n## Rubric 3 evidence", "\n\nGenerate `benchmark_evidence`", "\n\n## Analysis replay"):
        old_prompt = old_prompt.split(previous, 1)[0]
    prompt = (
        old_prompt.rstrip() + "\n\n## Rubric 3 evidence\n\n"
        "Write `benchmark_evidence` in solution.json. Derive its tables using the definitions, keys and units "
        "in docs/evaluation_contract.json. See solution_schema.json for field types and nulls. "
        "Apply each analysis population to the corresponding output.\n"
    )
    if modeled:
        prompt += (
            "\nComplete the separately scoped model substudy in docs/model_plan.json with data/model/. "
            "Use the declared calibration and prediction partitions. Keep supported inference and identify "
            "which parameters or predictions the supplied evidence cannot support.\n"
        )
    if task_id in {"d7_tierc_179", "d7_tierc_180"}:
        prompt += ("\nAudit both PBPK holdouts in model_events using the recorded event times. "
                   "Check mass conservation from reported amounts. Your program may be replayed after "
                   "a missing source value is received. See docs/model_plan.json.\n")
    if task_id in {"d3_tierc_082", "d3_tierc_085"}:
        prompt += ("\nFor the additional QSP schedules report model_profile, model_envelope and model_release. "
                   "Justify each pointwise release through its joint fit bounds. Refit after sample losses.\n")
    if task_id in TRIAL_TASKS:
        prompt += ("\nAlso complete the separate prospective trial exercise using docs/trial_plan.md "
                   "and data/trial/. Add its seven tables to benchmark_evidence. "
                   "Keep all original metrics and operational counts scoped to the original study.\n")
    if task_id == "d3_tierc_088":
        prompt += ("\nAlso analyze the new longitudinal cohort in data/landmark/ following docs/landmark_plan.md. "
                   "Add the six landmark tables to benchmark_evidence. Keep the original study metrics, "
                   "sample actions and operations scoped to the isolated occasions.\n")
    if task_id == "d7_tierc_174":
        prompt += ("\nAlso complete the independent individual diagnostic exercise in docs/diagnostic_plan.md "
                   "with data/diagnostic/. Add all five diag_ tables to benchmark_evidence. Keep historical "
                   "metrics, sample actions and operational counts scoped to the original study.\n")
    if task_id == "d2_tierc_054":
        prompt += ("\nAlso analyze the separate repeated-dose cohort using docs/repeat_pk.md, docs/repeat_pk.json "
                   "and data/repeat_pk/. Supply all six rp_ tables. Keep original metrics, operations and "
                   "exclusion accounting scoped to the isolated occasions. Validation outcomes are withheld.\n")
    if task_id == "d6_tierc_151":
        prompt = prompt.replace("treatment-emergent ADA counts", "observed postbaseline ADA counts")
        prompt += ("\nAlso analyze the separate IV and SC cohort using data/route151/ and docs/route151.md. "
                   "Add its seven route_ tables. Keep the original metrics, ledger counts and exclusion log "
                   "scoped to the original IV study. Its observed ADA flags have a different definition.\n")
    if task_id == "d5_tiera_113":
        prompt += ("\nAlso analyze the separate randomized food-effect crossover in data/meal using "
                   "docs/meal.md and docs/meal.json. Report all six meal_ tables. Your unchanged code "
                   "may be replayed after a meal timestamp correction. Keep the original DDI separate.\n")
    if task_id in PED_CASES:
        prompt = prompt.replace("**Study context:**", "**Illustrative historical indication only:**")
        prompt += ("\nUse docs/pediatric.md, docs/pediatric.json and data/pediatric/ to supply the ped_ "
                   "tables for the historical and independent studies. Assess the historical metrics and clinical "
                   "target availability separately. The new exercise bounds have no clinical interpretation. "
                   "Source release, sampling and model support can change during replay.\n")
    if task_id in SOURCE_CASES:
        prompt += ("\nReconstruct the dated specimen decisions in docs/source_review.md using "
                   "docs/source_plan.json and data/source/history.csv. Add all five source_ tables. "
                   "Use period-one SEQUENCE for D1. Keep the original answers on the original adjudications. "
                   "Your unchanged analysis may be rerun with reordered or withdrawn source events.\n")
    if task_id in DECISION_TASKS:
        prompt += decision_prompt(task_id)
    prompt += REPLAY_INSTRUCTIONS
    (target / "prompt.md").write_text(prompt, encoding="utf-8")
    truth["evidence_rubric"] = _rubric(sections, truth["expected_metrics"], truth.get("evidence_rubric"))
    return sections


def _build_one(job):
    source, out, row, modeled, program = job
    task_id = row["task_id"]
    task = source / "tasks" / task_id
    target = out / "tasks" / task_id
    shutil.copytree(task, target)
    plan = _read_json(task / "docs/analysis_plan.json")
    truth = _read_json(task / "grader/ground_truth.json")
    solution_path = Path("grader/gold_solution/solution.json")
    original = _read_json(task / solution_path)
    if task_id == "d1_tiera_006":
        program = extend_repeat_task(target)
        extra = repeat_sections()
        schema = _read_json(task / "solution_schema.json")
        evidence = schema["properties"]["benchmark_evidence"]
        sections = evidence["properties"]
        sections.update(_evidence_schema(extra)["properties"])
        evidence["required"] = list(sections)
        _save_json(target / "solution_schema.json", schema)
        groups = truth["evidence_rubric"]["groups"]
        truth["evidence_rubric"]["groups"] = ([g for g in groups if g["id"] not in extra]
                                               + _rubric(extra, {})["groups"])
    else:
        sections = _stage_standard(task, target, plan, row, modeled, program, truth)
        if task_id == "d5_tiera_113":
            program = _compose_standalone(COMMON_MODULES + ["meal"], "evaluate_expanded_task")
        if task_id in PED_CASES:
            program = _compose_standalone(COMMON_MODULES + ["pediatric"], "evaluate_expanded_task")
        if task_id in SOURCE_CASES:
            program = _compose_standalone(COMMON_MODULES + ["source_review"], "evaluate_expanded_task")
        if task_id == "d3_tierc_088":
            program = _compose_standalone(COMMON_MODULES + ["landmark"], "evaluate_expanded_task")
        if task_id == "d6_tierc_151":
            program = _compose_standalone(COMMON_MODULES + ["route151"], "evaluate_expanded_task")
        if task_id == "d2_tierc_054":
            program = _compose_standalone(COMMON_MODULES + ["rp054"], "evaluate_expanded_task")
        if task_id == "d7_tierc_174":
            program = _compose_standalone(COMMON_MODULES + ["diagnostic"], "evaluate_expanded_task")
        if task_id in TRIAL_TASKS:
            program = _compose_standalone(COMMON_MODULES + TRIAL_MODULES, "evaluate_expanded_task")
        if task_id in DECISION_TASKS:
            modules = TRIAL_MODULES if task_id in TRIAL_TASKS else []
            program = _compose_standalone(COMMON_MODULES + modules + ["decision_claims"], "evaluate_expanded_task")
    (target / "grader/gold_solution/run_analysis.py").write_text(program, encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="pmx-rubric-release-") as name:
        workspace = Path(name)
        copy_public_inputs(target, workspace)
        (workspace / "run_analysis.py").write_text(program, encoding="utf-8")
        proc = subprocess.run([sys.executable, "run_analysis.py"], cwd=workspace, capture_output=True, text=True,
                              timeout=120)
        if proc.returncode:
            raise RuntimeError(f"{task_id} execution failed: {proc.stderr[-2000:]}")
        result = _read_json(workspace / "solution.json")
        for field in ("metrics", "operations_review", "data_exclusion_log", "pk_tail_review"):
            if not _unchanged(original.get(field), result.get(field)):
                raise ValueError(f"{task_id} legacy {field} differs after migration.")
        if task_id in DECISION_TASKS:
            for key, rows in original["benchmark_evidence"].items():
                if not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Historical decision evidence changed for {key}")
        if result["benchmark_evidence"].keys() != sections.keys():
            raise ValueError(f"{task_id} evidence fields differ from the public plan.")
        if task_id in {"d3_tierc_082", "d3_tierc_085"}:
            for key, rows in original["benchmark_evidence"].items():
                if key not in {"model_profile", "model_envelope", "model_release"} and not _unchanged(
                        rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical QSP evidence {key}")
        if task_id in {"d7_tierc_179", "d7_tierc_180"}:
            for key, rows in original["benchmark_evidence"].items():
                if key != "model_events" and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed existing PBPK evidence {key}")
        if task_id == "d5_tiera_113":
            for key, rows in original["benchmark_evidence"].items():
                if key not in meal_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical DDI evidence {key}")
        if task_id in PED_CASES:
            for key, rows in original["benchmark_evidence"].items():
                if not key.startswith("ped_") and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical pediatric evidence {key}")
        if task_id in SOURCE_CASES:
            for key, rows in original["benchmark_evidence"].items():
                if key not in source_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical study evidence {key}")
        if task_id == "d3_tierc_088":
            split_event_credit(truth, result)
            for key, rows in original["benchmark_evidence"].items():
                if key not in landmark_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical PD evidence {key}")
        if task_id == "d6_tierc_151":
            for key, rows in original["benchmark_evidence"].items():
                if key not in route151_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical D6 evidence {key}")
        if task_id == "d2_tierc_054":
            for key, rows in original["benchmark_evidence"].items():
                if key not in rp_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical D2 evidence {key}")
        if task_id == "d7_tierc_174":
            for key, rows in original["benchmark_evidence"].items():
                if key not in diagnostic_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical PK diagnostic evidence {key}")
        if task_id in TRIAL_TASKS:
            for key, rows in original["benchmark_evidence"].items():
                if key not in trial_sections() and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed historical trial evidence {key}")
        if task_id == "d1_tiera_006":
            split_pair_credit(truth, result)
            for key, rows in original["benchmark_evidence"].items():
                if key not in extra and not _unchanged(rows, result["benchmark_evidence"][key]):
                    raise ValueError(f"Changed legacy NCA table {key}")
        _save_json(target / solution_path, result)
    _save_json(target / "grader/ground_truth.json", truth)
    report = replay_reference(target)
    if report["final_score"] != 100 or report["failure_classes"] or report["hard_gates_triggered"]:
        report_file = target / "failure.json"
        _save_json(report_file, report)
        raise ValueError(f"{task_id} staged reference failed. Report: {report_file}")
    return {"task_id": task_id, "difficulty": row["proposed_difficulty"], "model": modeled,
            "evidence_tables": len(sections), "score": report["final_score"]}


def _build_with_report(job):
    try:
        return _build_one(job)
    except (ValueError, RuntimeError, OSError, KeyError, subprocess.TimeoutExpired) as error:
        return {"task_id": job[2]["task_id"], "error": str(error)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--task", action="append", help="Build only the named task. Repeat to select more tasks.")
    parser.add_argument("--refresh-existing", action="store_true", help="Rebuild explicitly selected rubric 3 cases.")
    parser.add_argument("--models", action="store_true", help="Build the 18 modeled substudies.")
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    with (args.source / "docs/calibration/v3_upgrade_inventory.csv").open(encoding="utf-8", newline="") as source:
        inventory = list(csv.DictReader(source))
    rows = {row["task_id"]: row for row in inventory}
    if args.task and (unknown := set(args.task) - rows.keys()):
        parser.error(f"Unknown task IDs: {', '.join(sorted(unknown))}")
    if args.refresh_existing and (not args.task or args.models):
        parser.error("--refresh-existing requires --task and the clinical scope.")
    selected = [row for row in rows.values()
                if (not args.task or row["task_id"] in args.task)
                and (bool(row["conversion_family"]) if args.models else
                     args.refresh_existing or "evidence_rubric" not in _read_json(args.source / "tasks" / row["task_id"] / "grader/ground_truth.json"))]
    if not selected or args.jobs < 1:
        parser.error("The task selection and job count must be nonempty.")
    args.out.mkdir(parents=True, exist_ok=False)
    programs = {kind: _compose_standalone(
        COMMON_MODULES + ["release_" + kind, "release_substudy"] if kind else COMMON_MODULES,
        "evaluate_modeled_task" if kind else "evaluate_expanded_task",
    ) for kind in (("pbpk", "poppk", "qsp") if args.models else ("",))}
    jobs = [
        (args.source, args.out, row, args.models, programs[row["conversion_family"].split("_", 1)[0] if args.models else ""])
        for row in selected
    ]
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        run = list(executor.map(_build_with_report, jobs))
    _save_json(args.out / "reference_summary.json", run)
    failures = [item for item in run if "error" in item]
    for item in failures:
        print(f"{item['task_id']}: {item['error']}", file=sys.stderr)
    print(f"Verified {len(run) - len(failures)}/{len(run)} staged rubric 3 task references.")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
