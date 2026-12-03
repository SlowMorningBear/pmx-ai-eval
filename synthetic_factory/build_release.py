"""Generate a calibrated, reviewable synthetic benchmark in a new directory."""

from __future__ import annotations

import argparse
import ast
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pandas as pd
import yaml

from harness.scorers.contracts import METRIC_ALIASES, SAMPLE_EXCLUSION_CODES
from harness.scorers.regulatory_grader import grade_workspace
from synthetic_factory.build_catalog import _select_clinically_aligned_design, DOMAIN_META
from synthetic_factory.build_tasks import COMMON_SOLUTION_SCHEMA
from synthetic_factory.calibrated_studies import generate_calibrated_study
from synthetic_factory.clinical_records import OPERATIONS_DESCRIPTIONS, write_clinical_records
from synthetic_factory.core_simulators.disease_matrix import attach_disease_biomarkers
from synthetic_factory.defect_injectors.retained_tail_issues import inject_retained_tail_issues
from synthetic_factory.defect_injectors.tier_injectors import inject_tier_b_imperfections, inject_tier_c_messy_raw
from synthetic_factory.diagnostic_challenge import _D7_IDENTIFIABILITY, diagnostic_challenge_plan
from synthetic_factory.doc_generators.spec_protocol_gen import generate_data_spec
from synthetic_factory.tail_review_contract import TAIL_REVIEW_GUIDE, with_tail_review
from synthetic_factory.trial_scenarios import exposure_scenario_plan


DOMAINS = {
    "D1": ("Data assembly and noncompartmental exposure", "Compute period-1 Cmax and AUClast, a common-window AUC, and the count with a reliable terminal extrapolation."),
    "D2": ("Population PK data review and exposure screening", "Estimate dose-normalized exposure, and regress log dose-normalized AUC on log weight and log renal function. This task measures preprocessing and apparent exposure associations."),
    "D3": ("Longitudinal PK/PD and exposure response", "Analyze the randomized dose cohorts. Compare within-subject biomarker changes and the time of the PD extremum against PK Tmax. Report dose-normalized exposure."),
    "D4": ("Observed exposure in special populations", "Compare dose-normalized observed exposure across the declared organ or age strata. Assess whether a clinical decision target is supported."),
    "D5": ("Paired crossover exposure comparison", "Use complete eligible randomized pairs. Estimate period-adjusted test/reference AUClast and Cmax with 90% confidence intervals. Apply the prespecified decision appropriate to the design."),
    "D6": ("Biologic exposure and longitudinal immunogenicity review", "Summarize first-dose exposure, second-cycle predose, and treatment-emergent ADA counts. Evaluate what the available endpoints support."),
    "D7": ("Held-out structural PK diagnostics", "Check the supplied starter assumptions, fit the specified structural candidate on training median summaries, and report its held-out log-concentration error. Document the design's identifiability limitation."),
    "D8": ("Prespecified exposure-attainment scenarios", "Use directly observed eligible dose cohorts to estimate exposure attainment and uncertainty. Report unsupported doses and apply the public scenario decision rule."),
}

METRIC_CODES = {
    "model_scope": ("DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN",),
    "dose_decision": ("NO_CLINICAL_TARGET_PRESPECIFIED",),
    "decision": ("MEETS_PRESPECIFIED_BE_CRITERIA", "BE_CRITERIA_NOT_ESTABLISHED",
                 "EXPOSURE_RATIOS_ONLY", "INSUFFICIENT_PAIRED_EVIDENCE"),
    "rp2d_status": ("NO_COMPARATIVE_BENEFIT_RISK_ENDPOINTS",),
    "fit_status": ("AGGREGATE_FIT_COMPLETE", "INSUFFICIENT_DATA", "OPTIMIZER_DID_NOT_COMPLETE"),
    "identifiability_limit": (*_D7_IDENTIFIABILITY.values(), None),
    "attainment_decision": ("SUPPORTED_EXERCISE_DOSE", "NO_SUPPORTED_DOSE"),
}


def _dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _standalone_source(domain):
    modules = ["reference_exposure", "tail_review", "clinical_crossover", "diagnostic_challenge", "trial_scenarios", "reference_workflow"]
    return _compose_standalone(modules, "evaluate_release_task")


def _compose_standalone(modules, entry_point):
    root = Path(__file__).resolve().parent
    imports, bodies = {}, []
    for module in modules:
        source = (root / f"{module}.py").read_text(encoding="utf-8")
        tree = ast.parse(source)
        for node in tree.body:
            if isinstance(node, ast.ImportFrom) and (node.module or "").startswith(("synthetic_factory", "__future__")):
                continue
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                statement = ast.get_source_segment(source, node)
                imports[statement] = None
            elif not (isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant)):
                decorators = getattr(node, "decorator_list", [])
                bodies.append(
                    "\n".join(source.splitlines()[decorators[0].lineno - 1:node.end_lineno])
                    if decorators else ast.get_source_segment(source, node)
                )
    return (
        '"""Standalone reference. Run with the exported task inputs."""\n\nfrom __future__ import annotations\n'
        + "\n".join(imports) + "\n\n" + "\n\n".join(bodies)
        + f'\n\nif __name__ == "__main__":\n    {entry_point}(Path(__file__).resolve().parent, True)\n'
    )


def _schema(solution, tier, *, release_contract=False):
    import copy

    schema = with_tail_review(COMMON_SOLUTION_SCHEMA) if tier in {"B", "C"} else copy.deepcopy(COMMON_SOLUTION_SCHEMA)
    scalar = {"type": ["number", "string", "null"]}
    schema["properties"]["metrics"] = {
        "type": "object", "required": list(solution["metrics"]), "additionalProperties": False,
        "properties": {key: scalar for key in solution["metrics"]},
    }
    schema["required"].append("operations_review")
    schema["properties"]["operations_review"] = {
        "type": "object", "required": list(solution["operations_review"]), "additionalProperties": False,
        "properties": {k: {"type": "integer", "minimum": 0} for k in solution["operations_review"]},
    }
    item = schema["properties"]["data_exclusion_log"]["items"]
    item["required"].extend(["period", "nominal_h"])
    item["properties"].update({"period": {"type": "integer", "minimum": 1}, "nominal_h": {"type": "number", "minimum": 0}})
    if release_contract:
        schema["properties"]["task_id"] = {"const": solution["task_id"]}
        metrics = schema["properties"]["metrics"]["properties"]
        for key in metrics:
            if key in METRIC_CODES:
                metrics[key] = {"enum": [*METRIC_CODES[key], *METRIC_ALIASES.get(key, {})]}
        for key, definition in OPERATIONS_DESCRIPTIONS.items():
            schema["properties"]["operations_review"]["properties"][key]["description"] = definition
        item["properties"]["action_taken"] = {"enum": sorted(SAMPLE_EXCLUSION_CODES)}
    return schema


def _build_task(job):
    catalog_entry, root, seed_base, local_idx = job
    old = catalog_entry
    task_id, domain, tier = old["task_id"], old["domain"], old["tier"]
    global_idx = int(task_id[-3:])
    seed = seed_base + global_idx * 17
    study_id = "PMX-" + task_id.upper().replace("_", "-")
    indication, arch, _ = _select_clinically_aligned_design(domain, tier, global_idx, local_idx)
    task = root / "tasks" / task_id
    for name in ("data", "docs", "grader/gold_solution"):
        (task / name).mkdir(parents=True)
    mechanism = old["pk_mechanism"]
    clean, config = generate_calibrated_study(domain, arch, mechanism, seed, study_id, local_idx, tier, indication.indication)
    clean = attach_disease_biomarkers(clean, indication, seed=seed)
    lloq = config["lloq_ng_ml"]
    config.update(task_id=task_id, domain=domain, mechanism=mechanism, tier=tier, seed=seed,
                  provenance="synthetic", split=old["split"])
    if domain == "D8":
        config["scenario"] = exposure_scenario_plan(mechanism, scenario=config.pop("scenario_override", None))
    if domain == "D7":
        config["diagnostic"] = diagnostic_challenge_plan(mechanism)
    if tier == "B":
        data, manifest = inject_tier_b_imperfections(clean, seed)
    elif tier == "C":
        data, manifest = inject_tier_c_messy_raw(clean, seed, 2, 1, 2, lloq)
    else:
        data, manifest = clean, []
    tail = []
    if tier in {"B", "C"}:
        data, tail = inject_retained_tail_issues(data, tier=tier, seed=seed, lloq=lloq, reconciliation_manifest=manifest)
        (task / "docs/retained_pk_review.md").write_text(
            TAIL_REVIEW_GUIDE + "\nApply the adjudicated exclusions in `data/sample_adjudication.csv` "
            "before screening unresolved observations or computing the tail sensitivity. "
            f"The reported source records remain unchanged.\n\nAssay LLOQ: {lloq:g} ng/mL.\n"
        )
    prefix = {"B": "pkpd_imperfect_clinical", "C": "raw_edc_extract"}.get(tier, "pkpd_clean")
    large = len(data) >= 10000
    data_file = f"data/{prefix}.csv" + (".gz" if large else "")
    # Values remain as delivered. Independent documented decisions travel in
    # the source sidecars rather than overwriting the input concentration.
    data.to_csv(task / data_file, index=False, compression={"method": "gzip", "mtime": 0} if large else None)
    config = write_clinical_records(task, clean, data_file, manifest, config)
    title, goal = DOMAINS[domain]
    period_count = int(clean["PERIOD"].nunique())
    subject_count = int(clean["USUBJID"].nunique())
    levels = config.get("dose_levels")
    dose_text = f"{', '.join(f'{d:g}' for d in levels)} {config['dose_basis']}" if levels else "Weight-based synthetic doses as recorded"
    protocol = (
        f"# Synthetic protocol excerpt · {study_id}\n\n"
        f"- Population context: {indication.indication}. All records and circumstances are simulated.\n"
        f"- Design: {config['dose_comparison']}, {subject_count} subjects, {period_count} recorded period(s).\n"
        f"- Regimen: {config['route']}, {dose_text}, occasion spacing {config['occasion_spacing_h']:g} h.\n"
        f"- PK assay reporting limit: {lloq:g} ng/mL.\n"
        "- Analysis is defined by the prospective `analysis_plan.md` and source ledgers. "
        "See `administration.csv` for actual dosing, including protocol-permitted modifications. "
        "See `assignment.csv` for treatment sequence and analysis cohort, and `sample_adjudication.csv` for confirmed sample decisions.\n"
    )
    (task / "docs/protocol_summary.md").write_text(protocol)
    if not old["missing_spec"]:
        (task / "docs/data_spec.md").write_text(generate_data_spec(tier, domain, lloq, raw_crf=tier == "C"))
    if domain == "D7":
        starter = root / "starter_model.R"
        (task / "starter_model").mkdir()
        shutil.copy2(starter, task / "starter_model/broken_model.R")
    entry = {**old, "data_file": data_file, "n_rows": len(data), "n_cols": len(data.columns),
             "n_subjects": subject_count, "n_defects": len(manifest), "study_phase": "Synthetic PK exercise"}
    scope = config["mechanism_scope"]
    meta = {
        "task_id": task_id, "title": title, "domain": domain, "domain_name": title,
        "tier": tier, "split": old["split"], "seed": seed, "data_file": data_file,
        "clinical_design": {
            "archetype": old["archetype"], "specialty_id": old["specialty_id"],
            "indication": indication.indication, "pk_mechanism": mechanism,
            "n_subjects": subject_count, "n_cycles_or_periods": period_count,
            "n_rows": len(data), "n_cols": len(data.columns), "route": config["route"], "regimen": config["regimen"],
        },
        "regulatory_metadata": {"context_of_use": goal, "model_risk": "SYNTHETIC_EDUCATIONAL"},
        "docs_present": [str(p.relative_to(task)) for p in sorted((task / "docs").iterdir())],
    }
    (task / "task.yaml").write_text(yaml.safe_dump(meta, sort_keys=False))
    program = _standalone_source(domain)
    gold = task / "grader" / "gold_solution"
    (gold / "run_analysis.py").write_text(program, encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="pmx-reference-") as temp:
        ws = Path(temp)
        for path in ("data", "docs", "starter_model"):
            if (task / path).is_dir():
                shutil.copytree(task / path, ws / path)
        shutil.copy2(gold / "run_analysis.py", ws / "run_analysis.py")
        proc = subprocess.run([sys.executable, "run_analysis.py"], cwd=ws, capture_output=True, text=True, timeout=120)
        if proc.returncode:
            raise RuntimeError(f"{task_id}: {proc.stderr}")
        result = json.loads((ws / "solution.json").read_text())
        for name in ("solution.json", "script_metrics.json", "analysis_summary.json", "analysis_subject_period.csv.gz", "sample_disposition.csv"):
            shutil.copy2(ws / name, gold / name)
        tolerances = {k: 0 if type(v) is int else .01 for k, v in result["metrics"].items()
                      if type(v) in {int, float}}
        truth = {
            "task_id": task_id, "tier": tier, "domain": domain, "split": old["split"], "seed": seed,
            "expected_metrics": result["metrics"], "tolerances_rpe": tolerances,
            "expected_operations_review": result["operations_review"],
            "expected_sample_actions": result["data_exclusion_log"],
            "planted_defects": manifest, "retained_pk_issues": tail,
            "requires_assumption_disclosure": tier in {"B", "C"},
        }
        if "pk_tail_review" in result:
            truth["expected_pk_tail_review"] = result["pk_tail_review"]
        _dump(task / "grader/ground_truth.json", truth)
        _dump(task / "solution_schema.json", _schema(result, tier, release_contract=True))
        grade = grade_workspace(task, ws)
        if grade["final_score"] != 100.0 or grade["hard_gates_triggered"]:
            raise ValueError(f"{task_id}: reference validation failed: {grade}")
    outputs = ", ".join(f"`{k}`" for k in result["metrics"])
    (task / "prompt.md").write_text(
        f"# {title}\n\nThis is the synthetic agent benchmark task `{task_id}`.\n\n"
        f"**Study context:** {indication.indication}. **Scope:** {scope}.\n\n"
        f"{goal}\n\n"
        "Use the exported study records, protocol, and prespecified analysis plan. Produce an executable "
        f"analysis and `solution.json` with `metrics` containing {outputs}. "
        "Your main script must create both `solution.json` and `script_metrics.json` on a clean run. "
        "The latter must contain the same flat metric keys and values as the solution's `metrics`. "
        "Record sample actions and population accounting under the provided schema. "
        "Keep unresolved data in the observed analysis and disclose assumptions.\n"
    )
    (task / "grader/regulatory_review_note.md").write_text(
        f"# Verification record · {task_id}\n\n"
        "- The standalone reference was run on the exported synthetic inputs with no grader directory.\n"
        "- The plan, per-subject and period summaries, confirmed sample decisions, and diagnostics provide analysis traceability.\n"
        "- The exercise results have the scope specified in the analysis plan. No regulatory endorsement is implied.\n"
    )
    return entry


def build_release(base_repo, output, workers):
    base_repo, output = Path(base_repo).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError(f"Choose a new release staging directory: {output}")
    output.mkdir(parents=True)
    from synthetic_factory.build_catalog import BROKEN_STARTER_R
    starter = output / "starter_model.R"
    starter.write_text(BROKEN_STARTER_R)
    source = json.loads((base_repo / "catalog.json").read_text())
    current = Counter()
    jobs = []
    for entry in source["tasks"]:
        key = entry["tier"], entry["domain"]
        current[key] += 1
        jobs.append((entry, output, source["base_seed"], current[key]))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        catalog = []
        for index, entry in enumerate(pool.map(_build_task, jobs), 1):
            catalog.append(entry)
            if index % 10 == 0:
                print(f"Reference replay: {index}/{len(jobs)}", flush=True)
    starter.unlink()
    result = {
        "version": "2.1.0", "base_seed": source["base_seed"], "total_tasks": len(catalog),
        "total_rows_across_benchmark": sum(t["n_rows"] for t in catalog),
        "min_subjects": min(t["n_subjects"] for t in catalog),
        "max_subjects": max(t["n_subjects"] for t in catalog),
        "min_rows": min(t["n_rows"] for t in catalog),
        "max_rows": max(t["n_rows"] for t in catalog), "tasks": catalog,
    }
    _dump(output / "catalog.json", result)
    print(f"Generated and replayed {len(catalog)} calibrated tasks with {result['total_rows_across_benchmark']:,} input rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2)
    cli = parser.parse_args()
    build_release(cli.repo_root, cli.out, cli.jobs)


if __name__ == "__main__":
    main()
