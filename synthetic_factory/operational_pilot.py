"""Build, export and grade source-reconciliation pilot tasks from v2.1 records."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import yaml

from harness.cli import init_task_workspace
from harness.scorers.regulatory_grader import grade_workspace
from synthetic_factory.build_release import _compose_standalone, _dump, _schema
from synthetic_factory.reference_exposure import standardize_records

PILOT_CASES = {
    "d1_tierc_019": "Oral PK with a site clock discrepancy",
    "d5_tierc_127": "IV crossover with conflicting administration records",
    "d6_tierc_151": "Repeated biologic PK with an assay batch investigation",
}
BASE_COMMIT = "793f623d38e34f4cf5dd77e830cac2e99ba86dd1"
SEED = 229103
OUTPUTS = ("solution.json", "script_metrics.json", "subject_period_exposure.csv", "specimen_disposition.csv", "dose_disposition.csv")
DOCS = Path(__file__).resolve().parent.parent / "docs" / "calibration"


def _identifier(prefix, subject, period, nominal_h=None):
    parts = [subject, str(period)]
    if nominal_h is not None:
        parts.append(format(nominal_h, ".12g"))
    short_hash = sha256("|".join(parts).encode()).hexdigest()[:16]
    return f"{prefix}-{short_hash}"


def _create_dose_sources(assigned, generator):
    sample = assigned.loc[assigned["period"].eq(1) & assigned["cohort"].ne("EXPLORATORY_LEAD_IN")]
    amount_fix, amount_conflict, time_fix, time_conflict = generator.choice(
        sample["dose_event_id"], size=4, replace=False,
    )
    sources = []
    for row in assigned.itertuples(index=False):
        event = row.dose_event_id
        reported_amount = row.true_mg * .8 if event == amount_fix else row.true_mg
        reported_time = row.true_clock + .35 if event == time_fix else row.true_clock
        for suffix, system, approved, amt, clock in [
            ("E", "EDC", 0, reported_amount, reported_time),
            ("M", "SIGNED_MAR", 1, row.true_mg, row.true_clock),
        ]:
            sources.append((event, f"{event}-{suffix}", system, approved, amt, clock))
        if event == amount_conflict:
            sources.append((event, f"{event}-P", "SIGNED_PHARMACY", 1, row.true_mg * .72, row.true_clock))
        if event == time_conflict:
            sources.append((event, f"{event}-P", "SIGNED_PHARMACY", 1, row.true_mg, row.true_clock + .40))
    return pd.DataFrame(sources, columns=["dose_event_id", "record_id", "source", "verified", "amount_mg", "start_study_h"])


def _create_sample_sources(observations, late_windows, generator):
    available = observations.loc[
        observations["period"].eq(1) & observations["nominal_h"].gt(0) & observations["concentration"].gt(0)
        & ~observations["identity_issue"]
    ]
    visit_time = available["nominal_h"].value_counts().sort_index().idxmax()
    visit = available.loc[available["nominal_h"].eq(visit_time)]
    site = visit["site_id"].value_counts().sort_index().idxmax()
    same_session = visit.loc[visit["site_id"].eq(site)]
    overlap = same_session["specimen_id"].iloc[-1]
    failed_time, pending_time = late_windows
    failed_specs = available.loc[available["nominal_h"].eq(failed_time), "specimen_id"].sample(
        n=12, random_state=SEED,
    )
    failed = set(failed_specs)
    recovered = set(failed_specs.iloc[::2])
    pending = set(available.loc[available["nominal_h"].eq(pending_time), "specimen_id"].sample(
        n=4, random_state=SEED + 1,
    ))
    if same_session.shape[0] < 3:
        raise ValueError("The prespecified pilot cases require multiple participants per incident")
    clustered = set(same_session["specimen_id"])
    site_offset = min(2., max(.40, .22 * visit_time))

    clocks, labs = [], []
    assigned_batch = generator.integers(100, 104, len(observations))
    for row, routine_batch in zip(observations.itertuples(index=False), assigned_batch):
        sid, c = row.specimen_id, row.concentration
        edc_time = row.reported_study_h + (site_offset if sid in clustered else 0)
        clocks.append((sid, f"{sid}-E", "EDC", 0, edc_time))
        if sid in clustered:
            clocks.append((sid, f"{sid}-C", "SIGNED_COLLECTION_LOG", 1, row.reported_study_h))
        if sid == overlap:
            clocks.append((sid, f"{sid}-N", "SIGNED_NURSING_LOG", 1, row.reported_study_h + .22))
        batch = f"LB-{routine_batch}"
        if sid in failed or sid in pending:
            batch = "LB-112" if sid in failed else "LB-113"
            c = round(c * (1.8 if sid in failed else 1.48), 3)
        labs.append((sid, f"{sid}-I", batch, "INITIAL", 1, c, row.blq))
        if sid in failed:
            labs.append((sid, f"{sid}-R", "LB-120", "RETEST", int(sid in recovered), row.concentration, row.blq))

    qc = [
        (f"LB-{i}", f"QC-{i}", "PASS", "Run control results within protocol limits")
        for i in [100, 101, 102, 103, 120]
    ] + [
        ("LB-112", "QC-112", "FAIL", "Independent run control exceeded the protocol limit"),
        ("LB-113", "QC-113", "INVESTIGATE", "Run anomaly remains open with no independently confirmed failure"),
    ]
    return (
        pd.DataFrame(clocks, columns=["specimen_id", "record_id", "source", "verified", "collection_study_h"]),
        pd.DataFrame(labs, columns=["specimen_id", "result_id", "batch_id", "result_type", "approved", "concentration_ng_ml", "blq"]),
        pd.DataFrame(qc, columns=["batch_id", "qc_record_id", "qc_status", "reason"]),
    )


def _write_inputs(baseline, destination, plan):
    raw = standardize_records(pd.read_csv(baseline / plan["baseline_input_file"], low_memory=False))
    assignment = pd.read_csv(baseline / "data" / "assignment.csv")
    administrations = pd.read_csv(baseline / "data" / "administration.csv")
    adjudication = pd.read_csv(baseline / "data" / "sample_adjudication.csv")
    assigned = assignment.merge(administrations, on=["USUBJID", "PERIOD"], validate="one_to_one").rename(columns={
        "USUBJID": "usubjid", "PERIOD": "period", "ASSIGNED_TREATMENT": "treatment", "SEQUENCE": "sequence",
        "ANALYSIS_COHORT": "cohort", "PRESCRIBED_DOSE_MG": "planned_mg", "ADMINISTERED_DOSE_MG": "true_mg",
        "DOSE_START_H": "true_clock", "ROUTE": "route", "INFUSION_DURATION_H": "infusion_duration_h",
    })
    generator = np.random.default_rng(plan["seed"])
    subjects = sorted(assigned["usubjid"].unique())
    sites = dict(zip(subjects, generator.permutation(np.resize(np.arange(11, 15), len(subjects)))))
    assigned["site_id"] = assigned["usubjid"].map(lambda u: f"SITE-{sites[u]}")
    assigned["dose_event_id"] = [
        _identifier("DOSE", row.usubjid, row.period) for row in assigned.itertuples(index=False)
    ]
    assigned = assigned.sort_values(["usubjid", "period"])
    observations = raw.loc[raw["EVID"].eq(0), ["USUBJID", "PERIOD", "NOMTIME", "TIME", "DV", "BLOQ"]].rename(columns={
        "USUBJID": "usubjid", "PERIOD": "period", "NOMTIME": "nominal_h",
        "TIME": "elapsed_h", "DV": "concentration", "BLOQ": "blq",
    })
    observations = observations.merge(
        assigned[["usubjid", "period", "dose_event_id", "site_id", "true_clock"]],
        on=["usubjid", "period"], validate="many_to_one",
    )
    observations["reported_study_h"] = (observations["elapsed_h"] + observations["true_clock"]).round(6)
    observations["specimen_id"] = [
        _identifier("SP", row.usubjid, row.period, row.nominal_h) for row in observations.itertuples(index=False)
    ]
    if observations["specimen_id"].duplicated().any():
        raise ValueError("Baseline nominal sample keys are not unique")
    resolved_ids = {
        _identifier("SP", row.USUBJID, row.PERIOD, row.NOMTIME) for row in adjudication.itertuples(index=False)
    }
    observations["identity_issue"] = observations["specimen_id"].isin(resolved_ids)
    if int(observations["identity_issue"].sum()) != len(resolved_ids):
        raise ValueError("Adjudicated identities must trace to a specimen")
    late_windows = (168., 336.) if plan["regimen"] == "repeat_dose" else (12., 24.)
    times, labs, qc = _create_sample_sources(observations, late_windows, generator)
    specimen_qc = pd.DataFrame(
        [(sid, f"{sid}-Q", "EXCLUDE_CONFIRMED_IDENTITY") for sid in sorted(resolved_ids)],
        columns=["specimen_id", "record_id", "decision"],
    )
    sidecars = {
        "assignment": assigned[["dose_event_id", "usubjid", "period", "treatment", "sequence", "cohort",
                                "planned_mg", "route", "infusion_duration_h", "site_id"]],
        "dose_records": _create_dose_sources(assigned, generator),
        "specimens": observations[["specimen_id", "dose_event_id", "nominal_h"]],
        "specimen_adjudication": specimen_qc,
        "collection_records": times,
        "lab_results": labs,
        "batch_qc": qc,
    }
    for name, data in sidecars.items():
        data.to_csv(destination / "data" / f"{name}.csv", index=False, float_format="%.9g")


def _write_protocol(task, plan):
    shutil.copyfile(DOCS / "operational_pilot_protocol.md", task / "docs" / "pilot_protocol.md")
    _dump(task / "docs" / "pilot_plan.json", plan)
    (task / "prompt.md").write_text(
        f"# {plan['title']}\n\nApply the protocol in `docs/pilot_protocol.md` and the study settings in "
        "`docs/pilot_plan.json`. Use the source records to build the PK analysis and the prescribed "
        "sensitivity. Return `solution.json`, `script_metrics.json`, and an executable `run_analysis.py`. "
        "Use stable source keys to cite corrections and exclusions.\n",
        encoding="utf-8",
    )


def _build_case(root, out, case, position):
    baseline = root / "tasks" / case
    original_plan = json.loads((baseline / "docs" / "analysis_plan.json").read_text())
    task_id = f"pilot_{case}"
    task = out / "tasks" / task_id
    gold = task / "grader" / "gold_solution"
    for path in (task / "data", task / "docs", gold):
        path.mkdir(parents=True)
    plan = {
        "task_id": task_id, "version": "2.2-pilot.1", "title": PILOT_CASES[case],
        "baseline_commit": BASE_COMMIT, "baseline_task_id": case, "domain": original_plan["domain"],
        "route": original_plan["route"], "regimen": original_plan["regimen"], "seed": SEED + position,
        "baseline_input_file": original_plan["primary_data"], "window_h": original_plan["exposure_window_h"],
        "predose_clock_tolerance_h": .1,
    }
    _write_inputs(baseline, task, plan)
    _write_protocol(task, plan)
    meta = {"task_id": task_id, "tier": "C", "domain": plan["domain"], "split": "pilot", "title": plan["title"]}
    (task / "task.yaml").write_text(yaml.safe_dump(meta, sort_keys=False))
    source = _compose_standalone(["reference_exposure", "pilot_reconciliation"], "evaluate_operational_pilot")
    with tempfile.TemporaryDirectory(prefix="pmx-pilot-reference-") as tmp:
        workspace = Path(tmp)
        for name in ("data", "docs"):
            shutil.copytree(task / name, workspace / name)
        script = workspace / "run_analysis.py"
        script.write_text(source, encoding="utf-8")
        subprocess.run([sys.executable, script.name], cwd=workspace, check=True, timeout=60)
        result = json.loads((workspace / "solution.json").read_text())
        schema = _schema(result, "A")
        fields = {
            "record_type": {"enum": ["DOSE", "SPECIMEN"]}, "record_id": {"type": "string", "minLength": 1},
            "action": {"type": "string", "minLength": 1}, "source_record_id": {"type": ["string", "null"]},
        }
        schema["required"].append("record_actions")
        schema["properties"]["record_actions"] = {
            "type": "array", "items": {"type": "object", "required": list(fields), "properties": fields, "additionalProperties": False},
        }
        _dump(task / "solution_schema.json", schema)
        truth = {
            "task_id": task_id, "tier": "C", "domain": plan["domain"], "split": "pilot",
            "expected_metrics": result["metrics"],
            "tolerances_rpe": {k: 0 if type(v) is int else .01 for k, v in result["metrics"].items() if v is not None},
            "expected_operations_review": result["operations_review"], "expected_sample_actions": result["data_exclusion_log"],
            "expected_record_actions": result["record_actions"], "requires_assumption_disclosure": True,
        }
        _dump(task / "grader" / "ground_truth.json", truth)
        report = grade_workspace(task, workspace)
        if report["final_score"] != 100 or report["hard_gates_triggered"]:
            raise RuntimeError(f"Reference failed for {task_id}: {report}")
        for name in ("run_analysis.py", *OUTPUTS):
            shutil.copyfile(workspace / name, gold / name)
    return {**meta, "metrics": result["metrics"], "operations_review": result["operations_review"],
            "reference_score": report["final_score"]}


def build_operational_pilot(root, out):
    root, out = Path(root).resolve(), Path(out).resolve()
    catalog = json.loads((root / "catalog.json").read_text())
    if catalog["version"] != "2.1.0":
        raise ValueError("Pilot 2.2-pilot.1 requires the v2.1 benchmark cases")
    manifest = json.loads((DOCS / "operational_pilot_baseline.json").read_text())
    if manifest["baseline_commit"] != BASE_COMMIT:
        raise ValueError("Pilot baseline manifest does not match the documented release")
    for name, expected in manifest["sha256"].items():
        if not (root / name).is_file() or sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Pilot input differs from {BASE_COMMIT[:7]}: {name}")
    if out.exists():
        raise FileExistsError(f"Choose a new pilot output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pmx-pilot-", dir=out.parent) as tmp:
        stage = Path(tmp) / "bundle"
        results = [_build_case(root, stage, case, index) for index, case in enumerate(PILOT_CASES, 1)]
        _dump(stage / "pilot_report.json", results)
        stage.rename(out)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    build = modes.add_parser("build")
    build.add_argument("--repo", type=Path, default=Path(__file__).resolve().parent.parent)
    build.add_argument("--out", type=Path, required=True)
    export = modes.add_parser("export")
    export.add_argument("--bundle", type=Path, required=True)
    export.add_argument("--task", choices=[f"pilot_{case}" for case in PILOT_CASES], required=True)
    export.add_argument("--out", type=Path, required=True)
    grade = modes.add_parser("grade")
    grade.add_argument("--bundle", type=Path, required=True)
    grade.add_argument("--task", choices=[f"pilot_{case}" for case in PILOT_CASES], required=True)
    grade.add_argument("--workspace", type=Path, required=True)
    grade.add_argument("--execute-script", action="store_true")
    args = parser.parse_args()
    if args.mode == "build":
        print(json.dumps(build_operational_pilot(args.repo, args.out), indent=2))
    elif args.mode == "export":
        if args.out.exists():
            parser.error("Choose a new pilot workspace path")
        print(init_task_workspace(args.task, args.out, repo_root=args.bundle))
    else:
        print(json.dumps(grade_workspace(args.bundle / "tasks" / args.task, args.workspace, args.execute_script), indent=2))


if __name__ == "__main__":
    main()
