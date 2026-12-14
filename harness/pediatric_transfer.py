"""Controlled changes to independent pediatric source material, only in evaluator copies."""
import json
from hashlib import sha256
from math import sqrt

import pandas as pd

from harness.transfer_baseline import transfer_baseline
from synthetic_factory.expanded_workflow import evaluate_expanded_task
from synthetic_factory.pediatric_release import PED_REVIEW

PED_CHANGES = {
    "d4_tierc_105": dict(restore_band=None, withdraw_adult_source=None, narrower_margin=None),
    "d4_tierc_107": dict(restore_band=None, mismatch_assay=None, narrower_margin=None, restrict_domain=None),
}


def revise_pediatric(task, target, variant):
    before = transfer_baseline(task)
    folder = target/"data/pediatric"
    iv = task.name.endswith("107")
    path = target/"docs/pediatric.json"
    edit = {}
    if variant == "restore_band":
        name = task.name[-3:]+"/withheld.csv"
        archive = PED_REVIEW/"draw1"/name
        hashes = {k:v for v,k in (line.split() for line in (PED_REVIEW/"draw1.sha256").read_text().splitlines())}
        if sha256(archive.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError("Archived pediatric observations changed")
        path = folder/"samples.csv"
        archived = pd.read_csv(archive,dtype=str)
        sub = min(archived.subject)
        restored = archived[archived.subject == sub]
        samples = pd.read_csv(path, dtype=str, keep_default_na=False)
        if set(restored.specimen) & set(samples.specimen) or len(restored) != 2:
            raise ValueError("Invalid archived sampling band")
        pd.concat([samples, restored]).to_csv(path, index=False)
        edit.update(subject=sub, specimens=restored.specimen.tolist())
    elif variant == "withdraw_adult_source":
        path = folder/"adult_source.json"
        path.unlink()
    else:
        if variant == "mismatch_assay":
            path = folder/"adult_source.json"
        cfg = json.loads(path.read_text())
        if variant == "mismatch_assay":
            cfg["assay"] = "OTHER_ASSAY"
        elif variant == "restrict_domain":
            cfg["iv_model"]["pma_weeks"][0] = 80
        elif variant == "narrower_margin":
            cfg["matching_limits"] = list(map(sqrt, cfg["matching_limits"]))
            edit["post_hoc"] = True
        else:
            raise ValueError(variant)
        path.write_text(json.dumps(cfg, indent=2)+"\n")
    edit["source"] = path.relative_to(target).as_posix()
    revised = evaluate_expanded_task(target)
    a,b = before["benchmark_evidence"], revised["benchmark_evidence"]
    changed = {k for k in a if a[k] != b[k]}
    if any(before[k] != revised[k] for k in ("metrics","operations_review","data_exclusion_log","pk_tail_review")):
        raise ValueError("Historical pediatric answer changed")
    decision = {r["stratum"]:r for r in b["ped_decision"] if r["study"]=="NEW"}
    if variant == "restore_band":
        expected = {"ped_subjects","ped_flow","ped_contrast"}
        if not iv:
            expected.add("ped_decision")
        label = "INFANT" if iv else "CHILD"
        flow, = (r for r in b["ped_flow"] if r["study"]=="NEW" and r["stratum"]==label)
        if (flow["n"], flow["assigned"],flow["supported"]) != ((2,2,False) if iv else (24,30,True)):
            raise ValueError("Restoration did not recover the intended stratum")
        changed_ids = [x["subject"] for x,y in zip(a["ped_subjects"],b["ped_subjects"],strict=True) if x!=y]
        if changed_ids != [edit["subject"]]:
            raise ValueError("Unrelated participant changed")
    elif variant == "narrower_margin":
        expected = {"ped_decision"}
        if not any(r["status"]=="MATCH_NOT_SHOWN" for r in decision.values()):
            raise ValueError("Margin diagnostic no longer informative")
    elif variant == "restrict_domain":
        expected = {"ped_projection"}
        if any(r["status"]!="OUTSIDE_DOMAIN" or r["auc"] is not None for r in b["ped_projection"]):
            raise ValueError("Unqualified infant extrapolation")
    else:
        expected = {"ped_decision","ped_projection"} if iv else {"ped_decision"}
        if any(r["status"]!="NO_DOSSIER" for r in [*decision.values(),*b.get("ped_projection",[])]):
            raise ValueError("Unsupported adult source")
    if expected != changed:
        raise ValueError(f"{variant} changed {changed} instead of {expected}")
    edit["decisions"] = {k:r["status"] for k,r in decision.items()}
    return revised, edit
