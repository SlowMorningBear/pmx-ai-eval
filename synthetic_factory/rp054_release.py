"""Candidate contract and archived source installation for the oral extension."""
from hashlib import sha256
import json
import shutil

from synthetic_factory.rp054_sources import REVIEW054


def rp_sections():
    def table(keys, dimension, weight, note, text, integers="", values="", date=False, **rules):
        properties = {k: {"type": "string"} for k in text.split()}
        properties.update({k: {"type": "integer", "minimum": 0} for k in integers.split()})
        properties.update({k: {"type": ["number", "null"]} for k in values.split()})
        if date:
            properties["revision"] = {"type": ["string", "null"]}
        tolerances = {k: 1e-6 if date else 1e-4 for k in values.split()}
        absolute = {k: 1e-6 if date or k == "p_blq" else 1e-5 for k in values.split()}
        return dict(keys=keys.split(), dimension=dimension, weight=weight, instructions=note,
                    properties=properties, relative_tolerance=tolerances, absolute_tolerance=absolute, **rules)

    return {
        "rp_doses": table("record", "analysis_population", 2,
            "Resolve all daily opportunities including holds. Gate subject likelihoods on correct histories.",
            "record subject status", "day", "clock_h amount_mg", date=True, exact=True),
        "rp_samples": table("record", "analysis_population", 2,
            "Resolve clocks, exclusions, censoring and prospective records. Gate fits on correct inclusion.",
            "record subject partition action", values="elapsed_h", date=True, exact=True),
        "rp_fit": table("model", "calculation", 4,
            "Fit all three models on calibration only and document both starts, uncertainty and shrinkage.",
            "model status", "converged", "c omega sigma b loglik aic se_log_c se_log_omega se_log_sigma se_b shrinkage",
            depends_on="rp_samples"),
        "rp_subject": table("model subject", "calculation", 2,
            "Report subject log likelihood and posterior mean eta for each qualified fit.",
            "model subject", values="loglik post_eta", depends_on="rp_doses"),
        "rp_choice": table("selected", "diagnostics", 2,
            "Choose on calibration. Report attribution limits and the algebraic input ambiguity.",
            "selected scope mechanism input_equivalence"),
        "rp_forecast": table("model record", "diagnostics", 4,
            "Predict retained validation specimens including the separate omitted-intake sensitivity.",
            "model record", values="lower median upper p_blq"),
    }


def install_rp054(target):
    for line in (REVIEW054/"draw1.sha256").read_text().splitlines():
        digest, rel = line.split()
        src = REVIEW054/"draw1"/rel
        if sha256(src.read_bytes()).hexdigest() != digest:
            raise ValueError("Archived first draw changed")
        (target/rel).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src, target/rel)
    protocol = (REVIEW054/"design.md").read_text().split("## Pre-generation")[0]
    protocol = ("# Repeated oral study · rp054_v1\n\nThe sampling frame describes how the supplied data were generated. Analyze the existing records. Do not regenerate them.\n")+protocol.split("\n", 1)[1]
    (target/"docs/repeat_pk.md").write_text(protocol+(REVIEW054/"outputs.md").read_text())
    specification = dict(version="rp054_v1", source_folder="data/repeat_pk", ka_h=1.2, v70_l=75,
                         drive_tau_days=4, calibration=96, validation=48,
                         models=["constant", "clearance", "input"], sampling_days=[1, 7, 14],
                         optimization_coordinates=["log_c", "log_omega", "log_sigma", "b"],
                         starts=[[6, .25, .2, .15], [12, .45, .35, .6]],
                         bounds=[[2, 25], [.05, 1], [.05, 1], [-.8, 1.2]],
                         loglik_start_tolerance=.001, condition_limit=1e8,
                         predictive_quantiles=[.05, .50, .95], aic_constant_margin=2,
                         minimum_per_schedule=12, minimum_lower_coverage=.70, max_nll_disadvantage=.10)
    (target/"docs/repeat_pk.json").write_text(json.dumps(specification, indent=2)+"\n")
    metadata = target/"task.yaml"
    text = metadata.read_text()
    if "repeat_pk_substudy:" not in text:
        metadata.write_text(text.replace("- docs/evaluation_contract.json",
                            "- docs/evaluation_contract.json\n- docs/repeat_pk.md\n- docs/repeat_pk.json")
                            .rstrip()+"\nrepeat_pk_substudy: rp054_v1\n")
