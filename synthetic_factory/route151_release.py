"""Public contract for the separate 151 route study."""
from hashlib import sha256
import shutil

from synthetic_factory.route151_sources import REVIEW151


def route151_sections():
    def table(keys, dimension, weight, note, text, counts="", numeric="", flags="", **rules):
        props = {k: {"type": "string"} for k in text.split()}
        props.update({k: {"type": "integer", "minimum": 0} for k in counts.split()})
        props.update({k: {"type": ["number", "null"]} for k in numeric.split()})
        props.update({k: {"type": "boolean"} for k in flags.split()})
        if "revision" in props:
            props["revision"]["type"] = ["string", "null"]
        tol = dict.fromkeys(numeric.split(), 1e-6)
        return dict(keys=keys.split(), dimension=dimension, weight=weight, instructions=note,
                    properties=props, relative_tolerance=tol, absolute_tolerance=tol, **rules)

    return {
        "route_samples": table("record", "analysis_population", 2,
            "Audit every source specimen under docs/route151.md. Report native scale even for rejected results.",
            "record subject action revision", numeric="clock_h native"),
        "route_profiles": table("subject", "calculation", 3,
            "Separate first-dose exposure, uptake time, second predose and endpoint eligibility.",
            "subject cohort route", numeric="auc cmax tmax predose2", flags="full auc_eligible peak_eligible"),
        "route_summary": table("cohort route", "calculation", 2,
            "Use observed route-specific exposure, retaining incomplete-dose participants.",
            "cohort route", "assigned fully_dosed n_auc n_cmax n_predose2 late",
            "gm_auc gm_cmax gm_predose2 median_tmax"),
        "route_bridge": table("analyte", "diagnostics", 2,
            "Check each concentration stratum and the panel release independently of clinical outcomes.",
            "analyte status", "pairs passing low_pass mid_pass high_pass", "factor max_pct"),
        "route_compare": table("endpoint", "diagnostics", 4,
            "Report the supported contrasts and identification limits. Both rows must be correct.",
            "endpoint status absolute_f", "n_iv n_sc", "ratio lower upper df", exact=True),
        "route_ada": table("record", "analysis_population", 2,
            "Classify each assay according to eligibility, timing and drug interference.",
            "record subject visit status"),
        "route_risk": table("cohort route visit", "diagnostics", 4,
            "Reconcile each at-risk denominator including ANY and bound unknown status.",
            "cohort route visit", "baseline_pos baseline_unknown eligible valid positives unknown",
            "observed lower upper"),
    }


def install_route151(target):
    for line in (REVIEW151/"draw1.sha256").read_text().splitlines():
        digest, name = line.split()
        src = REVIEW151/"draw1"/name
        if sha256(src.read_bytes()).hexdigest() != digest:
            raise ValueError("151 first draw changed")
        (target/name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, target/name)
    (target/"docs/route151.md").write_text((REVIEW151/"plan.md").read_text()+(REVIEW151/"outputs.md").read_text())
    metadata = target/"task.yaml"
    text = metadata.read_text().replace("treatment-emergent", "observed postbaseline")
    if "route_substudy:" not in text:
        metadata.write_text(text.replace("- docs/evaluation_contract.json",
                            "- docs/evaluation_contract.json\n- docs/route151.md")
                            .rstrip()+"\nroute_substudy: route151_v1\n")
