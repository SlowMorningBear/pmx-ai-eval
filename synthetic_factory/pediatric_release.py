"""Packaging for two independent pediatric reference sources."""
from hashlib import sha256
from pathlib import Path
import shutil

PED_CASES = ("d4_tierc_105", "d4_tierc_107")
PED_REVIEW = Path(__file__).resolve().parents[1]/"docs/coverage/reviews/pediatric"


def pediatric_sections(iv):
    def table(keys, dim, weight, note, text, numeric="", optional="", counts="", flags="", exact=False):
        props = {k: {"type": "string"} for k in text.split()}
        props.update({k: {"type": "integer", "minimum": 0} for k in counts.split()})
        props.update({k: {"type": "boolean"} for k in flags.split()})
        props.update({k: {"type": "number"} for k in numeric.split()})
        props.update({k: {"type": ["number", "null"]} for k in optional.split()})
        tol = dict.fromkeys((numeric+" "+optional).split(), 1e-6)
        return dict(keys=keys.split(), dimension=dim, weight=weight, properties=props,
                    instructions=note+" See docs/pediatric.md.", exact=exact,
                    absolute_tolerance=tol, relative_tolerance=tol)

    tables = {
        "ped_subjects": table("study subject", "analysis_population", 3,
            "Retain every assignment including modifications, other adults and missing profiles.",
            "study subject stratum reason", "kg prescribed actual", "auc", flags="early late usable"),
        "ped_flow": table("study stratum", "analysis_population", 3,
            "Use the full assigned denominator by stratum for the capped regimen.",
            "study stratum", "coverage", "gm_auc gm_per_mg", "assigned n", "supported", True),
        "ped_contrast": table("study stratum", "calculation", 3,
            "Keep absolute and dose-normalized contrasts separate from missingness stress bounds.",
            "study stratum", optional="ratio per_mg lower upper stress_low stress_high"),
        "ped_decision": table("study stratum", "diagnostics", 4,
            "Distinguish absent support from failure to demonstrate an exposure match.",
            "study stratum status advice", optional="target_ratio", exact=True),
    }
    if iv:
        tables["ped_projection"] = table("subject tm50", "calculation", 3,
            "Check extrapolation scope before integrating the finite IV window under each maturation assumption.",
            "subject status", optional="maturation auc ratio", counts="tm50")
    return tables


def install_pediatric(target):
    prefix = target.name[-3:]+"/"
    for line in (PED_REVIEW/"draw1.sha256").read_text().splitlines():
        digest, name = line.split()
        if not name.startswith(prefix) or name.endswith("/withheld.csv"):
            continue
        source = PED_REVIEW/"draw1"/name
        if sha256(source.read_bytes()).hexdigest() != digest:
            raise ValueError("Pediatric input hash mismatch")
        dest = target/name[len(prefix):]
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
    shutil.copyfile(PED_REVIEW/"protocol.md",target/"docs/pediatric.md")
    meta = target/"task.yaml"
    text = meta.read_text()
    if "pediatric_review:" not in text:
        extra = "" if "docs/evaluation_contract.json" in text else "- docs/evaluation_contract.json\n"
        text = text.replace("- docs/protocol_summary.md", "- docs/protocol_summary.md\n"+extra+
                            "- docs/pediatric.md\n- docs/pediatric.json")
        meta.write_text(text.rstrip()+"\npediatric_review: ped_bridge_v1\n")
    protocol = target/"docs/protocol_summary.md"
    note = "The historical indication is illustrative. The mixed-sex generic PK panel cannot establish disease-specific effects or prevalence."
    if note not in protocol.read_text():
        protocol.write_text(protocol.read_text().rstrip()+"\n\n"+note+"\n")
