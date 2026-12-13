"""Public contract for the two historical specimen reviews."""
from hashlib import sha256
from pathlib import Path
import shutil

SOURCE_CASES = ("d1_tierc_020", "d5_tierc_128")
REVIEW = Path(__file__).resolve().parents[1]/"docs/coverage/reviews/source"


def source_sections():
    def table(keys, dimension, weight, note, text, count="", numeric="", flags="", nullable="", exact=True):
        fields = {k: {"type": "string"} for k in text.split()}
        fields.update({k: {"type": "integer", "minimum": 0} for k in count.split()})
        fields.update({k: {"type": "boolean"} for k in flags.split()})
        fields.update({k: {"type": "number"} for k in numeric.split()})
        fields.update({k: {"type": ["number", "null"]} for k in nullable.split()})
        tol = dict.fromkeys((numeric+" "+nullable).split(), 1e-6)
        return dict(keys=keys.split(), dimension=dimension, weight=weight, properties=fields,
                    instructions=note+" See docs/source_review.md.", exact=exact, absolute_tolerance=tol)

    return {
        "source_samples": table("subject period nominal", "analysis_population", 2,
            "Link each raw observation to its input status for each analysis.",
            "subject", "period", "nominal actual concentration", "keep_a keep_b keep_s mismatch inverted"),
        "source_decisions": table("view subject period nominal", "analysis_population", 4,
            "Trace signed decisions and resolve open queries independently at each cutoff.",
            "view subject event status action", "period", "nominal"),
        "source_periods": table("view subject period", "calculation", 3,
            "Reconstruct exposure and source provenance for all assigned periods.",
            "view subject cohort arm reason sources", "period n_raw n_used", "dose", "modified",
            "cmax last window", exact=False),
        "source_population": table("view subject", "analysis_population", 3,
            "Separate specimen use, period evaluability and primary membership.",
            "view subject sequence reason", flags="included"),
        "source_summary": table("view endpoint", "diagnostics", 4,
            "Report effects and uncertainty with traceable denominator flow.",
            "view endpoint scope", "assigned missing excluded n", nullable="estimate lower upper"),
    }


def install_source_review(target):
    inputs = {"plan.md": "docs/source_review.md", "source_plan.json": "docs/source_plan.json",
              target.name+".csv": "data/source/history.csv"}
    hashes = {name: digest for digest, name in
              (line.split() for line in (REVIEW/"input.sha256").read_text().splitlines())}
    for name, dest in inputs.items():
        origin = REVIEW/name
        if sha256(origin.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError("Review inputs changed")
        (target/dest).parent.mkdir(exist_ok=True)
        shutil.copyfile(origin, target/dest)
    with (target/"docs/source_review.md").open("a") as stream:
        stream.write((REVIEW/"clarifications.md").read_text())
    meta = target/"task.yaml"
    text = meta.read_text()
    if "source_review:" not in text:
        meta.write_text(text.replace("- docs/evaluation_contract.json",
                        "- docs/evaluation_contract.json\n- docs/source_review.md\n- docs/source_plan.json")
                        .rstrip()+"\nsource_review: source_review_v1\n")
