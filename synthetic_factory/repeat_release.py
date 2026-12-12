"""Extend the original period-one NCA contract with a separate oral course."""

from pathlib import Path

from synthetic_factory.repeat_course import write_public


def repeat_sections():
    def table(dimension, keys, weight, labels, integers, numbers, **rules):
        fields = {key: {"type": "string"} for key in labels.split()}
        fields.update({key: {"type": "integer"} for key in integers.split()})
        fields.update({key: {"type": ["number", "null"]} for key in numbers.split()})
        tolerances = {key: 1e-6 for key in numbers.split()}
        return dict(dimension=dimension, keys=keys.split(), properties=fields, weight=weight,
                    relative_tolerance=tolerances, absolute_tolerance=tolerances, **rules)

    windows = table("calculation", "subject day", 2, "subject dose_id start_id end_id status",
                    "day", "auc_0_24")
    windows["properties"]["bridged_blq"] = {"type": "boolean"}
    return {
        "repeat_windows": windows,
        "repeat_pairs": table("analysis_population", "subject", 2, "subject status", "doses_given",
                              "day7_predose_ng_ml prior_gap_h", exact=True),
        "repeat_ratios": table("calculation", "subject", 1, "subject", "", "log_ratio"),
        "repeat_inference": table("diagnostics", "analysis", 2, "analysis interpretation", "n_pairs",
                                  "gmr log_se ci90_lower ci90_upper", depends_on="repeat_pairs"),
    }


def extend_repeat_task(target):
    write_public(target)
    metadata = target / "task.yaml"
    text = metadata.read_text()
    if "repeat_substudy:" not in text:
        metadata.write_text(text.replace("- docs/protocol_summary.md", """- docs/protocol_summary.md
- docs/repeat_plan.md
- docs/repeat_plan.json
repeat_substudy: repeat_nca_v1"""))
    prompt = target / "prompt.md"
    heading = "## Seven-day substudy"
    text = prompt.read_text()
    if heading in text:
        text = text.split(heading)[0] + "## Analysis replay" + text.split("## Analysis replay")[1]
    if "## Analysis replay" in text:
        text = text.replace("with the three arrays", "with the three original arrays")
        prompt.write_text(text.replace("## Analysis replay", heading + """

Also analyze the separate cohort in data/repeat/ using docs/repeat_plan.md and
docs/repeat_plan.json. Append four arrays to benchmark_evidence. Each record
uses subject as the participant key except the single inference record.
Keep the original four summary metrics unchanged in scope. Inference credit requires correct subject IDs,
dose counts and eligibility statuses in repeat_pairs. Predose concentrations
and prior dose gaps receive separate credit. Numerical tolerance for these four arrays
is 0.000001 plus 0.000001 times the absolute reference value, with exact counts,
IDs, flags, statuses and missingness.

## Analysis replay"""))

    # Preserve the legacy task's single-occasion program. Replace only the
    # delimited module when refreshing a previously extended release.
    program = (target / "grader/gold_solution/run_analysis.py").read_text()
    marker = "# BEGIN repeat_nca_v1\n"
    end = "# END repeat_nca_v1\n"
    if marker in program:
        program = program.split(marker)[0] + program.split(end)[1]
    entry = "def evaluate_release_task(workspace, write_outputs=False):"
    if program.count(entry) != 1:
        raise ValueError("Expected a single legacy NCA entry point.")
    module = Path(__file__).with_name("repeat_nca.py").read_text()
    program = program.replace(entry, marker + module + end + entry)
    legacy = '"benchmark_evidence": _nca_evidence(assignment, profiles),'
    return program.replace(legacy, legacy[:-1] + " | repeat_evidence(workspace),")


def split_pair_credit(truth, solution):
    """Keep eligibility exact. Score descriptive fields independently per subject."""
    groups = truth["evidence_rubric"]["groups"]
    membership = next(group for group in groups if group["id"] == "repeat_pairs")
    rows = solution["benchmark_evidence"]["repeat_pairs"]
    membership.pop("reference_rows", None)
    fields = ("subject", "status", "doses_given")
    membership["rows"] = [{k: row[k] for k in fields} for row in rows]
    descriptors = {**membership, "id": "repeat_history", "dimension": "calculation",
                   "weight": 1, "exact": False,
                   "rows": [{k: row[k] for k in ("subject", "day7_predose_ng_ml", "prior_gap_h")}
                            for row in rows]}
    groups[:] = [g for g in groups if g["id"] != "repeat_history"] + [descriptors]
