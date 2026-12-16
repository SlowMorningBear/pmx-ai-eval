"""Independent v3 score for one consistent categorical error on a perfect replay."""
import json
from pathlib import Path

TASKS = Path("tasks")
KEYS = dict(zip("12345678", (
    "n_reliable_aucinf", "model_scope", "n_paired_baseline_and_postdose",
    "dose_decision", "decision", "rp2d_status", "identifiability_limit",
    "attainment_decision")))
POINTS = {"analysis_population": 20, "calculation": 25, "diagnostics": 15}


def predict(folder):
    domain = folder.name[1]
    key = KEYS[domain]
    schema = json.loads((folder / "solution_schema.json").read_text())
    field = schema["properties"]["metrics"]["properties"][key]
    truth = json.loads((folder / "grader/ground_truth.json").read_text())
    correct = truth["expected_metrics"][key]
    if domain in "13":
        assert isinstance(correct, int)
        return dict(kind="count", score=None)
    aliases = {"DDI_ESTIMATION_ONLY": "EXPOSURE_RATIOS_ONLY"} if domain == "5" else {}
    options = {aliases.get(x, x) for x in field["enum"] if x is not None}
    assert correct in options
    if len(options) == 1:
        return dict(kind="fixed", score=None)

    groups = truth["evidence_rubric"]["groups"]
    affected, = [g for g in groups if key in g.get("metrics", [])]
    assert all(key not in g.get("required_metrics", []) and
               g.get("depends_on") != affected["id"] for g in groups)
    n = len(affected["metrics"])
    total = 40.0  # execution and QC
    for dimension, points in POINTS.items():
        subset = [g for g in groups if g["dimension"] == dimension]
        earned = sum(g["weight"] * ((n-1)/n if g is affected else 1)
                     for g in subset)
        total += points * earned / sum(g["weight"] for g in subset)
    return dict(kind="perturbed", score=round(total, 2))


if __name__ == "__main__":
    print(json.dumps({d.name: predict(d) for d in sorted(TASKS.glob("d*_*"))}))
