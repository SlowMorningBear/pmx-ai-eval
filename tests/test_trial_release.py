"""Check the installed trial rubric against independent and stale calculations."""

from copy import deepcopy
import json
from pathlib import Path
import unittest

from harness.scorers.evidence import score_evidence, evidence_matches_replay
from synthetic_factory.trial_delivery import trial_tables


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "docs/coverage/reviews/trials"


def read(path):
    return json.loads(path.read_text())


def grade(task, edits):
    gold = ROOT / "tasks" / task / "grader"
    baseline = read(gold / "gold_solution/solution.json")
    rubric = read(gold / "ground_truth.json")["evidence_rubric"]
    expected = baseline["benchmark_evidence"]
    for group in rubric["groups"]:
        if group.get("reference_rows"):
            group["rows"] = expected[group["evidence"]]
    evidence = {**deepcopy(expected), **edits}
    metrics = {key: {"status": "PASS"} for key in baseline["metrics"]}
    scores, groups = score_evidence(rubric, evidence, metrics, True, 30)
    return sum(scores.values()), groups, evidence_matches_replay(rubric, expected, evidence)


class TrialRelease(unittest.TestCase):
    def test_fitted_alternatives_and_replay_separation(self):
        study = read(REVIEW / "blind/independent.json")
        runs = read(REVIEW / "blind/trial.json")
        pairs = read(REVIEW / "blind/trial_checks.json")["paired"]
        support = read(REVIEW / "qualification.json")
        for task, results in runs.items():
            inputs = {int(k): v for k, v in study[task]["donors"].items()}
            alternate = {"scenarios": results, "paired_changes": {
                "loss16_100": pairs["loss16_delta_100"], "loss16_150": pairs["loss16_delta_150"],
                "select_NONE": pairs["NONE_delta"]}}
            for variant in [alternate, read(REVIEW / "simulation.json")[task]["2"]]:
                tables = trial_tables(task, inputs, support[task], variant)
                for table in tables.values():
                    table.reverse()
                score, groups, identical = grade(task, tables)
                self.assertEqual(score, 100, groups)
                self.assertFalse(identical)

    def test_controls_on_complete_rubric(self):
        for task in ["d8_tierc_199", "d8_tierc_200"]:
            tables = read(ROOT / "tasks" / task / "grader/gold_solution/solution.json")["benchmark_evidence"]
            changed = deepcopy(tables["trial_donors"])
            changed[0]["subject"] = "wrong"
            total, groups, _ = grade(task, {"trial_donors": changed})
            self.assertLess(total, 81)
            self.assertEqual(groups["trial_selection"]["credit"], 0)
            self.assertEqual(groups["prespecified_metrics"]["credit"], 1)
            _, groups, _ = grade(task, {"trial_rates": []})
            self.assertEqual(groups["trial_rates"]["credit"], 0)
            changed = deepcopy(tables["trial_selection"])
            changed[0]["count"] += 1
            _, groups, _ = grade(task, {"trial_selection": changed})
            self.assertEqual(groups["trial_selection"]["credit"], 0)
            changed = deepcopy(tables["trial_rates"])
            changed.append(changed[0])
            _, groups, _ = grade(task, {"trial_rates": changed})
            self.assertEqual(groups["trial_rates"]["credit"], 0)
