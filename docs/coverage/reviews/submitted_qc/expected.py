"""Predict one-field deductions from original catalog answers, without grading."""
import json
from pathlib import Path


def predict(case):
    actions = len(case["expected_sample_actions"])
    tail = case.get("expected_pk_tail_review")
    operations = case["expected_operations_review"]
    assert "expected_record_actions" not in case
    gates = []
    # Dropping one of n unique matches gives F1 = 1 - 1/(2n - 1).
    if actions:
        error = "omit_action"
        loss = (18 if tail else 30) * 4 / 9 / (2 * actions - 1)
        if case["tier"] == "C" and actions == 1:
            gates.append("SILENT_DATA_CONTAMINATION")
    elif not tail:
        error = "wrong_denominator"
        assert operations["n_primary_evaluable_first_period_auc_window"] > 0
        loss = 30 * 5 / 9 / len(operations)
    elif tail["findings"] and int(case["task_id"].split("_")[-1]) % 2:
        error = "omit_signal"
        loss = 8 / (2 * len(tail["findings"]) - 1)
    else:
        error = "wrong_profile_count"
        assert "n_profiles" in tail["sensitivity"]
        loss = 4 / len(tail["sensitivity"])
    grade = 100 - loss * 25 / 30
    return dict(error=error, score=40 if gates else round(grade, 2), gates=gates)


if __name__ == "__main__":
    expected = {}
    for path in sorted(Path("tasks").glob("*/grader/ground_truth.json")):
        answer = json.loads(path.read_text())
        expected[answer["task_id"]] = predict(answer)
    assert len(expected) == 200
    print(json.dumps(expected, indent=2))
