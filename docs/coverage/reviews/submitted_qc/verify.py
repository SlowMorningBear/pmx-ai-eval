"""Check the frozen one-mutation bridge and recompute each expected point change."""
import json
from pathlib import Path
from collections import Counter
import sys
from expected import predict

HERE = Path(__file__).resolve().parent


def load(path):
    records = [json.loads(line) for line in Path(path).read_text().splitlines()]
    rows = {r["task"]: r for r in records}
    assert len(rows)==len(records)==200
    return rows


if __name__ == "__main__":
    before = load(HERE / "before.jsonl")
    after = load(sys.argv[1] if len(sys.argv)>1 else HERE / "after.jsonl")
    assert before.keys()==after.keys()
    summary = Counter()
    for name, row in before.items():
        actual = after[name]
        truth = json.loads((Path("tasks")/name/"grader/ground_truth.json").read_text())
        expected = predict(truth)
        assert row["score"]==100 and not row["gates"] and not row["failures"], name
        assert actual["sha256"]==row["sha256"], name
        assert actual["error"]==row["error"]==expected["error"], name
        assert actual["score"]==expected["score"]<100, (name, actual, expected)
        assert actual["gates"]==expected["gates"], name
        assert set(actual["failures"])=={"SUBMITTED_QC_ERROR","REGULATORY_METHOD_VIOLATION"}, name
        summary[row["error"]] += 1
    print("Paired checks passed", dict(summary))
