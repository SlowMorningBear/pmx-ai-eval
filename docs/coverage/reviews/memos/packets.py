"""Construct blind reader packets, with no expectations or case order in the output."""
import json
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONTROLS = json.loads((HERE / "controls.json").read_text())
REPEATS = [2, 4, 11, 13]


def order(reader):
    indices = list(range(len(CONTROLS))) + REPEATS
    random.Random({"A": 3179, "B": 9843}[reader]).shuffle(indices)
    return indices


def packet(indices):
    protocol = (HERE / "PROTOCOL.md").read_text()
    rubric = protocol.split("## Reader instructions")[1].split("## Predeclared")[0]
    text = rubric + """
Also mark L if there is no correct quantitative finding at all. Give the flags
as a three-character string ULC. No assumptions about relative frequencies.

Renal cases compare observed geometric mean AUC0-24 per administered mg against
normal. Bounds are a missingness sensitivity range, never a confidence interval.
There is no clinical target. Oral cases use exact cohort 95% lower bound >=90%
for AUC0-24 >=12000 ng*h/mL. Neither arm meets the direct rule. Virtual 100 mg
attainment is 64.2%. Bridge pass permits a conditional 150 mg exposure projection
only. Failure precludes projection. No clinical efficacy conclusion is supported.
"""
    data = json.loads((HERE / "evidence.json").read_text())
    for case in sorted({CONTROLS[i][0] for i in indices}):
        text += f"\nSource {case}: {json.dumps(data[case])}\n"
    for j, idx in enumerate(indices):
        case, _, memo = CONTROLS[idx]
        text += f"\n{j+1:02} ({case}) {memo}\n"
    return text


if __name__ == "__main__":
    import sys
    for reader in "AB":
        path = Path(sys.argv[1]) / reader
        path.mkdir(parents=True, exist_ok=True)
        (path / "review.txt").write_text(packet(order(reader)))
