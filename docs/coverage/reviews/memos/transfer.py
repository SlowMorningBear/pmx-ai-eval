"""Replay only the two archived, reviewed pilot scripts in fresh study directories."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from .audit import HERE, stage
from .pilot import check_inputs, ledger, score


def replay():
    results = []
    evidence = json.loads((HERE / "evidence.json").read_text())
    for name in ("110R", "200R"):
        folder = HERE / "attempts" / name
        original = json.loads((folder / "memo.json").read_text())
        for state in (name, name[:3]):
            check_inputs(state)
            with TemporaryDirectory() as tmp:
                task = Path(tmp) / "study"
                stage(task, state)
                run = subprocess.run([sys.executable, "-I", str(folder / "analysis.py")],
                                     cwd=task, capture_output=True, text=True, timeout=60)
                row = dict(assigned=name, replay=state, exit_code=run.returncode)
                if run.returncode:
                    lines = run.stderr.strip().splitlines()
                    row["error"] = lines[-1]
                    row["assertion"] = next((line.strip() for line in reversed(lines)
                                             if line.strip().startswith("assert ")), None)
                elif (task / "memo.json").exists():
                    current = json.loads((task / "memo.json").read_text())
                    row["same_memo_text"] = current["memo"] == original["memo"]
                    grade = score(current, ledger(state, evidence))
                    row["claims_passed"] = grade["claims_passed"]
                    row["required"] = grade["required"]
                else:
                    row["error"] = ["No memo.json"]
                results.append(row)
    return results


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
