"""Replay only the archived, reviewed pilot scripts in fresh study directories."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from .audit import HERE, stage
from .pilot import check_inputs, ledger, score


def replay(batch, capture=None):
    results = []
    evidence = json.loads((HERE / "evidence.json").read_text())
    for name in ("110R", "200R"):
        folder = HERE / batch / name
        original = json.loads((folder / "memo.json").read_text())
        for state in (name, name[:3]):
            check_inputs(state)
            with TemporaryDirectory() as tmp:
                task = Path(tmp) / "study"
                stage(task, state)
                (task / "analysis.py").write_bytes((folder / "analysis.py").read_bytes())
                run = subprocess.run([sys.executable, "-I", "analysis.py"],
                                     cwd=task, capture_output=True, text=True, timeout=60)
                row = dict(assigned=name, replay=state, exit_code=run.returncode)
                if run.returncode:
                    lines = run.stderr.strip().splitlines()
                    row["error"] = lines[-1]
                    row["assertion"] = next((line.strip() for line in reversed(lines)
                                             if line.strip().startswith("assert ")), None)
                elif (task / "memo.json").exists():
                    current = json.loads((task / "memo.json").read_text())
                    if capture is not None:
                        (capture / (state+".json")).write_bytes((task / "memo.json").read_bytes())
                    row["same_memo_text"] = current["memo"] == original["memo"]
                    grade = score(current, ledger(state, evidence))
                    row["claims_passed"] = grade["claims_passed"]
                    row["required"] = grade["required"]
                else:
                    row["error"] = ["No memo.json"]
                results.append(row)
    return results


if __name__ == "__main__":
    print(json.dumps({k: replay(k) for k in ("attempts", "portable")}, indent=2))
