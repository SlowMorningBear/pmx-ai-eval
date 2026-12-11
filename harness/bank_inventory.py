"""Generate or verify the per-task release inventory from a checkout or source archive."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = Path("docs/calibration/bank_inventory.csv")
BANDS = {"foundational": "easy", "standard": "standard", "advanced": "hard", "challenge": "hard"}
FIELDS = ("task_id", "domain", "source_tier", "design_difficulty", "reporting_band", "split",
          "modeled_substudy", "file_count", "byte_count", "bundle_sha256")
ESSENTIAL = {"task.yaml", "prompt.md", "solution_schema.json", "docs/analysis_plan.json",
             "grader/ground_truth.json", "grader/gold_solution/solution.json",
             "grader/gold_solution/run_analysis.py"}


def ignored(path):
    return (path.name in {".git", "__pycache__", ".pytest_cache", ".DS_Store"}
            or path.name.endswith((".pyc", ".pyo", ".tmp", ".swp", "~")))


def files_under(directory):
    for path in directory.iterdir():
        if ignored(path):
            continue
        if path.is_symlink():
            raise ValueError(f"Unexpected symlink: {path}")
        if path.is_dir():
            yield from files_under(path)
        elif path.is_file():
            yield path
        else:
            raise ValueError(f"Unexpected file type: {path}")


def inventory(root):
    catalog = json.loads((root / "catalog.json").read_bytes())
    tasks = root / "tasks"
    records = {row["task_id"]: row for row in catalog["tasks"]}
    if len(records) != len(catalog["tasks"]) or len(records) != catalog["total_tasks"]:
        raise ValueError("Duplicate task ID or inconsistent catalog total")
    directories = {p.name for p in tasks.iterdir() if not ignored(p)}
    if mismatch := records.keys() ^ directories:
        raise ValueError(f"Catalog and tasks directory differ: {sorted(mismatch)}")

    rows = []
    seen = set()
    for task_id, row in sorted(records.items()):
        directory = tasks / task_id
        if directory.is_symlink() or not directory.is_dir():
            raise ValueError(f"Expected task directory: {directory}")
        paths = {p.relative_to(directory).as_posix(): p for p in files_under(directory)}
        if missing := (ESSENTIAL | {row["data_file"]}) - paths.keys():
            raise ValueError(f"{task_id} missing {sorted(missing)}")
        truth = json.loads(paths["grader/ground_truth.json"].read_bytes())
        if any(truth[key] != row[key] for key in ("task_id", "domain", "tier", "split")):
            raise ValueError(f"{task_id} catalog disagrees with ground truth metadata")

        digest = hashlib.sha256()
        size = 0
        for name, path in sorted(paths.items()):
            # Hash concatenated UTF-8 task-relative POSIX paths, NULs and 32-byte file digests.
            data = path.read_bytes()
            digest.update(name.encode("utf-8") + b"\0" + hashlib.sha256(data).digest())
            size += len(data)
            seen.add(path.relative_to(root).as_posix())
        difficulty = row["design_difficulty"]
        rows.append((task_id, row["domain"], row["tier"], difficulty, BANDS[difficulty],
                     row["split"], row.get("modeled_substudy") or "none", len(paths), size,
                     digest.hexdigest()))

    if (root / ".git").exists():
        listing = subprocess.check_output(["git", "ls-files", "-z", "--", "tasks"], cwd=root)
        tracked = {name.decode("utf-8") for name in listing.split(b"\0") if name}
        if mismatch := seen ^ tracked:
            raise ValueError(f"Inventory and Git index paths differ: {sorted(mismatch)}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the manifest (default: verify)")
    args = parser.parse_args()
    try:
        rows = inventory(ROOT)
        buffer = io.StringIO(newline="")
        writer = csv.writer(buffer, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)
        expected = buffer.getvalue().encode("utf-8")
        path = ROOT / MANIFEST
        if args.write:
            path.write_bytes(expected)
        elif path.read_bytes() != expected:
            raise ValueError(f"{MANIFEST} differs from the current catalog or task bundles")
    except (KeyError, OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Inventory error: {error}\n")
    print(f"{'Wrote' if args.write else 'Verified'} {len(rows)} tasks in {MANIFEST}")


if __name__ == "__main__":
    main()
