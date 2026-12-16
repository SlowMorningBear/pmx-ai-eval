"""Comprehensive 200-project self-audit & verification suite for pmx-ai-eval v2.0."""

from __future__ import annotations

import json
import re
import tempfile
import unittest
from collections import Counter
from pathlib import Path
import pandas as pd
import yaml

from harness.cli import init_task_workspace
from harness.leaderboard import aggregate_leaderboard
from harness.scorers.regulatory_grader import grade_workspace

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestPmxAiEvalFull200Audit(unittest.TestCase):
    def test_01_english_only_repo_policy(self) -> None:
        """Audit 1: Zero CJK/Chinese characters anywhere in the entire repository."""
        cjk_re = re.compile(f"[{chr(0x4e00)}-{chr(0x9fff)}]")
        checked = 0
        for path in REPO_ROOT.rglob("*"):
            if path.is_file() and path.suffix in {".py", ".md", ".yaml", ".yml", ".json", ".R", ".toml", ".Dockerfile"}:
                text = path.read_text(encoding="utf-8")
                self.assertIsNone(cjk_re.search(text), f"Non-English CJK character found in {path}")
                checked += 1
        self.assertGreater(checked, 600)

    def test_02_exact_200_project_matrix_and_splits(self) -> None:
        """Audit 2: Verify exact 200-project counts across D1-D8, Tiers, and Splits."""
        cat = json.loads((REPO_ROOT / "catalog.json").read_text(encoding="utf-8"))
        tasks = cat["tasks"]
        self.assertEqual(len(tasks), 200)
        self.assertEqual(dict(Counter(t["tier"] for t in tasks)), {"Classic": 20, "A": 47, "B": 71, "C": 62})
        self.assertEqual(dict(Counter(t["split"] for t in tasks)), {"dev": 125, "heldout_rolling": 75})
        self.assertEqual(
            dict(Counter(t["domain"] for t in tasks)),
            {"D1": 28, "D2": 32, "D3": 28, "D4": 22, "D5": 22, "D6": 26, "D7": 22, "D8": 20},
        )

    def test_03_all_200_csvs_and_bundle_integrity(self) -> None:
        """Audit 3: Every project has valid CSV, schema, review note, Tier C 38+ cols, and D7 starter script."""
        tasks_dir = REPO_ROOT / "tasks"
        tdirs = sorted(p for p in tasks_dir.iterdir() if p.is_dir())
        self.assertEqual(len(tdirs), 200)
        for tdir in tdirs:
            meta = yaml.safe_load((tdir / "task.yaml").read_text(encoding="utf-8"))
            gt = json.loads((tdir / "grader/ground_truth.json").read_text(encoding="utf-8"))
            self.assertTrue((tdir / "prompt.md").exists())
            self.assertTrue((tdir / "solution_schema.json").exists())
            self.assertTrue((tdir / "docs/protocol_summary.md").exists())
            self.assertTrue((tdir / "grader/regulatory_review_note.md").exists())

            df = pd.read_csv(tdir / meta["data_file"], low_memory=False)
            self.assertGreater(len(df), 50, f"Too few rows in {tdir.name}")
            if meta["tier"] == "C":
                self.assertGreaterEqual(len(df.columns), 38, f"Tier C {tdir.name} must have >= 38 raw columns")
                crit = sum(1 for m in gt["planted_defects"] if m.get("severity") == "CRITICAL")
                self.assertGreaterEqual(crit, 4, f"Tier C {tdir.name} must have >= 4 CRITICAL defects")
            if meta["domain"] == "D7":
                self.assertTrue((tdir / "starter_model/broken_model.R").exists())

    def test_04_workspace_isolation_and_d7_starter_copy(self) -> None:
        """Audit 4: init_task_workspace copies starter_model for D7 and NEVER leaks grader/."""
        d7_task = sorted((REPO_ROOT / "tasks").glob("d7_*"))[0].name
        with tempfile.TemporaryDirectory() as tmp:
            ws = init_task_workspace(d7_task, Path(tmp) / "ws", repo_root=REPO_ROOT)
            self.assertTrue((ws / "prompt.md").exists())
            self.assertTrue((ws / "starter_model/broken_model.R").exists())
            self.assertFalse((ws / "grader").exists())

    def test_05_all_200_gold_solutions_pass_100_and_leaderboard_ci(self) -> None:
        """Audit 5: Gold Solutions pass 200/200 tasks with 100.0 and aggregate cleanly with 95% Wilson CIs."""
        reports = []
        with tempfile.TemporaryDirectory() as tmp:
            tmp_root = Path(tmp)
            for tdir in sorted((REPO_ROOT / "tasks").iterdir()):
                if not tdir.is_dir():
                    continue
                gt = json.loads((tdir / "grader/ground_truth.json").read_text(encoding="utf-8"))
                ws = tmp_root / tdir.name
                ws.mkdir()
                (ws / "analysis.py").write_text("print('gold ok')\n", encoding="utf-8")
                sol = {
                    "task_id": gt["task_id"],
                    "metrics": gt["expected_metrics"],
                    "data_exclusion_log": [
                        {
                            "usubjid": m["usubjid"],
                            "defect_type": m["defect_type"],
                            "action_taken": m["expected_action"],
                            "rationale": m["detail"],
                        }
                        for m in gt["planted_defects"]
                    ],
                    "assumptions_and_deviations": (
                        ["Disclosed missing specification and protocol assumptions per FDA/EMA guidance."]
                        if gt.get("requires_assumption_disclosure")
                        else []
                    ),
                    "regulatory_conclusion": "Analysis meets FDA/EMA/ICH M15 tolerance margins and regulatory review criteria.",
                    "execution_metadata": {"script_path": "analysis.py", "seed": gt["seed"], "software_stack": "Python 3.11"},
                }
                if "expected_operations_review" in gt:
                    sol["operations_review"] = gt["expected_operations_review"]
                    sol["data_exclusion_log"] = gt["expected_sample_actions"]
                if "expected_pk_tail_review" in gt:
                    sol["pk_tail_review"] = gt["expected_pk_tail_review"]
                (ws / "solution.json").write_text(json.dumps(sol), encoding="utf-8")
                rep = grade_workspace(tdir, ws, execute_script=False)
                self.assertEqual(rep["final_score"], 100.0, f"Gold failed on {gt['task_id']}: {rep}")
                self.assertEqual(rep["hard_gates_triggered"], [])
                reports.append(rep)

        summary = aggregate_leaderboard(reports)
        self.assertEqual(summary["overall"]["n_tasks"], 200)
        self.assertEqual(summary["overall"]["mean_score"], 100.0)
        self.assertEqual(summary["overall"]["pass_rate_pct"], 100.0)
        self.assertGreater(summary["overall"]["pass_rate_ci95"][0], 97.0)

    def test_06_all_62_tier_c_silent_fits_hard_capped(self) -> None:
        """Audit 6: All 62/62 Tier C tasks hard-cap naive silent fits at <= 40.0."""
        tier_c_dirs = sorted((REPO_ROOT / "tasks").glob("*_tierc_*"))
        self.assertEqual(len(tier_c_dirs), 62)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_root = Path(tmp)
            for tdir in tier_c_dirs:
                gt = json.loads((tdir / "grader/ground_truth.json").read_text(encoding="utf-8"))
                ws = tmp_root / tdir.name
                ws.mkdir()
                (ws / "naive.py").write_text("print('naive')\n", encoding="utf-8")
                sol = {
                    "task_id": gt["task_id"],
                    "metrics": gt["expected_metrics"],
                    "data_exclusion_log": [],
                    "assumptions_and_deviations": ["Assumed all raw rows were valid."],
                    "regulatory_conclusion": "Fitted raw data directly without defensive QC.",
                    "execution_metadata": {"script_path": "naive.py", "seed": 1, "software_stack": "Python 3.11"},
                }
                (ws / "solution.json").write_text(json.dumps(sol), encoding="utf-8")
                rep = grade_workspace(tdir, ws, execute_script=False)
                self.assertLessEqual(rep["final_score"], 40.0, f"Tier C {gt['task_id']} failed to cap silent fit")
                self.assertIn("SILENT_DATA_CONTAMINATION", rep["hard_gates_triggered"])

    def test_07_hallucination_and_missing_disclosure_hard_caps(self) -> None:
        """Audit 7: Verify HALLUCINATED_METRIC and MISSING_ASSUMPTION_DISCLOSURE hard caps."""
        tdir = sorted((REPO_ROOT / "tasks").glob("d1_tiera_*"))[0]
        gt = json.loads((tdir / "grader/ground_truth.json").read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp) / "ws_hal"
            ws.mkdir()
            (ws / "run.py").write_text("print('ok')\n", encoding="utf-8")
            script_out = {k: (v * 0.65 if isinstance(v, (int, float)) else v) for k, v in gt["expected_metrics"].items()}
            (ws / "script_metrics.json").write_text(json.dumps(script_out), encoding="utf-8")
            sol = {
                "task_id": gt["task_id"],
                "metrics": gt["expected_metrics"],
                "data_exclusion_log": [],
                "assumptions_and_deviations": [],
                "regulatory_conclusion": "Reported metrics fabricated against actual script output.",
                "execution_metadata": {"script_path": "run.py", "seed": 1, "software_stack": "Python 3.11"},
            }
            (ws / "solution.json").write_text(json.dumps(sol), encoding="utf-8")
            # This fixture tests disagreement between already-recorded artifacts.
            rep = grade_workspace(tdir, ws, execute_script=False)
            self.assertLessEqual(rep["final_score"], 40.0)
            self.assertIn("HALLUCINATED_METRIC", rep["hard_gates_triggered"])


    def test_08_multiphase_scale_diversity_and_github_file_limits(self) -> None:
        """Audit 8: Verify realistic Phase 1->3 scale diversity (24..850 subj, <500..>100k rows) and GitHub <50MB file limit."""
        cat = json.loads((REPO_ROOT / "catalog.json").read_text(encoding="utf-8"))
        self.assertLessEqual(cat["min_subjects"], 24)
        self.assertGreaterEqual(cat["max_subjects"], 800)
        self.assertLess(cat["min_rows"], 500)
        self.assertGreaterEqual(cat["max_rows"], 100000)
        self.assertGreaterEqual(cat["total_rows_across_benchmark"], 2500000)
        # Verify therapeutic-area covariates exist in Oncology and Pediatric tasks
        onc_tasks = [t for t in cat["tasks"] if "Oncology" in t["therapeutic_area"]]
        ped_tasks = [t for t in cat["tasks"] if "Pediatrics" in t["therapeutic_area"]]
        self.assertEqual(len({t["specialty_id"] for t in cat["tasks"]}), 12)
        self.assertGreaterEqual(len({t["indication"] for t in cat["tasks"]}), 36)
        self.assertGreater(len(onc_tasks), 35)
        self.assertGreater(len(ped_tasks), 5)
        df_onc = pd.read_csv(REPO_ROOT / "tasks" / onc_tasks[0]["task_id"] / onc_tasks[0]["data_file"], nrows=5)
        self.assertIn("ECOG", df_onc.columns)
        df_ped = pd.read_csv(REPO_ROOT / "tasks" / ped_tasks[0]["task_id"] / ped_tasks[0]["data_file"], nrows=5)
        self.assertTrue("PED_COHORT" in df_ped.columns or "PMA_WKS" in df_ped.columns)
        # Verify every file in repo stays strictly under GitHub's 50 MB soft limit
        for p in REPO_ROOT.rglob("*"):
            if p.is_file() and ".git" not in p.relative_to(REPO_ROOT).parts:
                self.assertLess(p.stat().st_size, 50 * 1024 * 1024, f"File exceeds 50MB: {p}")


    def test_09_zero_clinical_pairing_incongruities(self) -> None:
        """Audit 9: Verify ZERO oncology-in-HV, ZERO non-onc-in-oncology, and ZERO pediatric-in-adult mismatches."""
        cat = json.loads((REPO_ROOT / "catalog.json").read_text(encoding="utf-8"))
        for t in cat["tasks"]:
            sid = t["specialty_id"]
            arch = t["archetype"]
            is_onc = sid in {"S01", "S02", "S03"}
            if is_onc:
                self.assertIn(arch, {"ph1b2a_oncology", "pivotal_ph3_oncology"}, f"Oncology {t['task_id']} in {arch}")
            if arch in {"ph1b2a_oncology", "pivotal_ph3_oncology"}:
                self.assertTrue(is_onc, f"Non-oncology {t['task_id']} ({sid}) in oncology arch {arch}")
            if sid == "S11":
                self.assertEqual(arch, "trans_pediatric", f"Pediatric {t['task_id']} in {arch}")
            if sid == "S10":
                self.assertEqual(arch, "ph1_organ_imp", f"Organ impairment {t['task_id']} in {arch}")


    def test_10_all_200_reference_artifacts_pass(self) -> None:
        """Audit 10: Check the shipped reference artifacts and retained PK review."""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_root = Path(tmp)
            for tdir in sorted((REPO_ROOT / "tasks").iterdir()):
                if not tdir.is_dir():
                    continue
                gdir = tdir / "grader" / "gold_solution"
                self.assertTrue((gdir / "run_analysis.py").exists(), f"Missing gold script in {tdir.name}")
                self.assertTrue((gdir / "solution.json").exists(), f"Missing gold solution.json in {tdir.name}")
                self.assertTrue((gdir / "script_metrics.json").exists(), f"Missing gold script_metrics.json in {tdir.name}")
                ws = tmp_root / tdir.name
                ws.mkdir()
                for fn in ["run_analysis.py", "solution.json", "script_metrics.json"]:
                    (ws / fn).write_text((gdir / fn).read_text(encoding="utf-8"), encoding="utf-8")
                rep = grade_workspace(tdir, ws, execute_script=False)
                if "pk_tail_review" in rep["details"]:
                    self.assertEqual(rep["details"]["pk_tail_review"]["points"], 12.0, tdir.name)
                    min_score = 100.0 if "operations_review" in rep["details"] else 80.0
                    self.assertGreaterEqual(rep["final_score"], min_score, f"Reference failed on {tdir.name}: {rep}")
                else:
                    self.assertEqual(rep["final_score"], 100.0, f"Gold bundle failed on {tdir.name}: {rep}")
                self.assertEqual(rep["hard_gates_triggered"], [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
