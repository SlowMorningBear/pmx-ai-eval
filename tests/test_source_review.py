"""Version scope and specimen identity decisions for 020 and 128."""
import json
import unittest

import pandas as pd

from synthetic_factory.source_release import REVIEW, SOURCE_CASES, source_sections
from synthetic_factory.source_review import source_history, source_asof


class HistoryTests(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((REVIEW/"source_plan.json").read_text())["views"]
        self.hist = pd.read_csv(REVIEW/(SOURCE_CASES[0]+".csv"), keep_default_na=False)
        self.keys = set(zip(self.hist.USUBJID, self.hist.PERIOD, self.hist.NOMTIME))

    def test_asof(self):
        for case in SOURCE_CASES:
            h = pd.read_csv(REVIEW/(case+".csv"), keep_default_na=False)
            keys = set(zip(h.USUBJID, h.PERIOD, h.NOMTIME))
            base = {key for key in keys if key[2] == 4}
            chain = source_history(h, keys)
            self.assertEqual(chain, source_history(h.iloc[::-1], keys))
            orphan = ("other", 1, 4.)
            for view, settings in self.settings.items():
                rejected, rows = source_asof(chain, base | {orphan}, view, settings)
                self.assertEqual(rejected, ({max(base)} if view == "B" else base) | {orphan})
                self.assertEqual(len(rows), 3)
                self.assertEqual(next(r["action"] for r in rows if r["status"] == "OPEN"), "RETAIN_FLAG")
                self.assertEqual(sum(r["action"] == "SENSITIVITY_EXCLUDE" for r in rows), int(view == "S"))

    def test_boundary_and_retraction_withdrawal(self):
        for stamp, n in (("2026-11-21T08:59:59Z", 2), ("2026-11-21T09:00:00Z", 1)):
            settings = dict(self.settings["B"], through=stamp)
            rejected, _ = source_asof(source_history(self.hist, self.keys), set(), "B", settings)
            self.assertEqual(len(rejected), n)
        no_retraction = source_history(self.hist[self.hist.version == 1], self.keys)
        self.assertEqual(len(source_asof(no_retraction, set(), "B", self.settings["B"])[0]), 2)

    def test_reject_ambiguous_history(self):
        for field, value in (("PERIOD", 3), ("source_id", "020-T7"), ("version", 3),
                             ("supersedes", "020-T7"), ("supersedes", ""), ("field", "shape"),
                             ("status", "OPEN"), ("effective_utc", "2026-11-17T09:00:00Z")):
            with self.subTest(field=field):
                altered = self.hist.copy()
                altered.loc[altered.version == 2, field] = value
                with self.assertRaises(ValueError):
                    source_history(altered, self.keys)

    def test_weights(self):
        self.assertEqual([v["weight"] for v in source_sections().values()], [2, 4, 3, 3, 4])


class SourceEvidenceTests(unittest.TestCase):
    def test_independent_cells_and_population(self):
        from docs.coverage.reviews.source.compare import compare
        from harness.catalog_transfer import ROOT, GOLD
        for case in SOURCE_CASES:
            task = ROOT/"tasks"/case
            tables = json.loads((task/GOLD/"solution.json").read_text())["benchmark_evidence"]
            self.assertEqual(compare(task, tables), json.loads((REVIEW/"comparison.json").read_text())[case])
            times = [r for r in tables["source_samples"] if r["inverted"]]
            self.assertTrue(times)
            for view in "ABS":
                rows = [r for r in tables["source_summary"] if r["view"] == view]
                self.assertEqual({r["excluded"] for r in rows}, {1 if view == "B" else 2})
                self.assertEqual({r["n"] for r in rows}, {33, 36} if case.startswith("d1") else {24})
                flag, = [r for r in tables["source_decisions"] if r["view"] == view and r["status"] == "OPEN"]
                self.assertEqual(flag["action"], "RETAIN_FLAG")
                raw, = [r for r in tables["source_samples"]
                        if all(r[k] == flag[k] for k in ("subject", "period", "nominal"))]
                self.assertTrue(raw["keep_"+view.lower()])
                self.assertEqual(raw["inverted"], case.startswith("d1"))

    def test_credit_at_risk(self):
        from copy import deepcopy
        from harness.catalog_transfer import ROOT, GOLD
        from harness.scorers.evidence import score_evidence

        for case in SOURCE_CASES:
            task = ROOT/"tasks"/case
            answer = json.loads((task/GOLD/"solution.json").read_text())
            truth = json.loads((task/"grader/ground_truth.json").read_text())
            rubric = truth["evidence_rubric"]
            evidence = answer["benchmark_evidence"]
            metrics = {k: {"status": "PASS"} for k in answer["metrics"]}
            for g in rubric["groups"]:
                if g.get("reference_rows"):
                    g["rows"] = evidence[g["evidence"]]

            def lost(name, rows):
                _, detail = score_evidence(rubric, {**evidence, name: rows}, metrics, True, 30)
                return {k: v["credit"] for k, v in detail.items() if v["credit"] != 1}

            for name, field in (("source_samples", "keep_a"), ("source_decisions", "event"),
                                ("source_population", "sequence"), ("source_summary", "estimate"),
                                ("source_periods", "sources")):
                rows = deepcopy(evidence[name][::-1])
                self.assertEqual(lost(name, rows), {})
                val = rows[0][field]
                rows[0][field] = not val if type(val) is bool else val+1 if type(val) is float else "invalid"
                wrong = lost(name, rows)
                self.assertEqual(set(wrong), {name})
                if name == "source_periods":
                    self.assertAlmostEqual(wrong[name], 1-1/len(rows), places=5)
                else:
                    self.assertEqual(wrong[name], 0)
            ledger = evidence["source_decisions"]
            self.assertEqual(lost("source_decisions", ledger+ledger[:1]), {"source_decisions": 0})

    def test_change_replays(self):
        from harness.catalog_transfer import ROOT, GOLD, prepare
        from tempfile import TemporaryDirectory
        from pathlib import Path
        with TemporaryDirectory() as folder:
            case = SOURCE_CASES[0]
            target = Path(folder)/case
            manifest = prepare(ROOT, case, target)
            self.assertEqual(set(manifest["variants"]), {"advance_retraction", "withdraw_retraction"})
            self.assertFalse((target/"baseline/grader").exists())
            for name in manifest["variants"]:
                path = target/"evaluator"/name/GOLD/"solution.json"
                tables = json.loads(path.read_text())["benchmark_evidence"]
                vals = {r["view"]: r["excluded"] for r in tables["source_summary"]}
                self.assertEqual(vals, dict(A=2,B=2,S=2) if name.startswith("withdraw") else dict(A=1,B=1,S=2))
                self.assertEqual(sum(r["status"] == "OPEN" for r in tables["source_decisions"]), 3)
