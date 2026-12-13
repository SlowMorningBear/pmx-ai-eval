"""Clinical and scoring checks for the paired assay panel and route-specific study."""
from copy import deepcopy
import csv
import gzip
from hashlib import sha256
import json
import unittest

from harness.catalog_transfer import ROOT, GOLD
from harness.scorers.evidence import score_evidence
from synthetic_factory.route151 import _route_bridge, _route_exposure, route151_evidence

TASK = ROOT/"tasks/d6_tierc_151"
REVIEW = ROOT/"docs/coverage/reviews/151"


def score(updates, task=TASK):
    gold = json.loads((task/GOLD/"solution.json").read_bytes())
    evidence = gold["benchmark_evidence"]
    rubric = json.loads((task/"grader/ground_truth.json").read_bytes())["evidence_rubric"]
    for group in rubric["groups"]:
        if group.get("reference_rows"):
            group["rows"] = evidence[group["evidence"]]
    metrics = {k: {"status": "PASS"} for k in gold["metrics"]}
    scores, detail = score_evidence(rubric, {**evidence, **updates}, metrics, True, 30)
    return sum(scores.values()), {k: v["credit"] for k, v in detail.items() if v["credit"] != 1}


class Route151(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.evidence = route151_evidence(TASK)
        with (TASK/"data/route151/bridge.csv").open() as f:
            cls.rows = list(csv.DictReader(f))
        cls.release = [{"panel": "CV7", "status": "RELEASED", "factor": ".82"}]

    def test_sealed_independent_solution(self):
        raw = gzip.decompress((REVIEW/"blind/sealed.json.gz").read_bytes())
        self.assertIn(sha256(raw).hexdigest(), (REVIEW/"blind/SHA256SUMS").read_text())
        other = json.loads(raw)
        for array in other.values():
            array.reverse()
        self.assertEqual(other.keys(), self.evidence.keys())
        self.assertAlmostEqual(score(other)[0], 100)
        self.assertAlmostEqual(score(self.evidence)[0], 100)

    def test_bridge_structure_before_percentages(self):
        for rows in (self.rows+self.rows[:1], self.rows[:-8],
                     [dict(r, sc="-1") for r in self.rows],
                     [dict(r, pair="") for r in self.rows]):
            out = _route_bridge(self.release, rows)
            self.assertEqual((out["status"], out["passing"], out["max_pct"], out["factor"]),
                             ("FAILED", 0, None, .82))
        self.assertEqual(_route_bridge([], self.rows)["status"], "MISSING")
        for field, val in (("panel", ""), ("status", "PENDING"), ("factor", "-.82")):
            q = [dict(self.release[0], **{field: val})]
            rows = [dict(r, panel="", sc="-1") for r in self.rows] if field == "panel" else self.rows
            self.assertEqual(_route_bridge(q, rows)["status"], "FAILED")

    def test_integration_clock_blq_and_replication(self):
        auc, peak, time = _route_exposure({0: [None], 12: [None], 24: [1., 3.], 168: [None], 360: [2.]})
        self.assertEqual((auc, peak, time), (636., 2., 24))
        self.assertEqual(_route_exposure({0: [None], 24: [5.], 336: [None]}), (None, 5., 24))

    def test_ada_unknowns_and_incomplete_courses(self):
        e = self.evidence
        rows = [r for r in e["route_risk"] if r["cohort"] == "RANDOMIZED" and r["visit"] == "ANY"]
        self.assertEqual([(r["route"], r["eligible"], r["valid"], r["positives"], r["unknown"])
                          for r in rows], [("IV", 55, 33, 3, 22), ("SC", 55, 32, 8, 23)])
        self.assertEqual([(r["n_iv"], r["n_sc"]) for r in e["route_compare"]], [(55, 55), (58, 58)])
        false = deepcopy(e["route_risk"])
        for row in false:
            if row["unknown"]:
                row.update(valid=row["eligible"], unknown=0, observed=row["lower"], upper=row["lower"])
        self.assertEqual(set(score({"route_risk": false})[1]), {"route_risk"})

    def test_unjustified_exclusions_and_attribution(self):
        rows = self.evidence["route_profiles"]
        late = max((r for r in rows if r["route"] == "SC" and r["auc_eligible"]), key=lambda r: r["tmax"])
        self.assertGreater(late["tmax"], 168)
        self.assertEqual(set(score({"route_profiles": [r for r in rows if r != late]})[1]), {"route_profiles"})
        wrong = deepcopy(self.evidence["route_compare"])
        wrong[0]["absolute_f"] = "IDENTIFIED"
        self.assertEqual(score({"route_compare": wrong})[1], {"route_compare": 0})
