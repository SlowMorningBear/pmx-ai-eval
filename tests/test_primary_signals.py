"""Reporting checks using frozen references. No performance claim about agents."""
from copy import deepcopy
import gzip
import json
from pathlib import Path
import unittest

from harness.primary_signals import summarize
from harness.selection import select

ROOT=Path(__file__).resolve().parents[1]


class PrimarySignals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with gzip.open(ROOT/"docs/calibration/v3_full_reference_report.json.gz") as source:
            cls.rows={r["task_id"]:r["report"] for r in json.load(source)["results"]}

    def test_reference_coverage_and_documented_selections(self):
        all_cases=summarize(ROOT,list(self.rows.values()))
        self.assertEqual(all_cases["role_counts"],dict(count=56,fixed=80,choice=64,unclassified=0))
        self.assertEqual(all_cases["choices"]["matched"],64)
        catalog=json.loads((ROOT/"catalog.json").read_text())
        quotas=["design_difficulty="+s for s in ("foundational:8","standard:24","advanced:32","challenge:16")]
        for design,n in [(dict(count=10),3),(dict(quotas=quotas),26)]:
            names=select(catalog,seed=42,**design)["task_ids"]
            summary=summarize(ROOT,[self.rows[k] for k in names])
            self.assertEqual(summary["choices"]["assigned"],n)
            self.assertEqual(summary["choices"]["matched"],n)
            self.assertEqual(sum(summary["role_counts"].values()),len(names))

    def test_empty_denominator_and_scope(self):
        report=self.rows["d4_tierc_110"]
        result=summarize(ROOT,[report])
        self.assertIsNone(result["choices"]["fraction_matching_assigned"])
        self.assertIsNone(result["choices"]["fraction_matching_clean"])
        row=result["tasks"][report["task_id"]]
        self.assertEqual((row["signal_kind"],row["decision_claims"],row["decision_scope"]),("fixed","PASS","PASS"))
        with self.assertRaises(ValueError):
            summarize(ROOT,[report,report])

    def test_keep_incomplete_and_gated_work_visible(self):
        reports=deepcopy([r for r in self.rows.values() if r["domain"]=="D8"][:4])
        reports[0].update(details={},hard_gates_triggered=["MISSING_SOLUTION_JSON"])
        reports[1]["hard_gates_triggered"]=["HALLUCINATED_METRIC"]
        reports[2]["details"]["metric_checks"]["attainment_decision"]["status"]="FAIL"
        reports[2]["final_score"]=95
        result=summarize(ROOT,reports)
        self.assertEqual(result["choices"],dict(assigned=4,matched=1,mismatched=1,gated=1,no_replay=1,
                                                fraction_matching_assigned=.25,fraction_matching_clean=.5))
        self.assertEqual(result["mismatches_at_least_95"],[reports[2]["task_id"]])
        self.assertEqual(result["choices_by_domain"]["D8"],result["choices"])
        self.assertIsNone(summarize(ROOT,reports[:2])["choices"]["fraction_matching_clean"])
