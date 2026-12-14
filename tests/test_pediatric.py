"""Decision boundaries and independent qualification of pediatric PK work."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from docs.coverage.reviews.pediatric.compare import compare
from docs.coverage.reviews.pediatric.blind.solve import solve
from harness.catalog_transfer import ROOT, GOLD, _qualify_transfer
from harness.transfer_baseline import transfer_baseline
from harness.pediatric_transfer import PED_CHANGES, revise_pediatric
from harness.scorers.regulatory_grader import copy_public_inputs
from harness.scorers.evidence import _score_rows
from synthetic_factory.pediatric import pediatric_evidence
from synthetic_factory.pediatric_release import PED_CASES, PED_REVIEW, pediatric_sections


def observed(task):
    return pediatric_evidence(task, json.loads((task/"docs/analysis_plan.json").read_text()))


def reference(task):
    return json.loads((task/GOLD/"solution.json").read_text())["benchmark_evidence"]


def pick(table, group):
    row, = [r for r in table if r["study"] == "NEW" and r["stratum"] == group]
    return row


class PediatricTests(unittest.TestCase):
    def test_all_sealed_fields(self):
        expected = json.loads((PED_REVIEW/"comparison.json").read_text())
        for case in PED_CASES:
            task = ROOT/"tasks"/case
            result = compare(task,reference(task))
            self.assertEqual(result["fields"],expected[case]["fields"])
            self.assertEqual(result["rows"],expected[case]["rows"])
            self.assertLess(result["max_absolute_error"],1e-6)
            self.assertFalse(any(task.rglob("withheld.csv")))

    def test_every_revision_against_independent_implementation(self):
        for case, variants in PED_CHANGES.items():
            task = ROOT/"tasks"/case
            old = transfer_baseline(task)["benchmark_evidence"]
            for variant in variants:
                with self.subTest(case=case, variant=variant), TemporaryDirectory() as tmp:
                    target = Path(tmp)
                    copy_public_inputs(task,target)
                    revised,edit = revise_pediatric(task,target,variant)
                    tables = revised["benchmark_evidence"]
                    compare(target,tables,solve(target))
                    if variant == "restore_band":
                        label = "CHILD" if case.endswith("105") else "INFANT"
                        a = pick(old["ped_flow"],label)
                        b = pick(tables["ped_flow"],label)
                        self.assertEqual(a["assigned"],b["assigned"])
                        self.assertEqual(a["n"]+1,b["n"])
                        self.assertFalse(a["supported"])
                        self.assertEqual(b["supported"],label=="CHILD")
                        if label == "CHILD":
                            self.assertEqual(b["coverage"],.8)
                            self.assertEqual(edit["decisions"][label],"MATCH_SHOWN")
                        else:
                            self.assertEqual(edit["decisions"][label],"STRATUM_UNSUPPORTED")
                    elif variant=="narrower_margin":
                        self.assertEqual(old["ped_contrast"],tables["ped_contrast"])
                        self.assertIn("MATCH_NOT_SHOWN",edit["decisions"].values())
                    elif variant=="restrict_domain":
                        self.assertEqual(old["ped_decision"],tables["ped_decision"])
                        self.assertTrue(all(r["auc"] is None for r in tables["ped_projection"]))
                    else:
                        self.assertEqual(old["ped_contrast"],tables["ped_contrast"])
                        self.assertTrue(all(r["target_ratio"] is None for r in tables["ped_decision"]))

    def test_ledger_and_infant_support(self):
        for case in PED_CASES:
            tables = reference(ROOT/"tasks"/case)
            subjects = tables["ped_subjects"]
            self.assertEqual(sum(r["reason"]=="OTHER_ADULT" for r in subjects),6 if case.endswith("105") else 8)
            self.assertTrue(any(r["reason"]=="NO_LATE" and r["auc"] for r in subjects))
            self.assertEqual(sum(r["reason"]=="NO_SAMPLES" for r in subjects),3)
            self.assertTrue(all(r["status"]=="NO_DOSSIER" for r in tables["ped_decision"]
                                if r["study"]=="HIST"))
            self.assertEqual(pick(tables["ped_flow"],"ADULT")["n"],30)
            if case.endswith("107"):
                scenarios = tables["ped_projection"]
                self.assertEqual(sum(r["status"]=="OUTSIDE_DOMAIN" for r in scenarios),3)
                valid = sorted((r for r in scenarios if r["auc"]),key=lambda r:r["tm50"])
                self.assertEqual(len(valid),3)
                self.assertGreater(valid[-1]["auc"],valid[0]["auc"])
                self.assertIsNone(pick(tables["ped_contrast"],"INFANT")["lower"])
                self.assertEqual(pick(tables["ped_decision"],"INFANT")["status"],"STRATUM_UNSUPPORTED")

    def test_document_and_eligibility_are_separate(self):
        task = ROOT/"tasks"/PED_CASES[1]
        with TemporaryDirectory() as tmp:
            target = Path(tmp)
            copy_public_inputs(task,target)
            folder = target/"data/pediatric"
            people = pd.read_csv(folder/"subjects.csv")
            missing = set(people[people.stratum=="ADULT"].subject.iloc[:10])
            f = folder/"samples.csv"
            samples = pd.read_csv(f)
            samples[~samples.subject.isin(missing)].to_csv(f,index=False)
            a = observed(target)
            self.assertTrue(all(r["status"]=="ADULT_UNSUPPORTED" for r in a["ped_projection"]))
            self.assertIsNotNone(pick(a["ped_contrast"],"CHILD")["ratio"])
            self.assertIsNone(pick(a["ped_decision"],"CHILD")["target_ratio"])
            (folder/"adult_source.json").write_text('{"released": false}')
            b = observed(target)
            self.assertEqual(a["ped_contrast"],b["ped_contrast"])
            self.assertTrue(all(r["status"]=="NO_DOSSIER" for r in b["ped_projection"]))

    def test_fault_controls(self):
        for case in PED_CASES:
            tables = reference(ROOT/"tasks"/case)
            sections = pediatric_sections(case.endswith("107"))
            for name,spec in sections.items():
                group = dict(spec,id=name,rows=tables[name])
                rows = deepcopy(tables[name][::-1])
                self.assertEqual(_score_rows(group,rows)[0],1)
                self.assertLess(_score_rows(group,rows+rows[:1])[0],1)
                if name == "ped_subjects":
                    rows[0]["usable"] = int(rows[0]["usable"])
                elif name == "ped_flow":
                    rows[0]["assigned"] -= 1
                elif name == "ped_contrast":
                    rows[0]["ratio"] = rows[0]["per_mg"]
                elif name == "ped_decision":
                    rows[0]["advice"] = "ALL_CHILDREN"
                else:
                    rows[0]["auc"] = float("nan")
                fraction = _score_rows(group,rows)[0]
                self.assertLess(fraction,1)
                if spec["exact"]:
                    self.assertEqual(fraction,0)
            missing = {"task_id":case,"baseline":{},"variants":{}}
            _qualify_transfer(missing)
            self.assertFalse(missing["pediatric_qualification"]["passed"])
