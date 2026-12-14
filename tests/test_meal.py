"""Food-effect crossover. Assert observed endpoints, paired eligibility and interpretation."""
import csv
from copy import deepcopy
import json
from math import exp
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from docs.coverage.reviews.meal.compare import compare
from harness.catalog_transfer import ROOT, GOLD, prepare
from harness.scorers.evidence import _score_rows
from harness.transfer_baseline import transfer_baseline
from synthetic_factory.meal import _meal_decision, _meal_effect, _meal_pk, _meal_screen


class TestMeal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.task = ROOT/"tasks/d5_tiera_113"
        cls.data = cls.task/"data/meal"
        # Validate the archived answer, then compare both ledgers in the same runtime.
        cls.old = transfer_baseline(cls.task)["benchmark_evidence"]
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"bundle"
            manifest = prepare(ROOT,cls.task.name,out)
            assert manifest["variants"]["late_meal"]["reference_score"] == 100
            revised = out/"evaluator/late_meal"
            cls.new = json.loads((revised/GOLD/"solution.json").read_text())["benchmark_evidence"]

    def rows(self, name):
        with (self.data/(name+".csv")).open() as stream:
            return [r for r in csv.DictReader(stream) if r["dose_id"]=="D-MEAL001-2"]

    def test_observed_reconciliation(self):
        self.assertEqual({p.name for p in self.data.iterdir()},
                         {"assignment.csv","meal.csv","dose.csv","samples.csv","adjudication.csv"})
        for evidence, name in [(self.old,"original"), (self.new,"revised")]:
            self.assertEqual(compare(evidence,name)["fields"],1571)
        self.assertEqual(self.old["meal_pk"], self.new["meal_pk"])
        self.assertEqual(self.old["meal_decision"], self.new["meal_decision"])

    def test_boundaries(self):
        a,d,m = [self.rows(k)[0] for k in ("assignment","dose","meal")]
        for t,ok in (("07:24:59",False),("07:25:00",True),("07:35:00",True),("07:35:01",False)):
            changed = dict(m,start_utc="2026-01-12T"+t+"Z")
            self.assertEqual(_meal_screen(a,d,changed,"2026-01-05T08:00:00Z")["eligible"],ok)
        self.assertEqual(_meal_decision(None,False),"INSUFFICIENT")
        self.assertEqual(_meal_decision(True,False),"CRITERION_NOT_MET")
        rows = [dict(included=True, sequence=s, log_ratio=0.) for s in ["FC","FC","CF"]]
        self.assertIsNone(_meal_effect(rows,"Cmax")["ratio"])

    def test_tail_is_separate(self):
        samples = self.rows("samples")
        samples[-2].update(status="BLQ",ng_ml="")
        pk = _meal_pk(samples,100)
        self.assertTrue(pk["common_window"] and pk["Cmax"] and pk["AUClast"])
        self.assertIsNone(pk["AUCinf"])
        for r in samples[-4:]:
            r.update(status="QUANTIFIED",ng_ml=str(100*exp(-.001*float(r["time_h"]))))
        pk = _meal_pk(samples,100)
        self.assertGreater(pk["fraction"], .20)
        self.assertTrue(pk["half_life"] and pk["rate"])
        self.assertIsNone(pk["CL_F"])

    def test_wrong_answers_lose_credit(self):
        truth = json.loads((self.task/"grader/ground_truth.json").read_text())
        for group in truth["evidence_rubric"]["groups"]:
            k = group["id"]
            if not k.startswith("meal_"):
                continue
            target = self.new[k]
            check = dict(group,rows=target)
            self.assertEqual(_score_rows(check, target)[0], 1)
            if k in {"meal_periods", "meal_pairs", "meal_summary", "meal_effects"}:
                self.assertLess(_score_rows(check,self.old[k])[0],1)
            wrong = deepcopy(target)
            if k=="meal_decision":
                wrong[0]["joint"]="MEETS_PRESPECIFIED_BE_CRITERIA"
            elif k=="meal_effects":
                wrong[0]["ratio"]=1/wrong[0]["ratio"]
            elif k=="meal_pairs":
                wrong[0]["included"]=True
            else:
                continue
            self.assertEqual(_score_rows(check,wrong)[0],0)
