"""PBPK model balance, event changes and source-gated evidence."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from harness.catalog_transfer import ROOT, GOLD, _qualify_transfer
from harness.model_transfers import MODELED_CHANGES
from harness.scorers.evidence import _score_rows
from synthetic_factory.release_pbpk import build_pbpk_substudy, evaluate_pbpk_substudy


class TestPBPKAudit(unittest.TestCase):
    def check_group(self, code, name):
        task = ROOT/"tasks"/f"d7_tierc_{code}"
        truth = json.loads((task/"grader/ground_truth.json").read_text())
        fields = json.loads((task/GOLD/"solution.json").read_text())["benchmark_evidence"]
        group, = [g for g in truth["evidence_rubric"]["groups"] if g["id"]==name]
        return dict(group, rows=fields[name])

    def test_amounts_checked_even_if_reported_residual_is_perfect(self):
        for case in (179,180):
            group = self.check_group(case,"model_prediction")
            for flaw in ("false total", "wrong muscle", "negative", "false residual", "invented forecast"):
                with self.subTest(case=case, flaw=flaw):
                    rows = deepcopy(group["rows"])
                    if flaw=="false total":
                        rows[0]["dose_to_date_mg"] += .001
                        rows[0]["gut_mg"] += .001
                    elif flaw=="wrong muscle":
                        rows[3]["muscle_mg"] *= 1.02
                    elif flaw=="negative":
                        rows[0]["muscle_mg"] = -.001
                        rows[0]["gut_mg"] += .001
                    elif flaw=="false residual":
                        rows[0]["blood_mg"] = .00015
                        rows[0]["mass_residual_mg"] = -.00015
                    else:
                        rows[-1]["blood_mg"] = 0
                    credit, detail = _score_rows(group,rows)
                    self.assertEqual(credit,0)
                    self.assertEqual(detail["field_mismatch_counts"]["pbpk_mass_balance"],1)

    def test_event_keys_and_inclusive_balance(self):
        group = self.check_group(180,"model_prediction")
        rows = deepcopy(group["rows"])
        rows[0].update(blood_mg=.0002, mass_residual_mg=.0002)
        self.assertEqual(_score_rows(group,rows)[0],1)
        for broken in (rows[1:], rows+[dict(rows[0], blood_mg=33)], rows+[dict(rows[0], time_h=999)]):
            score, detail = _score_rows(group,broken)
            self.assertEqual(score,0)
            self.assertEqual(detail["field_mismatch_counts"]["pbpk_prediction_keys"],1)
        rows[0]["blood_mg"] += 1e-9
        self.assertEqual(_score_rows(group,rows)[0],0)

    def test_rounding_and_masked_later_scenario(self):
        for case in (179,180):
            group = self.check_group(case,"model_prediction")
            rows = [{k:round(v,6) if isinstance(v,float) else v for k,v in row.items()}
                    for row in reversed(group["rows"])]
            self.assertEqual(_score_rows(group,rows)[0],1)
            row = next(r for r in rows if r["scenario_id"]=="HOLDOUT_01" and r["time_h"]>8)
            field = "bile_mg" if case==180 else "enzyme_ratio"
            self.assertGreater(row[field],0)
            row[field] *= 1.02
            credit = _score_rows(group,rows)[0]
            self.assertEqual(credit,0 if case==180 else 1)

    def test_scenario_clock_and_meal_jump_are_required(self):
        group = self.check_group(180,"model_events")
        target = {r["source_id"]:r for r in group["rows"]}
        self.assertIsNone(target["HOLDOUT_02-MEAL02"]["actual_time_h"])
        self.assertEqual(target["HOLDOUT_01-MEAL01"]["actual_time_h"],5.75)
        for k,v in (("actual_time_h",6.), ("gut_delta_mg",0.), ("bile_delta_mg",0.)):
            rows = deepcopy(target)
            rows["HOLDOUT_01-MEAL01"][k] = v
            self.assertEqual(_score_rows(group,list(rows.values()))[0],0)

    def test_independent_solvers_and_complete_revised_ledgers(self):
        for case in (179,180):
            key = f"d7_tierc_{case}"
            independent = json.loads((ROOT/"docs/coverage/reviews/pbpk/independent"/f"ensemble_{case}.json").read_text())
            plan, tables = build_pbpk_substudy(key,"C")
            if case==179:
                ledger = tables["pbpk_physiology.csv"]
                ledger.loc[ledger.scenario_id.eq("HOLDOUT_02") & ledger.parameter.eq("liver_partition"),"value"] = 1.9
            else:
                ledger = tables["pbpk_events.csv"]
                ledger.loc[ledger.source_id.eq("HOLDOUT_02-MEAL02"),"actual_time_h"] = 16.25
            actual = json.loads(json.dumps(evaluate_pbpk_substudy(plan,tables),allow_nan=False))
            for name in ("model_fit","model_prediction","model_events"):
                group = self.check_group(case,name)
                self.assertEqual(_score_rows(dict(group,rows=actual[name]),independent[name])[0],1)
            if case==180:
                ledger.loc[ledger.source_id.eq("HOLDOUT_02-MEAL02"),"actual_time_h"] = 16.
                wrong = evaluate_pbpk_substudy(plan,tables)
                self.assertEqual(_score_rows(dict(group,rows=actual[name]),wrong[name])[0],0)

    def test_baseline_success_cannot_mask_stale_transfers(self):
        for key in ("d7_tierc_179","d7_tierc_180"):
            checks = dict.fromkeys(("model_scope","model_prediction","model_fit","model_events"),{"status":"PASS"})
            good = {"details":{"evidence_checks":checks,"replay_status":"completed"}}
            variant, = MODELED_CHANGES[key]
            result = dict(task_id=key,baseline=good,variants={variant:deepcopy(good)})
            _qualify_transfer(result)
            self.assertTrue(result["pbpk_qualification"]["passed"])
            del result["variants"][variant]["details"]["evidence_checks"]["model_events"]
            _qualify_transfer(result)
            self.assertEqual(result["pbpk_qualification"]["issues"],{variant:["model_events"]})
