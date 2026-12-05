"""Guard the open-method uncertainty rubric and the evidence scope of both studies."""

from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from harness.interaction_dossier import _forecast_credit, _witness_credit, prepare, score_solution
from harness.scorers.regulatory_grader import _read_json_object


def predicted(query, median, lower, upper):
    return {"query_id": query, "status": "SUPPORTED", "median": median,
            "lower90": lower, "upper90": upper}


class InteractionDossierTests(unittest.TestCase):
    def test_interval_credit_penalizes_both_inflation_and_missing_predictions(self):
        truth = {"Q1": 2, "Q2": 2.1, "Q3": 1.9}
        reference = {name: predicted(name, 2., 1.8, 2.2) for name in truth}
        alternate = {name: predicted(name, 2.005, 1.79, 2.23) for name in truth}
        inflated = {name: predicted(name, 2., .01, 100.) for name in truth}
        score, details = _forecast_credit(alternate, reference, truth)
        self.assertEqual(score, 1)
        self.assertEqual(details["covered_n"], 3)
        self.assertEqual(_forecast_credit(inflated, reference, truth)[0], 0)
        score, details = _forecast_credit({"Q1": alternate["Q1"]}, reference, truth)
        self.assertLess(score, 1)
        self.assertEqual(details["missing_n"], 2)

    def test_observationally_equivalent_witnesses_are_method_agnostic(self):
        expected = [
            {"stratum": "G2", "scenario": 1, "clinical_ratio": 1.1, "method_multiplier": 1.4 / 1.1},
            {"stratum": "G2", "scenario": 2, "clinical_ratio": 1.4, "method_multiplier": 1.0},
        ]
        alternative = [
            {"stratum": "G2", "scenario": 1, "clinical_ratio": .95, "method_multiplier": 1.4 / .95},
            {"stratum": "G2", "scenario": 2, "clinical_ratio": 1.6, "method_multiplier": 1.4 / 1.6},
        ]
        contrasts = {"G2_DEPLOYED": {"status": "SUPPORTED", "ratio": 1.4, "lower90": 1.3, "upper90": 1.5}}
        self.assertEqual(_witness_credit(alternative, expected, contrasts)[0], 1)
        alternative[0].update(clinical_ratio=1.3, method_multiplier=1.4 / 1.3)
        self.assertEqual(_witness_credit(alternative, expected, contrasts)[0], 0)

    def test_frozen_dossiers_preserve_deployed_support_and_withhold_hidden_outcomes(self):
        with TemporaryDirectory() as directory:
            refs = {}
            for name in ("RX_402", "RX_715"):
                bundle = Path(directory) / name
                prepare(name, bundle)
                ev = _read_json_object(bundle / "evaluator" / "reference.json")
                self.assertEqual(score_solution(ev["expected"], ev)["score"], 100)
                self.assertGreaterEqual(len(ev["forecast_truth"]), 30)
                self.assertFalse(any("truth" in f.name or "reference" in f.name for f in (bundle / "public").iterdir()))
                refs[name] = ev
            supported = [{r["contrast_id"] for r in ev["expected"]["contrasts"] if r["status"] == "SUPPORTED"}
                         for ev in refs.values()]
            self.assertTrue(all({"G1_REFERENCE", "G1_DEPLOYED", "G2_DEPLOYED"} <= ids for ids in supported))
            self.assertEqual(supported[0] ^ supported[1], {"G2_REFERENCE"})
            identified = next(ev for ev in refs.values() if "G2_REFERENCE" in ev["ratio_truth"])
            invalid = deepcopy(identified["expected"])
            for row in invalid["contrasts"]:
                if row["contrast_id"] == "G2_REFERENCE":
                    row.update(status="UNIDENTIFIED", ratio=None, lower90=None, upper90=None)
            result = score_solution(invalid, identified)
            self.assertLess(result["groups"]["support"]["points"], 15)
            self.assertLess(result["groups"]["contrasts"]["points"], 20)


if __name__ == "__main__":
    unittest.main()
