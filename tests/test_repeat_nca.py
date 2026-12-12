"""Independent quadrature receipts, interval validity and paired inference."""

import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

from scipy.integrate import quad
from synthetic_factory.repeat_course import concentration, write_public
from synthetic_factory.repeat_nca import repeat_evidence, _repeat_inference


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "docs/coverage/reviews/006"


class RepeatCourse(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        write_public(self.path)

    def edit(self, name, edits):
        path = self.path / "data/repeat" / (name + ".csv")
        with path.open() as source:
            rows = list(csv.DictReader(source))
        for row in rows:
            key = row.get("sample_id", row.get("dose_id"))
            row.update(edits.get(key, {}))
        with path.open("w", newline="") as dest:
            writer = csv.DictWriter(dest, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(reversed(rows))

    def test_mechanism_and_units(self):
        k = 5 / 85
        for n in [1, 7, 100]:
            observed = quad(lambda h: sum(concentration(h + i*24, 5, 85, 1.3)
                                          for i in range(n)), 0, 24)[0]
            exact = 100000 / 85 * 1.3 / (1.3-k) * (
                (1-math.exp(-24*n*k))/k - (1-math.exp(-24*n*1.3))/1.3)
            self.assertAlmostEqual(observed, exact, places=7)
        self.assertAlmostEqual(observed, 100000 / 5, places=7)
        self.assertAlmostEqual(concentration(1/k, 5, 85, k), 100000 / 85 / math.e)

    def test_sealed_analyses(self):
        for suffix in ["", "_changed"]:
            if suffix:
                self.edit("doses", {"RC003-D7": dict(status="NOT_GIVEN", actual_h="", amount_mg=0)})
            result = repeat_evidence(self.path)
            sealed = json.loads((REVIEW / ("independent" + suffix + ".json")).read_text())
            self.assertEqual(result.keys(), sealed.keys())
            for name, table in sealed.items():
                self.assertEqual(len(result[name]), len(table))
                for row, other in zip(result[name], table):
                    self.assertEqual(row.keys(), other.keys())
                    for key, val in other.items():
                        self.assertIs(type(row[key]), type(val))
                        if type(val) is float:
                            self.assertAlmostEqual(row[key], val, delta=1e-8)
                        else:
                            self.assertEqual(row[key], val)

    def test_interval_boundaries_and_blq(self):
        blq = dict(status="BLQ", ng_ml="")
        self.edit("samples", {"RC001-S1-09": dict(actual_h=24.1),
                              "RC002-S1-09": dict(order="POST"),
                              "RC003-S7-00": blq, "RC004-S7-09": blq, "RC005-S7-03": blq,
                              **{f"RC006-S7-{i:02d}": blq for i in range(1, 9)}})
        result = repeat_evidence(self.path)
        windows = {r["dose_id"]: r for r in result["repeat_windows"]}
        for dose, status in [("RC001-D1", "REDOSED"), ("RC002-D1", "REDOSED"),
                             ("RC003-D7", "INVALID_START"), ("RC004-D7", "INVALID_END"),
                             ("RC006-D7", "NO_INTERIOR")]:
            self.assertEqual(windows[dose]["status"], status)
            self.assertIsNone(windows[dose]["auc_0_24"])
            self.assertFalse(windows[dose]["bridged_blq"])
        self.assertTrue(windows["RC005-D7"]["bridged_blq"])
        self.assertGreater(windows["RC005-D7"]["auc_0_24"], 0)
        self.assertEqual(result["repeat_pairs"][2]["status"], "INELIGIBLE_WINDOW")
        self.assertIsNone(result["repeat_pairs"][2]["day7_predose_ng_ml"])
        self.assertEqual(result["repeat_inference"][0]["n_pairs"], 29)

    def test_insufficient_pairs(self):
        one = [dict(log_ratio=math.log(2))]
        for rows, gmr in [([], None), (one, 2)]:
            result = _repeat_inference(rows)
            self.assertEqual(result["gmr"], gmr)
            for key in ("log_se", "ci90_lower", "ci90_upper"):
                self.assertIsNone(result[key])
        self.assertEqual(_repeat_inference(one * 2)["ci90_lower"], 2)
