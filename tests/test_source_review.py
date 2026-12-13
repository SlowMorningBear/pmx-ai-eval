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
