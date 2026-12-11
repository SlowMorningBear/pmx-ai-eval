import json
import unittest

from harness.selection import ROOT, select


class SelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))

    def test_seeded_random_is_stable_when_catalog_order_changes(self):
        first = select(self.catalog, seed=42, count=10)
        reordered = {"tasks": self.catalog["tasks"][::-1]}
        self.assertEqual(first, select(reordered, seed=42, count=10))
        self.assertEqual(len(set(first["task_ids"])), 10)
        self.assertNotEqual(first["task_ids"], select(self.catalog, seed=43, count=10)["task_ids"])

    def test_quota_distribution_and_invalid_requests(self):
        expected = {"foundational": 8, "standard": 24, "advanced": 32, "challenge": 16}
        quotas = [f"design_difficulty={group}:{count}" for group, count in expected.items()]
        result = select(self.catalog, seed=42, quotas=quotas)
        self.assertEqual(len(set(result["task_ids"])), 80)
        self.assertEqual(result["counts"]["design_difficulty"], expected)
        filtered = select(self.catalog, seed=42, count=3, where="domain=D5,tier=C")
        self.assertEqual(filtered["counts"]["domain"], {"D5": 3})
        self.assertEqual(filtered["counts"]["tier"], {"C": 3})
        modeled = select(self.catalog, seed=42, quotas=["model_family=poppk:2", "model_family=pbpk:2",
                                                       "model_family=qsp:2"])
        self.assertEqual(modeled["counts"]["model_family"], {"pbpk": 2, "poppk": 2, "qsp": 2})
        with self.assertRaisesRegex(ValueError, "overlaps"):
            select(self.catalog, seed=42, quotas=["tier=C:3", "domain=D5,tier=C:2"])
        with self.assertRaisesRegex(ValueError, "available"):
            select(self.catalog, seed=42, quotas=["design_difficulty=challenge:25"])
        with self.assertRaisesRegex(ValueError, "Unknown rubric 3 tasks"):
            select(self.catalog, seed=42, task_ids=["missing"])


if __name__ == "__main__":
    unittest.main()
