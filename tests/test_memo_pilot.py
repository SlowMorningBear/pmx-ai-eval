"""Review-only memo controls, isolated from official task credit."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from docs.coverage.reviews.memos.audit import HERE, stage
from docs.coverage.reviews.memos.pilot import check_inputs, decide, ledger, score, STATES, unique
from docs.coverage.reviews.memos.replay import report

EVIDENCE = json.loads((HERE / "evidence.json").read_text())
LEDGERS = json.loads((HERE / "ledgers.json").read_text())


class MemoTests(unittest.TestCase):
    def test_blind_reference(self):
        second = json.loads((HERE / "blind/results.json").read_text())
        for state in STATES:
            a, b = EVIDENCE[state], second[state]
            self.assertEqual(LEDGERS[state], ledger(state, EVIDENCE))
            if state.startswith("110"):
                for group, row in a.items():
                    self.assertEqual(row["n"], b[group]["eligible"])
                    self.assertEqual(row["assigned"], b[group]["assigned"])
                    self.assertAlmostEqual(row["gm"], b[group]["gm"])
                    if group != "NORMAL":
                        self.assertAlmostEqual(row["ratio"], b[group]["ratio"])
                        for field, val in zip(("low", "high"), b[group]["bounds"]):
                            self.assertAlmostEqual(row[field], val)
            else:
                for field in ("n", "hits"):
                    self.assertEqual(a["100"][field], b["observed_100"][field])
                for field, val in zip(("low", "high"), b["observed_100"]["ci95_pct"]):
                    self.assertAlmostEqual(a["100"][field], val)
                self.assertIsNone(b["observed_150"])
                self.assertIsNone(a["150"]["pct"])
                self.assertEqual(a["bridge"]["n"], b["donors150"])
                self.assertEqual(a["bridge"]["passed"], b["passed"])
                self.assertAlmostEqual(a["bridge"]["bias"], b["bias"])
                self.assertAlmostEqual(a["bridge"]["mean"], b["mean150"])

    def test_agreement(self):
        result = report()
        self.assertEqual(result, json.loads((HERE / "report.json").read_text()))
        self.assertTrue(result["engineering_check"])
        self.assertEqual(sum(r["decision"] for r in result["controls"]), 6)
        for row in result["controls"]:
            self.assertEqual(row["decision"], row["key"] == "000")
            self.assertEqual(row["quantitative"], len(LEDGERS[row["state"]]))

    def test_disagreement(self):
        self.assertIsNone(decide(["100", "010"]))
        self.assertEqual(decide(["100", "010", "101"]), "100")
        for value in (["000"], ["000", "000", "100"], ["000", "00X"]):
            with self.assertRaises(ValueError):
                decide(value)

    def test_revisions_and_partial_credit(self):
        for state in ("110", "200"):
            expected = LEDGERS[state+"R"]
            sub = dict(memo="Reader workflow test", claims=deepcopy(LEDGERS[state]))
            stale = score(sub, expected, ["000", "000"])
            self.assertFalse(stale["decision_credit"])
            self.assertEqual(stale["claims_passed"], len(expected)-1)
            sub["claims"] = deepcopy(expected[::-1])
            self.assertIsNone(score(sub, expected)["decision_credit"])
            self.assertTrue(score(sub, expected, ["000", "000"])["decision_credit"])
            sub["memo"] = "word " * 121
            self.assertFalse(score(sub, expected, ["000", "000"])["decision_credit"])

    def test_bad_claims(self):
        expected = LEDGERS["200"]
        for i, key, value in [(0, "n", 750), (0, "lower", 62.07), (0, "estimate", 64.2),
                              (1, "estimate", 0), (1, "hits", False), (1, "n", 606),
                              (2, "scope", "DIRECT"), (2, "unit", "mg"), (2, "estimate", float("nan"))]:
            rows = deepcopy(expected)
            rows[i][key] = value
            result = score(dict(memo="Test", claims=rows), expected, ["000"]*2)
            self.assertEqual(result["errors"], {expected[i]["source"]: [key]})
            self.assertEqual(result["claims_passed"], 2)
            self.assertFalse(result["decision_credit"])
        for rows in (expected*2, [dict(source="wrong")], [3]):
            with self.assertRaises(ValueError):
                score(dict(memo="Test", claims=rows), expected)
        with self.assertRaises(ValueError):
            json.loads('{"n": 1, "n": 2}', object_pairs_hook=unique)

    def test_public_exports(self):
        with TemporaryDirectory() as tmp:
            for state in STATES:
                check_inputs(state)
                path = Path(tmp) / state
                change = stage(path, state)
                self.assertEqual({p.name for p in path.iterdir()}, {"data", "docs"})
                self.assertEqual(change, EVIDENCE["withdrawn"] if state == "110R" else None)
                with self.assertRaises(FileExistsError):
                    stage(path, state)

    def test_collected_ratings(self):
        from hashlib import sha256
        from docs.coverage.reviews.memos.pilot import blind_text
        for state in STATES:
            folders = [HERE / "portable" / state]
            if state.endswith("R"):
                folders.append(HERE / "attempts" / state)
            for folder in folders:
                sub = json.loads((folder / "memo.json").read_text())
                receipt = json.loads((folder / "ratings.json").read_text())
                text = blind_text(state, EVIDENCE, sub["memo"])
                self.assertEqual(sha256(text.encode()).hexdigest(), receipt["review_sha256"])
                result = score(sub, LEDGERS[state], receipt["flags"])
                result.update(state=state, review_sha256=receipt["review_sha256"])
                self.assertEqual(result, json.loads((folder / "result.json").read_text()))
