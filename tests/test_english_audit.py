import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from harness.english_audit import findings, suspect


class EnglishAuditTest(unittest.TestCase):
    def test_scientific_text(self):
        self.assertFalse(suspect("Δ ≥ 1 µg/mL — Gómez et al."))

    def test_encoded_scripts(self):
        escape = chr(92)
        for encoded in (escape + "u4e2d", escape + "U00020000", escape + "ud840" + escape + "udc00",
                        "&#" + "20013;", "&#" + "x4e2d;"):
            self.assertTrue(suspect(encoded), encoded)

    def test_path_and_rows(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            data = f"column\n{chr(20013)}\n".encode()
            name = f"{chr(20013)}.csv"
            (root / name).write_bytes(data)
            self.assertEqual(list(findings(root, name)), [f"{name}: path", f"{name}:2"])
            (root / "data.gz").write_bytes(gzip.compress(data))
            self.assertEqual(list(findings(root, "data.gz")), ["data.gz:2"])
