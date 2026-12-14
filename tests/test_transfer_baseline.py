import math
import unittest

from harness.transfer_baseline import check_archive


class ArchiveTest(unittest.TestCase):
    def test_platform_roundoff_is_local_to_floats(self):
        original = {"measurements": [True, 1, 0.3, "KEEP", None]}
        check_archive(original, {"measurements": [True, 1, math.nextafter(.3, 1), "KEEP", None]})
        for i, changed in [(0, 1), (1, 1.), (2, .300000001), (2, math.nan),
                           (2, math.inf), (3, "DROP"), (4, 0)]:
            values = original["measurements"].copy()
            values[i] = changed
            with self.assertRaisesRegex(ValueError, "measurements"):
                check_archive(original, {"measurements": values})
        for bad in [{}, {"measurements": []}, {"extra": 0, **original}]:
            with self.assertRaises(ValueError):
                check_archive(original, bad)
