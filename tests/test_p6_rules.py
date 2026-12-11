"""Focused tests for migrated P6 file rules."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "parity"))
from openmtf_parity.rules import p6_files  # noqa: E402


class P6RulesTest(unittest.TestCase):
    def test_matrix_rounding_boundary(self):
        ref = "Total SCF Density                   R   N=           2\n1.000000000000 0.500000000000\n"
        diffs = ["line 2: 1.0000000000005 vs 1.000000000000",
                 "line 2: 0.500000000002 vs 0.500000000000"]
        rest, reported = p6_files.matrix_rounding(diffs, ref)
        self.assertEqual(rest, [diffs[1]])
        self.assertEqual(reported, 1)

    def test_cmp_text_one_unit_and_structure(self):
        count, diffs = p6_files.cmp_text("1.2348\n", "1.2349\n")
        self.assertEqual((count, diffs), (1, []))
        count, diffs = p6_files.cmp_text("1.2348\n", "1.2350\n")
        self.assertEqual(count, 1)
        self.assertEqual(len(diffs), 1)

    def test_nbo47_rounding(self):
        ref = "NBAS=2\n$OVERLAP\n1.0 0.5\n0.5\n$END\n"
        diffs = ["line 3: 1.0000000000005 vs 1.0", "line 3: 0.500000000002 vs 0.5"]
        rest, reported = p6_files.nbo47_rounding(diffs, ref)
        self.assertEqual(rest, [diffs[1]])
        self.assertEqual(reported, 1)


if __name__ == "__main__":
    unittest.main()
