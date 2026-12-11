"""Unit tests for the shared legacy skeleton/token comparator."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "parity"))
from openmtf_parity.rules.text import compare_lines, compare_tokens, skeleton  # noqa: E402


class TextRulesTest(unittest.TestCase):
    def test_one_unit_boundary(self):
        self.assertTrue(compare_tokens("1.2349", "1.2348")[0])
        self.assertFalse(compare_tokens("1.2350", "1.2348")[0])

    def test_nonfinite_and_overflow(self):
        self.assertTrue(compare_tokens("NaN", "NaN")[0])
        self.assertFalse(compare_tokens("0.0000", "NaN")[0])
        self.assertTrue(compare_tokens("*****", "*****")[0])
        self.assertFalse(compare_tokens("1.0000", "*****")[0])

    def test_ordered_skeleton_match(self):
        diffs, failures = compare_lines(["a 1.00", "b 2.00"], ["b 2.00", "a 1.00"])
        self.assertEqual(len(diffs), 1)
        self.assertEqual(len(failures), 1)
        self.assertEqual(skeleton("a 1.00"), "a #")

    def test_unmatched_line_is_structural_failure(self):
        diffs, failures = compare_lines(["a 1.00"], ["b 2.00"])
        self.assertEqual(diffs, [])
        self.assertEqual(len(failures), 1)


if __name__ == "__main__":
    unittest.main()
