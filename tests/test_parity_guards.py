#!/usr/bin/env python3
"""Regression tests for parity-script failure guards."""
import json
import math
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "parity"))
import p2_grids_parity as grids
import p2_intgrid_parity as intgrid
import p2_parity as points


class ParityGuardTests(unittest.TestCase):
    def test_nonfinite_integral_values_never_pass(self):
        self.assertFalse(intgrid.compare_printed("NaN", math.nan)[2])
        self.assertFalse(intgrid.compare_printed("1.0", math.nan)[2])
        self.assertFalse(intgrid.compare_printed("Infinity", math.inf)[2])
        self.assertTrue(intgrid.compare_printed("1.0000000000", 1.0)[2])

    def test_identical_nan_grid_line_is_a_failure(self):
        rows = []
        grids.cmp_columns("f", "cube data", ["NaN 1 2 3 4 5"], ["NaN 1 2 3 4 5"], rows, expected_cols=6)
        self.assertTrue(rows)
        self.assertFalse(rows[-1][-1])

    def test_grid_column_count_is_checked(self):
        rows = []
        grids.cmp_columns("f", "line.txt", ["1 2 3 4 5"], ["1 2 3 4"], rows, expected_cols=5)
        self.assertEqual(rows[0][2], "line 1 columns")
        self.assertFalse(rows[0][-1])

    def test_nonpositive_density_has_no_scale_criterion(self):
        out = json.dumps({"rho": [0.0], "grad": [[0.0, 0.0, 0.0]]})
        with patch.object(points.subprocess, "run", return_value=SimpleNamespace(stdout=out)):
            self.assertTrue(math.isinf(points.scale_bound("cli", "wf", [0, 0, 0], 13, 1)))
            self.assertTrue(math.isinf(points.scale_bound("cli", "wf", [0, 0, 0], 24, 1)))

    def test_not_implemented_is_a_failure_row(self):
        self.assertIsNone(points.status_failure("f", 1, "ok"))
        row = points.status_failure("f", 1, "not_implemented")
        self.assertIsNotNone(row)
        self.assertFalse(row[-1])


if __name__ == "__main__":
    unittest.main()
