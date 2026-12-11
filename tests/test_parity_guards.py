#!/usr/bin/env python3
"""Regression tests for parity failure guards (unified engine tools/parity/openmtf_parity, P8-M3).

The same five guards as before the engine existed (they were tests of p2_intgrid_parity / p2_grids_parity /
p2_parity, which are now wrappers of the engine). Run: python3 -I tests/test_parity_guards.py
"""
import math
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "parity"))
from openmtf_parity.compare.text import compare_columns  # noqa: E402
from openmtf_parity.report import CaseRecord  # noqa: E402
from openmtf_parity.rules.basic import strict_one_unit  # noqa: E402
from openmtf_parity.rules.scale import ScaleRules  # noqa: E402
from openmtf_parity.suites.p2 import record_cli_failure  # noqa: E402
from openmtf_parity.tolerances import Tolerances  # noqa: E402


class FakeRunner:
    """Stands in for the CLI: every `point ... --json` call returns rho = 0, grad = 0."""

    def json(self, args, case_id=""):
        return {"rho": [0.0], "grad": [[0.0, 0.0, 0.0]]}


class ParityGuardTests(unittest.TestCase):
    def test_nonfinite_integral_values_never_pass(self):
        self.assertFalse(strict_one_unit("NaN", math.nan)[0])
        self.assertFalse(strict_one_unit("1.0", math.nan)[0])
        self.assertFalse(strict_one_unit("Infinity", math.inf)[0])
        self.assertTrue(strict_one_unit("1.0000000000", 1.0)[0])

    def test_identical_nan_grid_line_is_a_failure(self):
        rec = CaseRecord("t", "f")
        compare_columns(rec, "cube data", ["NaN 1 2 3 4 5"], ["NaN 1 2 3 4 5"], expected_cols=6)
        self.assertEqual(rec.values_failed, 1)
        self.assertEqual(rec.failures[-1]["where"], "line 1 non-finite")

    def test_grid_column_count_is_checked(self):
        rec = CaseRecord("t", "f")
        compare_columns(rec, "line.txt", ["1 2 3 4 5"], ["1 2 3 4"], expected_cols=5)
        self.assertEqual(rec.failures[0]["where"], "line 1 columns")
        self.assertEqual(rec.values_failed, 1)

    def test_nonpositive_density_has_no_scale_criterion(self):
        rules = ScaleRules(Tolerances())
        self.assertTrue(math.isinf(rules.p2_function_bound(FakeRunner(), "wf", [0, 0, 0], 13, 1)))
        self.assertTrue(math.isinf(rules.p2_function_bound(FakeRunner(), "wf", [0, 0, 0], 24, 1)))

    def test_not_implemented_is_a_failure_row(self):
        rec = CaseRecord("t", "f")
        record_cli_failure(rec, "f1", SimpleNamespace(stderr="openmtf: error: func 99 not implemented\n"))
        self.assertEqual(rec.values_failed, 1)
        self.assertEqual(rec.failures[0]["openmtf"], "not_implemented")
        rec = CaseRecord("t", "f")
        record_cli_failure(rec, "f1", SimpleNamespace(stderr="boom"))
        self.assertTrue(rec.failures[0]["openmtf"].startswith("error: "))


if __name__ == "__main__":
    unittest.main()
