#!/usr/bin/env python3
"""Rules of the unified parity engine (tools/parity/openmtf_parity, P8-M3): positive, negative and boundary cases.

Run: python3 -I tests/test_parity_rules.py
"""
import math
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "parity"))
from openmtf_parity import numbers  # noqa: E402
from openmtf_parity.compare.cube import compare_cube  # noqa: E402
from openmtf_parity.compare.json import compare_json  # noqa: E402
from openmtf_parity.compare.text import compare_columns, compare_stat, compare_tokens  # noqa: E402
from openmtf_parity.report import CaseRecord, Summary  # noqa: E402
from openmtf_parity.rules.basic import one_printed_unit, strict_one_unit, within_units  # noqa: E402
from openmtf_parity.rules.scale import ScaleRules  # noqa: E402
from openmtf_parity.suites import ConfigError, Context  # noqa: E402
from openmtf_parity.suites.manifest import Manifest  # noqa: E402
from openmtf_parity.tolerances import Tolerances  # noqa: E402

TOL = Tolerances()


def rec():
    return CaseRecord("t", "case")


class Numbers(unittest.TestCase):
    def test_forms(self):
        self.assertEqual(numbers.parse("1.234"), (1.234, 1e-3))
        self.assertEqual(numbers.value("-.5"), -0.5)
        self.assertEqual(numbers.unit("12"), 1.0)
        self.assertAlmostEqual(numbers.value("0.1234D+02"), 12.34)
        self.assertAlmostEqual(numbers.unit("0.1234E-05"), 1e-9, delta=1e-24)
        # Fortran E format with a 3-digit exponent drops the 'E'
        self.assertAlmostEqual(numbers.value("0.1231098109-103"), 0.1231098109e-103, delta=1e-118)
        self.assertEqual(numbers.unit_decimal("0.1231098109-103"), Decimal("1e-113"))
        self.assertEqual(numbers.to_decimal("0.25D-01"), Decimal("0.025"))

    def test_nonfinite(self):
        self.assertTrue(math.isnan(numbers.value("NaN")))
        self.assertEqual(numbers.value("-Infinity"), -math.inf)
        self.assertEqual(numbers.unit("NaN"), 0.0)
        self.assertTrue(numbers.is_number("Infinity"))
        self.assertFalse(numbers.is_number("abc"))
        with self.assertRaises(ValueError):
            numbers.unit("1.0x")


class OnePrintedUnit(unittest.TestCase):
    def test_boundary(self):
        self.assertTrue(one_printed_unit("1.000", 1.0009)[0])
        self.assertFalse(one_printed_unit("1.000", 1.0011)[0])
        self.assertTrue(one_printed_unit("0.5000E+01", 5.0009)[0])
        # exactly one unit in floating point is 0.001000000000000334 > 0.001: what the legacy float guards absorb
        self.assertFalse(one_printed_unit("0.5000E+01", 5.001)[0])
        self.assertTrue(one_printed_unit("0.5000E+01", 5.001, guard=1e-9)[0])
        self.assertFalse(one_printed_unit("0.5000E+01", 5.0011)[0])

    def test_nonfinite(self):
        self.assertTrue(one_printed_unit("NaN", math.nan)[0])
        self.assertFalse(one_printed_unit("NaN", 0.0)[0])
        self.assertFalse(one_printed_unit("1.0", math.nan)[0])
        self.assertTrue(one_printed_unit("Infinity", math.inf)[0])
        self.assertFalse(one_printed_unit("Infinity", -math.inf)[0])

    def test_strict_for_integrals(self):
        self.assertTrue(strict_one_unit("2.5000000000", 2.5)[0])
        self.assertFalse(strict_one_unit("NaN", math.nan)[0])

    def test_guard_is_relative_to_one_unit(self):
        self.assertTrue(within_units(1.0 + 5e-10, 1.0, guard=1e-9))
        self.assertFalse(within_units(1.0 + 2e-9, 1.0, guard=1e-9))
        self.assertFalse(within_units(1.0 + 1e-15, 1.0, guard=0.0))


class Columns(unittest.TestCase):
    def test_identical_and_within(self):
        r = rec()
        compare_columns(r, "f", ["1.00 2.00", "3.00 4.00"], ["1.00 2.00", "3.01 4.00"])
        self.assertEqual((r.values_compared, r.values_failed), (4, 0))

    def test_beyond_one_unit(self):
        r = rec()
        compare_columns(r, "f", ["1.00 2.00"], ["1.00 2.02"])
        self.assertEqual(r.values_failed, 1)
        self.assertEqual(r.failures[0]["where"], "line 1 col 2")

    def test_short_identical_line_passes_column_count(self):
        # last line of a cube z-row: fewer than six values, identical text
        r = rec()
        compare_columns(r, "cube", ["1 2 3 4 5 6", "7 8"], ["1 2 3 4 5 6", "7 8"], expected_cols=6)
        self.assertEqual((r.values_compared, r.values_failed), (8, 0))

    def test_short_differing_line_fails_column_count(self):
        r = rec()
        compare_columns(r, "cube", ["7.0 8.0"], ["7.1 8.0"], expected_cols=6)
        self.assertEqual(r.failures[0]["where"], "line 1 columns")

    def test_line_count(self):
        r = rec()
        compare_columns(r, "f", ["1", "2"], ["1"])
        self.assertEqual(r.failures[0]["where"], "line count")

    def test_abs_tol_rule(self):
        tol = Decimal(str(TOL.get("becke_weight", "abs_tol")))  # 1e-15
        cases = [  # (reference, ours, failed, passed by the rule); unit of 0.xxxxxxxxE-08 is 1e-16
            ("0.10000000E-08", "0.10000001E-08", 0, 0),  # one unit: the rule is not needed
            ("0.10000000E-08", "0.10000005E-08", 0, 1),  # 5 units = 5e-16 <= 1e-15
            ("0.10000000E-08", "0.10000010E-08", 0, 1),  # boundary: exactly abs_tol
            ("0.10000000E-08", "0.10000011E-08", 1, 0),  # 1.1e-15 > abs_tol
        ]
        for ref, ours, failed, by_rule in cases:
            with self.subTest(ours=ours):
                r = rec()
                compare_columns(r, "w", [ref], [ours], abs_tol_by_col={0: tol}, abs_tol_rule="becke")
                self.assertEqual((r.values_failed, r.passed_by_rule["becke"]), (failed, by_rule))
        r = rec()  # the abs_tol applies only to its column
        compare_columns(r, "w", ["0.10000000E-08"], ["0.10000005E-08"], abs_tol_by_col={1: tol}, abs_tol_rule="becke")
        self.assertEqual(r.values_failed, 1)

    def test_exact_columns(self):
        r = rec()
        compare_columns(r, "intpt", ["1 0.50"], ["2 0.50"], exact_cols=frozenset({0}))
        self.assertEqual((r.values_compared, r.values_failed), (2, 1))

    def test_details_mode_gives_same_counts(self):
        a = ["1.00 2.00 3.00", "4.00 5.00 6.00"]
        b = ["1.00 2.00 3.00", "4.00 5.01 6.00"]
        fast, full = rec(), CaseRecord("t", "case", keep_details=True)
        compare_columns(fast, "f", a, b)
        compare_columns(full, "f", a, b)
        self.assertEqual((fast.values_compared, fast.values_failed), (full.values_compared, full.values_failed))
        self.assertEqual(len(full.details), 6)


class Statistics(unittest.TestCase):
    def test_list_directed(self):
        rel = Decimal(str(TOL.get("list_directed", "rel")))  # 1e-10
        r = rec()
        compare_stat(r, "s", "sum", "1234.5678", "1234.5678000999", list_directed_rel=rel)
        self.assertEqual((r.values_failed, r.passed_by_rule["list_directed"]), (0, 0))
        compare_stat(r, "s", "sum", "123456789012.5", "123456789014.5", list_directed_rel=rel)  # 2 units, 1.6e-11 rel
        self.assertEqual((r.values_failed, r.passed_by_rule["list_directed"]), (0, 1))
        compare_stat(r, "s", "sum", "1.5", "1.7", list_directed_rel=rel)
        self.assertEqual(r.values_failed, 1)

    def test_without_list_directed(self):
        r = rec()
        compare_stat(r, "s", "min", "123456789012.5", "123456789014.5")
        self.assertEqual(r.values_failed, 1)

    def test_nonfinite_stat_fails(self):
        r = rec()
        compare_stat(r, "s", "min", "NaN", "NaN")
        self.assertEqual(r.values_failed, 1)


class Tokens(unittest.TestCase):
    def test_numbers_in_text(self):
        r = rec()
        compare_tokens(r, "screen", "Density: 0.12345E+01 a.u.\n", "Density:   0.12346E+01 a.u.\n")
        self.assertEqual((r.values_compared, r.values_failed), (1, 0))
        compare_tokens(r, "screen", "Density: 0.12345E+01 a.u.\n", "Density: 0.12347E+01 a.u.\n")
        self.assertEqual(r.values_failed, 1)

    def test_wording_must_match(self):
        r = rec()
        compare_tokens(r, "screen", "Density: 1.0\n", "Densty: 1.0\n")
        self.assertEqual(r.failures[0]["where"], "text line 1")

    def test_nan_both_sides(self):
        r = rec()
        compare_tokens(r, "screen", "x NaN\n", "x NaN\n")
        self.assertEqual(r.values_failed, 0)


class Cube(unittest.TestCase):
    HEAD = "t\nt\n    1    0.0    0.0    0.0\n    2    0.1    0.0    0.0\n    1    0.0    0.1    0.0\n" \
           "    1    0.0    0.0    0.1\n    1    1.0    0.0    0.0    0.0\n"

    def test_header_and_data(self):
        r = rec()
        compare_cube(r, "c", self.HEAD + " 0.10000E+01 0.20000E+01\n", self.HEAD + " 0.10000E+01 0.20001E+01\n")
        self.assertEqual((r.values_compared, r.values_failed), (3, 0))

    def test_header_differs(self):
        r = rec()
        compare_cube(r, "c", self.HEAD + " 1.0\n", self.HEAD.replace("0.1    0.0    0.0", "0.2    0.0    0.0", 1)
                     + " 1.0\n")
        self.assertEqual(r.values_failed, 1)


class Json(unittest.TestCase):
    def test_printed_strings_and_exact(self):
        r = rec()
        compare_json(r, "j", {"a": "1.25", "b": [1, 2], "c": "x"}, {"a": 1.2509, "b": [1, 2], "c": "x"})
        self.assertEqual((r.values_compared, r.values_failed), (4, 0))
        compare_json(r, "j", {"a": "1.25"}, {"a": 1.27})
        self.assertEqual(r.values_failed, 1)
        compare_json(r, "j", {"a": [1, 2]}, {"a": [1]})
        self.assertEqual(r.failures[-1]["where"], "$.a length")


class ReportOnlyAndSummary(unittest.TestCase):
    def test_report_only_is_counted_not_failed(self):
        r = rec()
        r.value("q", "", 1.0, 2.0, False, report_only="p1_t4_report_only")
        self.assertEqual((r.values_failed, r.values_reported), (0, 1))
        self.assertEqual(r.finish().outcome, "passed")

    def test_exit_codes(self):
        with tempfile.TemporaryDirectory() as d:
            s = Summary("t", Path(d), [])
            self.assertEqual(s.exit_code(), 3)  # no runnable case
            skipped = rec()
            skipped.skip("no reference")
            s.add(skipped)
            self.assertEqual(s.exit_code(), 3)
            s.add(rec())
            self.assertEqual(s.exit_code(), 0)
            bad = rec()
            bad.value("q", "", 1, 2, False)
            s.add(bad)
            self.assertEqual(s.exit_code(), 1)
            err = CaseRecord("t", "e")
            err.error("exit 1")
            s2 = Summary("t", Path(d), [])
            s2.add(err)
            self.assertEqual(s2.exit_code(), 1)


class Tolerance(unittest.TestCase):
    def test_constants_come_from_the_toml(self):
        sr = ScaleRules(TOL)
        self.assertEqual(sr.deriv_rel, TOL.get("derivative_components", "rel_to_scale"))
        self.assertEqual(sr.orbital_rel, TOL.get("orbital_values", "rel_to_scale"))
        self.assertEqual(sr.scale_funcs, set(TOL.get("p2_functions", "applies_to_funcs")))
        self.assertIn(14, sr.scale_funcs)
        point = TOL.section("point_report")
        self.assertEqual(point["eigenvector_orthogonality_abs"], 1e-8)
        self.assertEqual(point["eigenvector_reconstruction_floor"], 1e-12)
        p3 = TOL.section("p3_m1")
        self.assertEqual(p3["charge_closed_abs"], 1e-8)
        self.assertEqual(p3["charge_open_abs"], 1e-5)
        self.assertEqual(p3["bo_open_abs"], 1e-6)
        loba = TOL.section("report_only.loba_critical")
        self.assertEqual(loba["threshold_abs"], 1e-10)
        self.assertEqual(loba["tie_abs"], 1e-9)
        self.assertTrue(TOL.has("report_only.aembis_beta_sign"))

    def test_missing_key_is_an_error(self):
        with self.assertRaises(KeyError):
            TOL.get("becke_weight", "no_such_key")
        self.assertFalse(TOL.has("report_only.no_such_rule"))


class ManifestConfig(unittest.TestCase):
    def ctx(self, root):
        return Context(cli="openmtf", refroot=Path(root), out=Path(root) / "out", runner=None, tol=TOL, scale=None,
                       options=SimpleNamespace(cases=str(root), examples=""))

    def write(self, root, text):
        (Path(root) / "a").mkdir(exist_ok=True)
        (Path(root) / "a" / "case.toml").write_text(text)

    def test_valid(self):
        with tempfile.TemporaryDirectory() as d:
            self.write(d, 'schema_version = 1\nid = "x"\ncommand = ["info", "$INPUT"]\n'
                          'compare = [{ kind = "screen", rule = "exact" }]\ntags = ["nonperiodic", "fch"]\n')
            cases = Manifest().cases(self.ctx(d))
            self.assertEqual([c.id for c in cases], ["x"])
            self.assertEqual(cases[0].tags["periodic"], "nonperiodic")

    def test_errors(self):
        bad = [
            'schema_version = 2\nid = "x"\ncommand = ["info"]\ncompare = []\n',
            'schema_version = 1\ncommand = ["info"]\ncompare = []\n',
            'schema_version = 1\nid = "x"\ncommand = ["info"]\ncompare = [{ kind = "screen", rule = "loose" }]\n',
            'schema_version = 1\nid = "x"\ncommand = ["info"]\ncompare = [{ kind = "stdout" }]\n',
            'schema_version = 1\nid = "x"\ncommand = ["info"]\ncompare = []\nstatus = "maybe"\n',
            'schema_version = 1\nid = "x"\ncommand = ["info"]\ncompare = []\nreport_only = ["no_such_rule"]\n',
            # in tolerances.toml but without an implementation in the engine: never a silent pass
            'schema_version = 1\nid = "x"\ncommand = ["info"]\ncompare = []\nreport_only = ["loba_critical"]\n',
        ]
        for text in bad:
            with self.subTest(text=text), tempfile.TemporaryDirectory() as d:
                self.write(d, text)
                with self.assertRaises(ConfigError):
                    Manifest().cases(self.ctx(d))


if __name__ == "__main__":
    unittest.main()
