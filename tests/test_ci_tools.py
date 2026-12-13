#!/usr/bin/env python3
"""Focused tests for the platform-independent CI driver and format checker."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


run_checks = load_module("openmtf_run_checks", ROOT / "tools/ci/run_checks.py")
format_check = load_module("openmtf_format_check", ROOT / "tools/format/check.py")


class CiToolsTests(unittest.TestCase):
    def test_driver_report_default_follows_build_directory(self):
        args = run_checks.parser().parse_args(["--build-dir", "some-build"])
        self.assertIsNone(args.out)

    def test_basic_format_checks(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            bad = root / "bad.md"
            bad.write_text("# title\n```python\nprint(1)\n")
            errors = format_check.basic_check(bad, root)
            self.assertTrue(any("unbalanced Markdown" in error for error in errors))

            conflict = root / "conflict.py"
            conflict.write_text("<<<<<<< ours\nx = 1\n=======\nx = 2\n>>>>>>> theirs\n")
            errors = format_check.basic_check(conflict, root)
            self.assertEqual(sum("conflict marker" in error for error in errors), 3)

            invalid = root / "invalid.json"
            invalid.write_text("{not json}\n")
            self.assertTrue(any("invalid JSON" in error for error in format_check.basic_check(invalid, root)))

    def test_clean_text_passes(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            good = root / "good.py"
            good.write_text("value = 1\n")
            self.assertEqual(format_check.basic_check(good, root), [])


if __name__ == "__main__":
    unittest.main()
