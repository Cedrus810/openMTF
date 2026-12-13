#!/usr/bin/env python3
"""Small, self-contained end-to-end checks for CI (no Multiwfn example files required)."""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if os.environ.get("OPENMTF_PYTHONPATH"):
    sys.path.insert(0, os.environ["OPENMTF_PYTHONPATH"])

import openmtf

ROOT = Path(__file__).resolve().parents[1]
WFN = Path(os.environ.get("OPENMTF_TEST_WFN", ROOT / "tests/data/minimal.wfn"))
CLI = os.environ.get("OPENMTF_CLI")


class CiSmokeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not WFN.is_file():
            raise unittest.SkipTest(f"missing smoke fixture: {WFN}")
        cls.wfn = openmtf.load(str(WFN))

    def test_registry_and_point_evaluation(self):
        specs = openmtf.command_specs()["commands"]
        self.assertGreaterEqual(len(specs), 35)
        self.assertTrue(all(spec["status"] == "stable" for spec in specs))
        for spec in specs:
            options = {option["name"] for option in spec["options"]}
            self.assertIn("--json", options)
            self.assertIn("--json-envelope", options)
            self.assertIn("--json-legacy", options)
        points = [[0.0, 0.0, 0.0], [0.2, -0.1, 0.3]]
        values = self.wfn.func(1, points)
        self.assertEqual(len(values), 2)
        self.assertTrue(all(value > 0.0 for value in values))
        result = openmtf.run("func", str(WFN), func=1, points=points)
        self.assertEqual(list(result["result"]["values"]), list(values))
        self.assertEqual(result["schema_version"], 1)

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI smoke checks")
    def test_json_modes_and_usage_error(self):
        args = [CLI, "func", str(WFN), "--func", "1", "--xyz", "0", "0", "0"]
        canonical = json.loads(subprocess.run(args + ["--json"], check=True, capture_output=True, text=True).stdout)
        alias = json.loads(subprocess.run(args + ["--json-envelope"], check=True, capture_output=True, text=True).stdout)
        legacy = json.loads(subprocess.run(args + ["--json-legacy"], check=True, capture_output=True, text=True).stdout)
        self.assertEqual(canonical, alias)
        self.assertEqual(canonical["schema_version"], 1)
        self.assertNotIn("schema_version", legacy)
        self.assertEqual(legacy["func"], 1)
        self.assertEqual(len(legacy["values"]), 1)

        conflict = subprocess.run(args + ["--json", "--json-legacy"], capture_output=True, text=True)
        self.assertEqual(conflict.returncode, 2)
        self.assertTrue(conflict.stderr.startswith("openmtf: error: "))
        self.assertEqual(json.loads(conflict.stdout)["status"], "error")

        usage = subprocess.run(args + ["--json", "--bogus"], capture_output=True, text=True)
        self.assertEqual(usage.returncode, 2)
        self.assertTrue(usage.stderr.startswith("openmtf: error: "))
        self.assertEqual(json.loads(usage.stdout)["status"], "error")

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI smoke checks")
    def test_cli_python_grid_roundtrip(self):
        points = [[0.0, 0.0, 0.0], [0.2, -0.1, 0.3]]
        proc = subprocess.run(
            [CLI, "func", str(WFN), "--func", "1", "--xyz", "0", "0", "0",
             "--xyz", "0.2", "-0.1", "0.3", "--json-envelope"],
            check=True, capture_output=True, text=True,
        )
        cli = json.loads(proc.stdout)
        python = openmtf.run("func", str(WFN), func=1, points=points)
        self.assertEqual(cli, python)
        self.assertEqual(cli["report"], openmtf.render_text(python))

        spec = {"origin": [0.0, 0.0, 0.0], "spacing": 0.7, "n": [2, 2, 2]}
        with tempfile.TemporaryDirectory() as td:
            cube = Path(td) / "rho.cub"
            subprocess.run(
                [CLI, "grid", str(WFN), "--func", "1", "--origin", "0,0,0",
                 "--spacing", "0.7", "--n", "2,2,2", "--cube", str(cube)],
                check=True, capture_output=True, text=True,
            )
            loaded = openmtf.read_cube(str(cube))
            expected = self.wfn.grid(1, spec)
            self.assertEqual(loaded["values"].shape, (2, 2, 2))
            for got, want in zip(loaded["values"].flat, expected["values"].flat):
                self.assertAlmostEqual(float(got), float(want), delta=6e-6)


if __name__ == "__main__":
    unittest.main()
