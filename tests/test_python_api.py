#!/usr/bin/env python3
"""P2-M5 Python API and CLI end-to-end tests.

Run with:
  OPENMTF_PYTHONPATH=<build>/python OPENMTF_CLI=<build>/apps/openmtf/openmtf \
  OPENMTF_TEST_WFN=... OPENMTF_TEST_FCH=... python3 -I tests/test_python_api.py
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

if os.environ.get("OPENMTF_PYTHONPATH"):
    sys.path.insert(0, os.environ["OPENMTF_PYTHONPATH"])

import numpy as np
import openmtf

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
WFN = Path(os.environ.get("OPENMTF_TEST_WFN", EXAMPLES / "acetic_acid.wfn"))
FCH = Path(os.environ.get("OPENMTF_TEST_FCH", EXAMPLES / "benzene.fch"))
CLI = os.environ.get("OPENMTF_CLI")


class PythonApiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not WFN.exists() or not FCH.exists():
            raise unittest.SkipTest("set OPENMTF_TEST_WFN and OPENMTF_TEST_FCH to existing examples")
        cls.wfn = openmtf.load(str(WFN))
        cls.fch = openmtf.load(str(FCH))

    def test_func_matches_density_and_point_report(self):
        pts = np.array([[0.0, 0.0, 0.0], [0.4, -0.2, 0.3], [3.0, 2.0, 1.0]])
        for w in (self.wfn, self.fch):
            values = w.func(1, pts)
            np.testing.assert_allclose(values, w.density(pts, deriv=0)["rho"], rtol=0, atol=0)
            report = w.point_report(pts[0], as_text=True)
            np.testing.assert_allclose(report["rho"], values[0], rtol=1e-14, atol=0)
            self.assertIn("Density of all electrons:", report["text"])

    def test_line_and_plane_match_point_evaluation(self):
        for w in (self.wfn, self.fch):
            line = w.line(1, atoms=[1, 2], npts=4)
            np.testing.assert_allclose(line["values"], w.func(1, line["points"]), rtol=0, atol=0)
            self.assertEqual(line["values"].shape, (4,))
            plane = w.plane(1, atoms=[1, 2, 3], n=[2, 3])
            np.testing.assert_allclose(plane["values"], w.func(1, plane["points"]), rtol=0, atol=0)
            self.assertEqual(plane["values"].shape, (6,))

    def test_grid_cube_roundtrip_for_wfn_and_fch(self):
        spec = {"origin": [0.0, 0.0, 0.0], "spacing": 0.7, "n": [2, 3, 2]}
        with tempfile.TemporaryDirectory() as td:
            for w in (self.wfn, self.fch):
                cube = Path(td) / f"{w.format}.cub"
                grid = w.grid(1, spec, cube=str(cube))
                self.assertEqual(grid["values"].shape, (2, 3, 2))
                loaded = openmtf.read_cube(str(cube))
                self.assertEqual(loaded["values"].shape, (2, 3, 2))
                self.assertEqual(len(loaded["atoms"]), w.natoms)
                np.testing.assert_allclose(loaded["values"], grid["values"], rtol=6e-6, atol=1e-12)

    def test_becke_grid_and_integrate(self):
        for w in (self.wfn, self.fch):
            grid = openmtf.becke_grid(w, radpot=2, sphpot=6, radcut=0)
            self.assertEqual(grid["points"].shape, (w.natoms * 2 * 6, 3))
            self.assertEqual(len(grid["atom1"]), w.natoms * 2 * 6)
            values = w.func(1, grid["points"])
            total = 0.0
            for v, wb, wg in zip(values, grid["w_becke"], grid["w_grid"]):
                total = total + v * wb * wg
            result = w.integrate(1, radpot=2, sphpot=6, radcut=0)
            self.assertEqual(result["total"], total)
            self.assertEqual(result["accumulated"][-1], total)
            self.assertEqual(len(result["per_atom"]), w.natoms)

    def test_units_and_parameter_validation(self):
        bohr = self.wfn.line(1, points=[[0, 0, 0], [1, 0, 0]], npts=3)
        angstrom = self.wfn.line(1, points=[[0, 0, 0], [0.529177210903, 0, 0]], npts=3, unit="angstrom")
        np.testing.assert_allclose(bohr["points"], angstrom["points"], rtol=0, atol=1e-15)
        p1 = self.wfn.plane(1, axis="xy", at=1.0, unit="bohr", n=[2, 2])
        p2 = self.wfn.plane(1, axis="xy", at=0.529177210903, unit="angstrom", n=[2, 2])
        np.testing.assert_allclose(p1["points"], p2["points"], rtol=0, atol=1e-15)
        with self.assertRaises(ValueError):
            self.wfn.func(1, [[0, 0, 0]], orbital=0)
        with self.assertRaises(ValueError):
            self.wfn.func(1, [[0, 0, 0]], unknown_option=1)
        with self.assertRaises(ValueError):
            self.wfn.grid(1, {"origin": [0, 0, 0], "spacing": 1.0})

    def test_p3_grid_charge_api(self):
        expected = {
            1: -0.04352306,
            2: -0.06084058,
            10: -0.21199620,
            11: -0.126483,
            16: -0.097209,
            20: -0.12248600,
        }
        for method, ref in expected.items():
            got = self.fch.charges(method)
            # menu 10 = Becke with atomic dipole correction: -0.21199620 is the uncorrected Becke charge
            key = "uncorrected_charge" if method == 10 else "charge"
            self.assertAlmostEqual(float(got[key][0]), ref, places=6)
        becke = self.fch.charges(10)
        self.assertAlmostEqual(float(becke["normalized_charge"][0]), -0.04127382, places=8)
        self.assertTrue(becke["chg_file"].startswith("C "))
        comp = self.fch.orbcomp(8, [21])
        self.assertAlmostEqual(float(sum(comp[0]["atom_total"])), 100.0, places=6)
        # fragment values = the original's printed lines (final charges; acetic_acid.wfn, VDD, fragment {1})
        vdd = self.wfn.charges(2, fragment=[1])
        self.assertAlmostEqual(vdd["fragment_charge"], -0.21322504, places=8)
        self.assertAlmostEqual(vdd["fragment_population"], 8.21322504, places=8)
        self.assertIn(" Fragment population:    8.21322504", vdd["report"])

    def test_p3_nbo_api(self):
        naomo = openmtf.read_nbo_output(str(EXAMPLES / "H2O_NAOMO.out"))
        self.assertEqual((naomo.natoms, naomo.nnao, naomo.nmo), (3, 19, 19))
        # 1-based orbital index; the original does not normalize (NAOMO coefficient^2 x 100). References are summed
        # per atom from the raw four-decimal coefficients of H2O_NAOMO.out.
        first = naomo.orbital_composition(1)
        self.assertEqual(first["orbital"], 1)
        np.testing.assert_allclose(first["atom_percent"], [99.879833, 0.060320, 0.060320], rtol=0, atol=1e-9)
        self.assertAlmostEqual(float(sum(first["atom_percent"])), 100.000473, places=9)
        last = naomo.orbital_composition(19)
        self.assertEqual(last["orbital"], 19)
        np.testing.assert_allclose(last["atom_percent"], [99.911901, 0.043061, 0.043061], rtol=0, atol=1e-9)
        for bad in (0, 20):
            with self.assertRaises(ValueError):
                naomo.orbital_composition(bad)
        dmnao = openmtf.read_nbo_output(str(EXAMPLES / "H2CO_DMNAO.out"))
        self.assertAlmostEqual(dmnao.multicenter_bond_order([1, 2])["total"], 0.92927302, places=8)
        self.assertAlmostEqual(dmnao.decompose_wiberg(1, 2)["total"], 0.92927302, places=8)

    def test_p3_matrix_analysis_api(self):
        charges = self.fch.charges(5)
        self.assertAlmostEqual(float(np.sum(charges["population"])), 42.0, places=7)
        self.assertAlmostEqual(float(charges["charge"][0]), -0.1286354359860873, places=12)
        lowdin = self.fch.charges(6)
        self.assertAlmostEqual(float(lowdin["charge"][0]), -0.15238188933123986, places=12)
        mayer = self.fch.bond_order(1)
        self.assertAlmostEqual(float(mayer["total"][0, 1]), 1.4526810551094183, places=12)
        wiberg = self.fch.bond_order(3)
        self.assertAlmostEqual(float(wiberg["total"][0, 1]), 1.504991725043225, places=12)
        mcbo = self.fch.multicenter_bond_order([1, 2, 3, 4, 5, 6])
        self.assertAlmostEqual(mcbo["mixed"], 0.08628042417684463, places=12)
        av = self.fch.av1245([1, 2, 3, 4, 5, 6])
        self.assertAlmostEqual(av["av1245"], 0.016544733658066826, places=12)
        comp = self.fch.orbcomp(1, [21])
        self.assertAlmostEqual(float(np.sum(comp[0]["atom_total"])), 100.0, places=6)
        with self.assertRaises(ValueError):
            self.wfn.charges(5)

    def test_p4_gridproc_api(self):
        values = np.arange(60, dtype=float).reshape(3, 4, 5) / 7.0 - 3.0
        cube = {"origin": [0.1, -0.2, 0.3], "axes": np.diag([0.5, 0.4, 0.3]), "values": values,
                "atoms": [{"Z": 6, "charge": 6.0, "xyz_bohr": [0.5, 0.5, 0.5]}]}
        exported = openmtf.gridproc(cube, 0)
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "a.cub"
            path.write_text(exported["file"])
            back = openmtf.read_cube(str(path))
            self.assertEqual(back["values"].shape, (3, 4, 5))
            np.testing.assert_allclose(back["values"], values, rtol=1e-5)
            doubled = openmtf.gridproc(back, 11, calc=5, value=2.0)["cube"]
            np.testing.assert_array_equal(doubled["values"], back["values"] * 2.0)
            dup = openmtf.gridproc(back, 20, duplicate=[2, 1, 1], duplicate_atoms=True)["cube"]
            self.assertEqual(dup["values"].shape, (6, 4, 5))
            np.testing.assert_array_equal(dup["values"][3:], back["values"])
            self.assertEqual(len(dup["atoms"]), 2)
            self.assertAlmostEqual(float(dup["atoms"][1]["xyz_bohr"][0]), 0.5 + 3 * 0.5, places=12)
            stats = openmtf.gridproc(back, 17)
            self.assertIn(" Differential element:   0.0600000000 Bohr^3", stats["report"])
            if CLI:  # same operation through the CLI: identical output.txt
                py_txt = openmtf.gridproc(back, 10, range=(-1.0, 1.0))["file"]
                subprocess.run([CLI, "gridproc", str(path), "--option", "10", "--range", "-1.0,1.0"], cwd=td,
                               check=True, capture_output=True, text=True)
                self.assertEqual((Path(td) / "output.txt").read_text(), py_txt)

    def test_p4_weak_api(self):
        r = self.fch.weak(1, grid_quality=1, nthreads=4)
        self.assertEqual(r["f2name"], "RDG")
        self.assertEqual(r["f1"].shape, tuple(r["grid"]["n"]))
        if CLI:  # CLI func2.cub of the same calculation carries the same RDG values (cube precision)
            with tempfile.TemporaryDirectory() as td:
                subprocess.run([CLI, "weak", str(FCH), "--option", "1", "--grid-quality", "1", "--cubes", "--nthreads", "4"],
                               cwd=td, check=True, capture_output=True, text=True)
                cube = openmtf.read_cube(str(Path(td) / "func2.cub"))
                np.testing.assert_allclose(cube["values"], r["f2"], rtol=6e-6, atol=0)
        igm = self.fch.igm(2, [[1, 2, 3, 4, 5, 6], [7, 8, 9, 10, 11, 12]], grid_quality=1, pairs=(1, 2), nthreads=4)
        self.assertAlmostEqual(igm["dg_intra_int"], igm["dg_int"] - igm["dg_inter_int"], places=12)
        self.assertEqual(igm["pair_dg"].shape, (6, 6))
        self.assertIn("Atomic delta-g indices of fragment  1", igm["atmdg_txt"])

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI parity tests")
    def test_cli_matches_python(self):
        pts = np.array([[0.1, 0.2, 0.3], [1.0, -0.5, 0.2]])
        for w, path in ((self.wfn, WFN), (self.fch, FCH)):
            p = subprocess.run([CLI, "func", str(path), "--func", "1", "--xyz", "0.1", "0.2", "0.3", "--json"],
                               check=True, capture_output=True, text=True)
            self.assertEqual(json.loads(p.stdout)["values"][0], w.func(1, pts[:1])[0])
            with tempfile.TemporaryDirectory() as td:
                cube = Path(td) / "cli.cub"
                subprocess.run([CLI, "grid", str(path), "--func", "1", "--origin", "0,0,0", "--spacing", "0.7",
                                "--n", "2,2,2", "--cube", str(cube)], check=True, capture_output=True, text=True)
                loaded = openmtf.read_cube(str(cube))
                expected = w.grid(1, {"origin": [0, 0, 0], "spacing": 0.7, "n": [2, 2, 2]})
                np.testing.assert_allclose(loaded["values"], expected["values"], rtol=6e-6, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
