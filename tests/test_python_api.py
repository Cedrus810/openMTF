#!/usr/bin/env python3
"""P2-M5 Python API and CLI end-to-end tests.

Run with:
  OPENMTF_PYTHONPATH=<build>/python OPENMTF_CLI=<build>/apps/openmtf/openmtf \
  OPENMTF_TEST_WFN=... OPENMTF_TEST_FCH=... python3 -I tests/test_python_api.py
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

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

    def test_user_defined_functions(self):
        pts = np.array([[0.4, -0.2, 0.3], [1.0, 0.5, 1.0]])
        w = self.fch
        np.testing.assert_allclose(w.func(100, pts, user=11), -w.func(6, pts), rtol=1e-12)
        ked = w.func(100, pts, user=1200, user_par={"ked": 2})
        np.testing.assert_array_equal(ked, w.func(100, pts, user=1200, user_par=["ked=2"]))
        np.testing.assert_allclose(ked, w.func(7, pts), rtol=1e-10)
        r = openmtf.run("func", str(FCH), func=100, user=1200, user_par=["ked=2"], points=pts.tolist())
        np.testing.assert_array_equal(r["result"]["values"], ked)
        report = w.point_report(pts[0], func=100, user=50)
        rho = w.func(1, pts[:1])[0]
        np.testing.assert_allclose(report["selected"]["value"] if "selected" in report else report["user_function"], -rho * np.log(rho), rtol=1e-10)
        with self.assertRaises(ValueError):
            w.func(100, pts)
        with self.assertRaises(ValueError):
            w.func(100, pts, user=1200, user_par=["ked"])
        text, files = openmtf.other.energy_information(self.wfn, 2, -2, grid="4:4,4,4")
        self.assertIn("ITA.cub", files)
        self.assertIn("ITA.cub", text)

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

    def test_p5_excitation_api(self):
        path = EXAMPLES / "excit/4-nitroaniline.out"
        data = openmtf.read_excitations(str(path))
        self.assertEqual(data["program"], "gaussian")
        self.assertEqual(len(data["states"]), 3)
        self.assertAlmostEqual(data["states"][0]["energy_ev"], 4.0557, places=12)
        self.assertEqual(data["states"][0]["transitions"][0]["left"], 11)
        self.assertEqual(data["states"][0]["transitions"][0]["right"], 38)
        result = openmtf.run("excitation", str(path), details=True)
        self.assertEqual(result["status"], "ok")
        self.assertEqual(result["result"]["nstates"], 3)
        self.assertGreater(len(result["result"]["states"][0]["transitions"]), 800)

    def test_p5_excitation_analysis_api(self):
        base = EXAMPLES / "excit/NTO"
        w = openmtf.load(str(base / "uracil.fch"))
        result = openmtf.analyze_excitation(w, str(base / "uracil.out"), 1, 1, True)
        self.assertEqual(result["tdm_alpha"].shape, (128, 128))
        self.assertAlmostEqual(result["nto_pairs_alpha"][0], 0.997984, places=6)
        self.assertAlmostEqual(sum(result["nto_pairs_alpha"][:10]), 1.000888, places=6)
        envelope = openmtf.run("excitation", str(base / "uracil.out"), wfn=str(base / "uracil.fch"),
                               state=1, tdm=True, nto=True)
        self.assertEqual(envelope["status"], "ok")
        self.assertEqual(envelope["result"]["analysis"]["state"], 1)
        self.assertEqual([a["name"] for a in envelope["artifacts"]], ["tdmat.txt", "NTO.mwfn"])

    def test_p5_excitation_metrics_api(self):
        base = EXAMPLES / "excit"
        w = openmtf.load(str(base / "4-nitroaniline.fch"))
        fragments = [list(range(1, 10)), list(range(10, 17))]
        result = openmtf.analyze_excitation(
            w, str(base / "4-nitroaniline.out"), 1, 1, False,
            True, True, True, True, fragments,
        )
        self.assertAlmostEqual(result["delta_r"]["value_bohr"], 2.739249, places=6)
        self.assertAlmostEqual(result["dipole"]["total"][2], 0.00001690696, places=10)
        self.assertAlmostEqual(result["ifct"]["intrinsic_ct"], 0.20466, places=5)
        self.assertEqual(len(result["cts"]["states"]), 3)
        envelope = openmtf.run(
            "excitation", str(base / "4-nitroaniline.out"),
            wfn=str(base / "4-nitroaniline.fch"), state=1,
            delta_r=True, dipole_decomp=True, ifct=True, cts=True,
            frag=["1-9", "10-16"],
        )
        self.assertEqual(envelope["status"], "ok")
        self.assertAlmostEqual(envelope["result"]["analysis"]["delta_r"]["value_angstrom"], 1.449548, places=6)
        self.assertIn("CT_multiple/CT_multiple.txt", [a["name"] for a in envelope["artifacts"]])

    def test_p5_excitation_reports_api(self):
        base = EXAMPLES / "excit"
        w = openmtf.load(str(base / "4-nitroaniline.fch"))
        result = openmtf.analyze_excitation(
            w, str(base / "4-nitroaniline.out"), with_nto=False,
            with_transcharge=True, with_major_transitions=True, with_lambda=True,
            with_ghost_hunter=True, ghost_nthreads=4,
        )
        self.assertAlmostEqual(result["transcharge"]["alpha"][0], 0.00024955837, places=10)
        self.assertAlmostEqual(float(sum(result["transcharge"]["alpha"])), 0.0, places=10)
        self.assertEqual(result["major_transitions"]["states"][0][0]["left"], 34)
        self.assertEqual(result["major_transitions"]["states"][0][0]["right"], 37)
        self.assertIn("H-2 -> L 95.8%", result["major_transitions"]["file_text"])
        self.assertAlmostEqual(result["lambda"]["value"], 0.452244, places=6)
        self.assertEqual(len(result["lambda"]["contributions"]), 494)
        self.assertAlmostEqual(result["ghost_hunter"]["ghost_index_ev"], -11.239, places=3)
        self.assertAlmostEqual(result["ghost_hunter"]["distance_angstrom"], 0.819, places=3)
        envelope = openmtf.run(
            "excitation", str(base / "4-nitroaniline.out"),
            wfn=str(base / "4-nitroaniline.fch"), state=1,
            transcharge=True, major_transitions=True, lambda_index=True,
            ghost_hunter=True, ghost_nthreads=4, ghost_cubes=True,
        )
        self.assertEqual(envelope["status"], "ok")
        self.assertEqual([a["name"] for a in envelope["artifacts"]],
                         ["atmtrchg.chg", "4-nitroaniline_exc.txt", "lambda.txt", "ghost_hunter.txt",
                          "electron.cub", "hole.cub", "transdens.cub"])

    def test_p5_hole_electron_api(self):
        base = EXAMPLES / "excit"
        envelope = openmtf.run(
            "excitation", str(base / "4-nitroaniline.out"), wfn=str(base / "4-nitroaniline.fch"),
            hole_electron=True, he_cubes="sr,magdip-norm", he_coulomb=True, ghost_nthreads=4,
            he_mo=True, he_basis=True, he_atoms="mulliken", frag=["1-9", "10-16"],
        )
        self.assertEqual(envelope["status"], "ok")
        analysis = envelope["result"]["analysis"]
        self.assertAlmostEqual(analysis["hole_electron"]["coulomb_hartree"], 0.306977, places=6)
        self.assertAlmostEqual(analysis["hole_electron"]["transition_magnetic_dipole"][1], -0.593374, places=6)
        self.assertAlmostEqual(analysis["he_mo"]["electron"][36], 0.95760, places=5)
        self.assertAlmostEqual(sum(analysis["he_basis"]["hole"]), 1.0, places=10)
        self.assertAlmostEqual(analysis["he_atoms"]["fragments"][0][1], 0.1897, places=4)
        self.assertEqual([a["name"] for a in envelope["artifacts"]],
                         ["hole_electron.txt", "Sr.cub", "magtrdipdens_norm.cub", "he_atm.txt", "he_atmnoh.txt",
                          "he_frag.txt"])
        with self.assertRaises(ValueError):
            openmtf.run("excitation", str(base / "4-nitroaniline.out"), wfn=str(base / "4-nitroaniline.fch"),
                        hole_electron=True, he_cubes="density")

    def test_p5_transition_matrix_and_ct_api(self):
        base = EXAMPLES / "excit"
        source, wfn = str(base / "4-nitroaniline.out"), str(base / "4-nitroaniline.fch")
        envelope = openmtf.run("excitation", source, wfn=wfn, set_coeff=["34->37=0"], export_state="state.txt",
                               transition_matrix=4, frag=["1-9", "10-16"])
        self.assertEqual(envelope["status"], "ok")
        self.assertEqual([a["name"] for a in envelope["artifacts"]], ["state.txt", "tmat.txt"])
        matrix = envelope["result"]["analysis"]["transition_matrix"]
        self.assertEqual((len(matrix["atoms"]), len(matrix["map"])), (16, 2))
        with tempfile.TemporaryDirectory() as td:
            openmtf.write_artifacts(envelope, td)
            state = openmtf.read_excitations(str(Path(td) / "state.txt"))["states"][0]
            self.assertEqual([t["coefficient"] for t in state["transitions"]
                              if (t["left"], t["right"], t["direction"]) == (34, 37, "forward")], [0.0])
            cubes = openmtf.run("excitation", source, wfn=wfn, hole_electron=True, he_cubes="cdd", ghost_nthreads=4)
            openmtf.write_artifacts(cubes, td)
            ct = openmtf.run("excitation", str(Path(td) / "CDD.cub"), ct=True)
        self.assertEqual(ct["status"], "ok")
        self.assertAlmostEqual(ct["result"]["analysis"]["ct"]["overlap"], 0.594997, places=6)

    def test_p5_density_polarization_api(self):
        base = EXAMPLES / "excit"
        w = openmtf.load(str(base / "4-nitroaniline.fch"))
        result = openmtf.analyze_excitation(
            w, str(base / "4-nitroaniline.out"), with_nto=False,
            with_density_polarization=True,
            point_charges=[[0.0, 0.0, 0.0, 0.1]],
            polar_spacing=0.4, polar_nthreads=4, polar_cubes=True,
        )
        polar = result["density_polarization"]
        self.assertAlmostEqual(polar["states"][0]["c_k"], -0.00012029227197924859, places=12)
        self.assertAlmostEqual(polar["total_e2_ev"], -4.626612117897826e-06, places=12)
        self.assertEqual(polar["sorted_states"], [1, 0, 2])
        self.assertEqual(polar["external_potential"].shape, (101184,))
        self.assertEqual(set(polar["cubes"]), {"denspolar.cub", "transdens.cub", "extpot.cub"})
        with self.assertRaises(ValueError):
            openmtf.analyze_excitation(w, str(base / "4-nitroaniline.out"), with_nto=False,
                                       with_density_polarization=True)
        envelope = openmtf.run(
            "excitation", str(base / "4-nitroaniline.out"),
            wfn=str(base / "4-nitroaniline.fch"),
            density_polarization=True, charge=["0,0,0,0.1"],
            polar_spacing=0.4, polar_nthreads=4, polar_cubes=True,
        )
        self.assertEqual(envelope["status"], "ok")
        self.assertAlmostEqual(envelope["result"]["analysis"]["density_polarization"]["states"][0]["c_k"],
                               -0.00012029227197924859, places=12)
        self.assertEqual([a["name"] for a in envelope["artifacts"]],
                         ["density_polarization.txt", "denspolar.cub", "extpot.cub", "transdens.cub"])

    def test_p5_rohf_excitation_api(self):
        data = ROOT / "tests/data"
        w = openmtf.load(str(data / "rohf_o2.mwfn"))
        result = openmtf.analyze_excitation(
            w, str(data / "rohf_o2_excited.txt"), with_nto=True,
            with_delta_r=True, with_dipole=True, with_major_transitions=True,
            with_lambda=True, with_ghost_hunter=True, ghost_nthreads=2,
        )
        self.assertEqual(result["tdm_alpha"].shape, (30, 30))
        self.assertEqual(result["tdm_beta"].shape, (30, 30))
        self.assertAlmostEqual(float(sum(result["nto_pairs_alpha"])), 0.64, places=12)
        self.assertAlmostEqual(float(sum(result["nto_pairs_beta"])), 0.36, places=12)
        self.assertEqual(len(result["delta_r"]["contributions"]), 2)
        self.assertEqual(result["delta_r"]["contributions"][0]["left_spin"], 1)
        self.assertEqual(result["delta_r"]["contributions"][1]["right_spin"], 2)
        self.assertIn("Ha-1 -> La 64.0%", result["major_transitions"]["file_text"])
        self.assertTrue(np.isfinite(result["lambda"]["value"]))
        self.assertAlmostEqual(result["ghost_hunter"]["hole_integral"], 1.0, places=3)

        envelope = openmtf.run(
            "excitation", str(data / "rohf_o2_excited.txt"), wfn=str(data / "rohf_o2.mwfn"),
            tdm=True, nto=True, delta_r=True, dipole_decomp=True,
            major_transitions=True, lambda_index=True, ghost_hunter=True,
            ghost_nthreads=2, state_dipoles=True, natural_orbitals=True,
        )
        self.assertEqual(envelope["status"], "ok")
        analysis = envelope["result"]["analysis"]
        self.assertEqual(len(analysis["tdm_alpha"]), 30)
        self.assertEqual(len(analysis["tdm_alpha"][0]), 30)
        self.assertEqual(len(analysis["tdm_beta"]), 30)
        self.assertEqual(len(analysis["tdm_beta"][0]), 30)
        self.assertEqual(len(analysis["natural_occupations"]), 60)
        self.assertAlmostEqual(float(sum(analysis["natural_occupations"][:30])), 9.0, places=8)
        self.assertAlmostEqual(float(sum(analysis["natural_occupations"][30:])), 7.0, places=8)
        self.assertIn("NTO.mwfn", [a["name"] for a in envelope["artifacts"]])
        self.assertIn("NO_0001.mwfn", [a["name"] for a in envelope["artifacts"]])

    def test_p5_spinflip_excitation_api(self):
        data = ROOT / "tests/data"
        wfn = str(EXAMPLES / "O2.fch")
        w = openmtf.load(wfn)
        result = openmtf.analyze_excitation(
            w, str(data / "spinflip_o2_excited.txt"), with_tdm=False, with_nto=False,
            with_delta_r=True, with_dipole=True, with_major_transitions=True,
            with_lambda=True, with_ghost_hunter=True, ghost_nthreads=2,
            with_density_polarization=True, point_charges=[[0.0, 0.0, 0.0, 0.1]],
            polar_spacing=0.5, polar_nthreads=2,
        )
        self.assertNotIn("tdm_alpha", result)
        self.assertEqual(result["dipole"]["norm"], 0.0)
        self.assertEqual(result["delta_r"]["contributions"][0]["left_spin"], 1)
        self.assertEqual(result["delta_r"]["contributions"][0]["right_spin"], 2)
        self.assertIn("Ha-1 -> Lb+2 100.0%", result["major_transitions"]["file_text"])
        self.assertEqual(result["ghost_hunter"]["transition_integral"], 0.0)
        self.assertEqual(result["density_polarization"]["states"][0]["c_k"], 0.0)
        self.assertTrue(np.all(result["density_polarization"]["selected_transition_density"] == 0.0))
        with self.assertRaises(ValueError):
            openmtf.analyze_excitation(w, str(data / "spinflip_o2_excited.txt"), with_tdm=True)

        envelope = openmtf.run(
            "excitation", str(data / "spinflip_o2_excited.txt"), wfn=wfn,
            delta_r=True, dipole_decomp=True, transcharge=True,
            major_transitions=True, lambda_index=True, ghost_hunter=True,
            ghost_nthreads=2, hole_electron=True, he_mo=True,
            state_dipoles=True, natural_orbitals=True, density_polarization=True,
            charge=["0,0,0,0.1"], polar_spacing=0.5, polar_nthreads=2,
        )
        self.assertEqual(envelope["status"], "ok")
        analysis = envelope["result"]["analysis"]
        self.assertEqual(analysis["dipole"]["norm"], 0.0)
        self.assertEqual(analysis["hole_electron"]["transition_integral"], 0.0)
        self.assertEqual(analysis["density_polarization"]["states"][0]["c_k"], 0.0)
        self.assertAlmostEqual(float(sum(analysis["state_dipoles"]["moment"][0][0])), 0.0, places=12)
        self.assertAlmostEqual(float(sum(analysis["natural_occupations"][:30])), 8.0, places=8)
        self.assertAlmostEqual(float(sum(analysis["natural_occupations"][30:])), 8.0, places=8)
        with self.assertRaises(ValueError):
            openmtf.run("excitation", str(data / "spinflip_o2_excited.txt"), wfn=wfn, tdm=True)

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI parity tests")
    def test_p5_rohf_spinflip_artifacts_match_cli(self):
        data = ROOT / "tests/data"
        cases = [
            (data / "rohf_o2_excited.txt", data / "rohf_o2.mwfn",
             dict(tdm=True, nto=True, delta_r=True, major_transitions=True, natural_orbitals=True)),
            (data / "spinflip_o2_excited.txt", EXAMPLES / "O2.fch",
             dict(delta_r=True, dipole_decomp=True, major_transitions=True, ghost_hunter=True,
                  ghost_nthreads=2, natural_orbitals=True)),
        ]
        for source, wfn, kwargs in cases:
            with self.subTest(source=source.name, wfn=wfn.name):
                r = openmtf.run("excitation", str(source), wfn=str(wfn), **kwargs)
                with tempfile.TemporaryDirectory() as td:
                    args = [CLI, "excitation", str(source), "--wfn", str(wfn)]
                    for key, value in kwargs.items():
                        if isinstance(value, bool):
                            if value:
                                args.append("--" + key.replace("_", "-"))
                        else:
                            args += ["--" + key.replace("_", "-"), str(value)]
                    p = subprocess.run(args + ["--json-envelope"], cwd=td, check=True,
                                       capture_output=True, text=True)
                    cli = json.loads(p.stdout)
                    self.assertEqual(cli["result"], r["result"])
                    self.assertEqual(cli["report"], r["report"])
                    for artifact in r["artifacts"]:
                        self.assertEqual((Path(td) / artifact["name"]).read_text(), artifact["content"])

        bad = subprocess.run(
            [CLI, "excitation", str(data / "spinflip_o2_excited.txt"), "--wfn", str(EXAMPLES / "O2.fch"),
             "--tdm", "--json-envelope"], capture_output=True, text=True,
        )
        self.assertEqual(bad.returncode, 1)
        error = json.loads(bad.stdout)
        self.assertEqual(error["status"], "error")
        self.assertIn("spin-flip transition density matrices are not defined", error["diagnostics"][0]["message"])

    def test_p5_spectrum_api(self):
        base = EXAMPLES / "spectra"
        data = openmtf.read_spectrum(str(base / "NH3BF3_freq.out"), "ir")
        self.assertEqual(data["program"], "gaussian")
        self.assertEqual(len(data["lines"]), 18)
        self.assertAlmostEqual(data["lines"][0]["position"], 131.4514, places=10)
        result = openmtf.analyze_spectrum(
            str(base / "NH3BF3_freq.out"), "ir", points=1001, xlow=0, xhigh=4000,
        )
        self.assertAlmostEqual(float(result["y"][0]), 0.192105107, places=9)
        self.assertAlmostEqual(float(result["y"][500]), 0.365824312, places=9)
        self.assertAlmostEqual(float(result["y"][-1]), 0.0816838632, places=9)
        self.assertIn("E", result["curve_text"])
        with self.assertRaises(ValueError):
            openmtf.analyze_spectrum(str(base / "NH3BF3_freq.out"), "ir", xlow=0)
        envelope = openmtf.run(
            "spectrum", str(EXAMPLES / "excit/4-nitroaniline.out"),
            type="uv-vis", unit="ev", points=1001, xlow=2, xhigh=8,
        )
        self.assertEqual(envelope["status"], "ok")
        self.assertEqual(envelope["result"]["nlines"], 3)
        self.assertAlmostEqual(envelope["result"]["y"][500], 520.630923, places=6)
        self.assertEqual([a["name"] for a in envelope["artifacts"]],
                         ["spectrum_curve.txt", "spectrum_line.txt", "transinfo.txt"])

    def test_p5_spectrum_nmr_directional_mix_contributions(self):
        nmr = EXAMPLES / "spectra/NMR/Acetaldehyde.out"
        data = openmtf.read_spectrum(str(nmr), "nmr")
        self.assertEqual(data["program"], "gaussian")
        self.assertEqual(len(data["lines"]), 7)
        self.assertEqual(data["lines"][0]["label"], "C")
        self.assertAlmostEqual(data["lines"][0]["position"], 157.2138, places=10)
        shifted = openmtf.analyze_spectrum(
            str(nmr), "nmr", element="C", shift_mode="reference", reference=186.8707,
            points=11, xlow=150, xhigh=210,
        )
        self.assertEqual(shifted["options"]["unit"], "ppm")
        self.assertAlmostEqual(shifted["lines"][0]["position"], 29.6569, places=10)

        uv = EXAMPLES / "excit/4-nitroaniline.out"
        directional = openmtf.analyze_spectrum(
            str(uv), "uv-vis", uv_direction=2, unit="ev", points=11, xlow=2, xhigh=8,
        )
        self.assertAlmostEqual(directional["lines"][1]["strength"], 0.3371793737590074, places=12)
        self.assertEqual(directional["lines"][1]["transition_dipole"][1], -1.794)

        contrib = openmtf.analyze_spectrum(
            str(uv), "uv-vis", contributions=True, contribution_threshold=0.00005,
            points=11, xlow=2, xhigh=8,
        )
        self.assertEqual(contrib["contributions"].shape, (11, 2))
        self.assertEqual(contrib["contribution_indices"], [2, 3])

        ir = EXAMPLES / "spectra/NH3BF3_freq.out"
        mixed = openmtf.analyze_spectrum(
            str(ir), "ir", weight=0.25, mix=[str(ir) + "=0.75"], points=11,
        )
        self.assertEqual(mixed["nsystems"], 2)
        self.assertEqual(len(mixed["curves"]), 2)
        self.assertEqual(len(mixed["curves"][0]), 11)
        self.assertAlmostEqual(float(mixed["y"][5]), float(mixed["curves"][0][5]), places=12)

        nmr_envelope = openmtf.run(
            "spectrum", str(nmr), type="nmr", element="C", shift_mode="reference",
            reference=186.8707, points=11,
        )
        self.assertEqual(nmr_envelope["status"], "ok")
        self.assertEqual(nmr_envelope["result"]["options"]["unit"], "ppm")
        directional_envelope = openmtf.run(
            "spectrum", str(uv), type="uv-vis", uv_direction=2, contributions=True,
            contribution_threshold=0.00005, points=11,
        )
        self.assertEqual(directional_envelope["result"]["contribution_indices"], [2])
        mix_envelope = openmtf.run(
            "spectrum", str(ir), type="ir", weight=0.25, mix=[str(ir) + "=0.75"], points=11,
        )
        self.assertEqual(mix_envelope["result"]["nsystems"], 2)

    def test_p5_open_shell_pair_labels(self):
        text = "Excited State   1     0   6.0000\n   8A -> 10A   0.80000\n   7B ->  8B   0.60000\n\n"
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "o2.txt"
            path.write_text(text)
            envelope = openmtf.run("excitation", str(path), wfn=str(EXAMPLES / "O2.fch"), delta_r=True, dipole_decomp=True)
        files = {a["name"]: a["content"] for a in envelope["artifacts"]}
        for name in ("delta_r.txt", "transdip.txt"):  # beta orbitals are counted from the first beta orbital
            self.assertRegex(files[name], r"\n +2 +7B -> +8B ")

    def test_p5_dos_api(self):
        path = str(EXAMPLES / "CH3CONH2.fch")
        result = openmtf.analyze_dos(path, frag=["1", "2,3"], points=501)
        self.assertEqual(result["tdos"].shape, (501,))
        self.assertEqual(result["pdos"].shape, (2, 501))
        self.assertEqual(result["opdos"].shape, (501,))
        self.assertIn("Center of PDOS  2:", result["report"])
        cohp = openmtf.analyze_dos(path, "cohp", frag=["1", "2,3"])
        self.assertAlmostEqual(cohp["cohp_occupied"], -9.7130, places=4)
        line = openmtf.analyze_dos(path, "ldos-line", line_from=[0, 0, -2], line_to=[0, 0, 2], line_points=5)
        self.assertEqual(line["map"].shape, (5, 200))
        with self.assertRaises(ValueError):
            openmtf.analyze_dos(path, spin="beta")
        envelope = openmtf.run("dos", path, type="pes", xhigh=30, levels=True)
        self.assertEqual([a["name"] for a in envelope["artifacts"]],
                         ["PES_curve.txt", "PES_line.txt", "PESinfo.txt"])

    def test_p5_polar_api(self):
        base = EXAMPLES / "polar"
        result = openmtf.analyze_polar(str(base / "NH3_polar_static.out"), tensors=True)
        self.assertEqual(result["alpha"].shape, (3, 3))
        self.assertAlmostEqual(result["beta"][2, 2, 2], 26.6132)
        self.assertEqual(sorted(result["files"]), ["alpha.txt", "beta.txt"])
        scan = openmtf.analyze_polar(str(EXAMPLES / "excit/4-nitroaniline.out"), "sos", scan_states=True)
        self.assertEqual(scan["table"].shape, (3, 10))
        with self.assertRaises(ValueError):
            openmtf.analyze_polar(str(EXAMPLES / "excit/4-nitroaniline.out"), "sos", order="beta")
        inputs = openmtf.analyze_polar(str(base / "polardens/Z-1.wfx"), "inputs", order="beta", direction="x")
        self.assertEqual(list(inputs["files"]), ["X-1.gjf", "X_0.gjf", "X+1.gjf"])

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

    def test_p4_fuzzy_api(self):
        # benzene (fch) PDI and wfn LI/DI; the original prints PDI 0.104762 (experiments/2026-12-04_P4R_M3 benz_t5)
        r = self.fch.fuzzy(5, rings=[[1, 2, 3, 4, 5, 6]], nthreads=4)
        self.assertAlmostEqual(r["scalars"][0], 0.104762, delta=1e-6)
        self.assertEqual(r["matrix"].shape, (12, 12))
        d = self.wfn.fuzzy(4, nthreads=4)
        np.testing.assert_allclose(d["matrix"], d["matrix"].T, rtol=0, atol=1e-15)
        self.assertIn("LIDI.txt", d["files"])
        if CLI:  # same report and LIDI.txt from the CLI
            with tempfile.TemporaryDirectory() as td:
                p = subprocess.run([CLI, "fuzzy", str(WFN), "--task", "4", "--nthreads", "4"], cwd=td, check=True,
                                   capture_output=True, text=True)
                self.assertEqual(p.stdout, d["report"])
                self.assertEqual((Path(td) / "LIDI.txt").read_text(), d["files"]["LIDI.txt"])

    def test_p4_topology_api(self):
        # acetic acid rho: 15 CPs and 14 paths; CP 9 density 0.3644991204E+00 (experiments/2026-12-04_P4R_M4 acet_rho)
        t = openmtf.Topology(self.wfn, nthreads=4)
        self.assertEqual(t.function, 1)
        t.params.gradconv = 1e-6  # writable parameters of menu -1
        self.assertEqual(t.params.gradconv, 1e-6)
        out = t.entry_report + t.search_nuclei() + t.search_pairs() + t.generate_paths(1) + t.summary()
        self.assertEqual(t.cp_types, [1] * 8 + [2] * 7)
        self.assertEqual(t.cps.shape, (15, 3))
        self.assertEqual(len(t.paths), 14)
        self.assertIn(" Density of all electrons:  0.3644991204E+00", t.cp_properties(9))
        screen, cpprop = t.cpprop_txt()
        self.assertIn("CP    15", cpprop)
        if CLI:  # same screen text and paths.txt from the CLI
            with tempfile.TemporaryDirectory() as td:
                p = subprocess.run([CLI, "topo", str(WFN), "--nthreads", "4", "--search", "2", "--search", "3", "--paths",
                                    "8", "--summary", "--paths-txt"], cwd=td, check=True, capture_output=True, text=True)
                self.assertTrue(p.stdout.startswith(out))
                self.assertEqual((Path(td) / "paths.txt").read_text(), t.paths_txt())

    def test_p4_basin_api(self):
        # acetic acid rho basins on the low-quality grid (experiments/2026-12-05_P4R_M5 acet_rho)
        b = openmtf.Basins(self.wfn, nthreads=4)
        gen = b.generate(1)
        self.assertEqual(b.function, 1)
        labels = b.labels
        self.assertEqual(labels.shape, b.grid_values.shape)
        self.assertEqual(labels[0, 0, 0], -2)
        self.assertEqual(b.attractors.shape, (len(b.attractor_values), 3))
        integ = b.integrate(1)
        screen, lidi = b.lidi(1)
        self.assertIn("Total delocalization index matrix (atom index)", lidi)
        _, txt, _ = b.export_basinana()
        if CLI:  # same screen text and basinana.txt from the CLI
            with tempfile.TemporaryDirectory() as td:
                p = subprocess.run([CLI, "basin", str(WFN), "--nthreads", "4", "--gen", "1", "--integrate", "1",
                                    "--lidi", "1:y", "--export"], cwd=td, check=True, capture_output=True, text=True)
                self.assertTrue(p.stdout.startswith(gen + integ))
                self.assertEqual((Path(td) / "basinana.txt").read_text(), txt)
                self.assertEqual((Path(td) / "LIDI.txt").read_text(), lidi)
        # AIM charges (main 7 -> 14) of H2O; the original prints -1.15297385 for O (H2O_aimchg)
        q = openmtf.aim_charges(openmtf.load(str(EXAMPLES / "H2O.fch")), quality=1, nthreads=4)
        self.assertAlmostEqual(float(q["charges"][0]), -1.15297385, delta=1e-8)
        self.assertIn("O ", q["chg"])

    def test_p4_surface_api(self):
        # H2O rho = 0.001 surface with mapped ESP (experiments/2026-12-05_P4R_M6 H2O_esp)
        h2o = EXAMPLES / "H2O.fch"
        s = openmtf.Surface(openmtf.load(str(h2o)), nthreads=4)
        a = s.analyze()
        self.assertIn(" Overall surface area:         154.10505 Bohr^2  (  43.15381 Angstrom^2)", a)
        self.assertAlmostEqual(s.area, 154.10505, delta=1e-5)
        self.assertEqual(s.vertices.shape, (len(s.vertex_values), 3))
        self.assertEqual(s.triangles.shape[1], 3)
        _, ext = s.extrema_txt()
        if CLI:  # same screen text and surfanalysis.txt from the CLI
            with tempfile.TemporaryDirectory() as td:
                p = subprocess.run([CLI, "surface", str(h2o), "--nthreads", "4", "--analyze", "--extrema-txt"],
                                   cwd=td, check=True, capture_output=True, text=True)
                self.assertTrue(p.stdout.startswith(a))
                self.assertEqual((Path(td) / "surfanalysis.txt").read_text(), ext)

    def test_p6_geometry_api(self):
        # structure files, menu 26 analyses and operations (experiments/2026-12-05_P6R_M1)
        xyz = EXAMPLES / "phenol.xyz"
        w = openmtf.load(str(xyz))
        self.assertEqual(w.format, "xyz")
        self.assertEqual(w.cell["dims"], 0)
        props = w.geometry_properties()
        self.assertIn(" Mass of these atoms:", props)
        cif = openmtf.load(str(EXAMPLES / "Urea.cif"))
        self.assertEqual(cif.cell["dims"], 3)
        self.assertEqual(cif.natoms, 16)
        r = w.copy()
        rot = r.geom_rotate([], 1, 30.0)
        self.assertIn(" Done! The geometry has been updated", rot)
        self.assertFalse(np.allclose(r.coords_bohr, w.coords_bohr))
        # whole-system rotation of a wavefunction: transformed together (transwfn_orth)
        h2o = openmtf.load(str(EXAMPLES / "H2O.fch"))
        self.assertIn("Wavefunction has been correspondingly transformed", h2o.geom_rotate([], 3, 47.0))
        if CLI:
            with tempfile.TemporaryDirectory() as td:
                p = subprocess.run([CLI, "geom", str(xyz), "--props", "all", "--rotate", ";1;30", "--export-xyz", "o.xyz"],
                                   cwd=td, check=True, capture_output=True, text=True)
                self.assertTrue(p.stdout.startswith(props))
                self.assertIn(rot, p.stdout)
                self.assertEqual((Path(td) / "o.xyz").read_text(), r.xyz_text())
                p = subprocess.run([CLI, "geom", str(EXAMPLES / "H2O.fch"), "--rotate", ";3;47", "--point-report", "0.3,-0.2,0.5"],
                                   cwd=td, check=True, capture_output=True, text=True)
                self.assertTrue(p.stdout.endswith(h2o.point_report([0.3, -0.2, 0.5], as_text=True)["text"]))

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI parity tests")
    def test_cli_matches_python(self):
        pts = np.array([[0.1, 0.2, 0.3], [1.0, -0.5, 0.2]])
        for w, path in ((self.wfn, WFN), (self.fch, FCH)):
            p = subprocess.run([CLI, "func", str(path), "--func", "1", "--xyz", "0.1", "0.2", "0.3", "--json-legacy"],
                               check=True, capture_output=True, text=True)
            self.assertEqual(json.loads(p.stdout)["values"][0], w.func(1, pts[:1])[0])
            with tempfile.TemporaryDirectory() as td:
                cube = Path(td) / "cli.cub"
                subprocess.run([CLI, "grid", str(path), "--func", "1", "--origin", "0,0,0", "--spacing", "0.7",
                                "--n", "2,2,2", "--cube", str(cube)], check=True, capture_output=True, text=True)
                loaded = openmtf.read_cube(str(cube))
                expected = w.grid(1, {"origin": [0, 0, 0], "spacing": 0.7, "n": [2, 2, 2]})
                np.testing.assert_allclose(loaded["values"], expected["values"], rtol=6e-6, atol=1e-12)

    def test_run_population_artifacts_match_cli(self):
        """P8-M4 batch 2: openmtf.run('charge') returns the .chg / multipole files the CLI writes, byte for byte."""
        r = openmtf.run("charge", str(FCH), method=21, chg="q.chg", cmbis_mpl=True)
        names = [a["name"] for a in r["artifacts"]]
        self.assertEqual(names, ["q.chg", "benzene.mbis_mpl"])
        with tempfile.TemporaryDirectory() as td:
            p = subprocess.run([CLI, "charge", str(FCH), "--method", "21", "--chg", "q.chg", "--cmbis-mpl",
                                "--json-envelope"], cwd=td, check=True, capture_output=True, text=True)
            cli = json.loads(p.stdout)
            for a in r["artifacts"]:
                self.assertEqual((Path(td) / a["name"]).read_text(), a["content"])
            self.assertEqual(cli["result"], r["result"])
            self.assertEqual(cli["report"], openmtf.render_text(r))
        with tempfile.TemporaryDirectory() as td:
            written = openmtf.write_artifacts(r, td)
            self.assertEqual(sorted(Path(x).name for x in written), sorted(names))
        with self.assertRaises(ValueError):
            openmtf.run("orbcomp", str(FCH), method=7)
        with self.assertRaises(TypeError):
            openmtf.run("chgint", str(EXAMPLES / "ClF3.chg"), frag1=[1])

    def test_run_session_artifacts_match_cli(self):
        """P8-M4 batch 3: topo actions run in order; a file written by one action is read back by a later one
        without touching the disk; the artifacts equal the files the CLI writes."""
        h2o = str(EXAMPLES / "H2O.fch")
        steps = [("search", 2), ("search", 3), ("cps_txt", True), ("delete_cps", "-1"), ("load_cps", "CPs.txt"),
                 ("summary", True)]
        r = openmtf.run("topo", h2o, steps=steps)
        self.assertEqual([a["name"] for a in r["artifacts"]], ["CPs.txt"])
        self.assertGreater(len(r["result"]["cps"]), 0)
        with tempfile.TemporaryDirectory() as td:
            p = subprocess.run([CLI, "topo", h2o, "--search", "2", "--search", "3", "--cps-txt", "--delete-cps", "-1",
                                "--load-cps", "CPs.txt", "--summary", "--json-envelope"], cwd=td, check=True,
                               capture_output=True, text=True)
            cli = json.loads(p.stdout)
            self.assertEqual((Path(td) / "CPs.txt").read_text(), r["artifacts"][0]["content"])
            self.assertEqual(cli["result"], r["result"])
            self.assertEqual(cli["report"], r["report"])
        with self.assertRaises(ValueError):
            openmtf.run("weak", h2o, option=3)
        with self.assertRaises(RuntimeError):
            openmtf.run("topo", h2o, steps=[("search", 2), ("load_cps", "no_such_file.txt")])

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI parity tests")
    def test_run_batch4_artifacts_match_cli(self):
        """P8-M4 batch 4: ordered modwfn actions return the same wavefunction file as the CLI."""
        h2o = str(EXAMPLES / "H2O.fch")
        steps = [("write_wfn", "new.wfn"), ("list_orb", True)]
        r = openmtf.run("modwfn", h2o, steps=steps)
        self.assertEqual([a["name"] for a in r["artifacts"]], ["new.wfn"])
        with tempfile.TemporaryDirectory() as td:
            p = subprocess.run([CLI, "modwfn", h2o, "--write-wfn", "new.wfn", "--list-orb", "--json-envelope"],
                               cwd=td, check=True, capture_output=True, text=True)
            cli = json.loads(p.stdout)
            self.assertEqual((Path(td) / "new.wfn").read_text(), r["artifacts"][0]["content"])
            self.assertEqual(cli["result"], r["result"])
            self.assertEqual(cli["report"], r["report"])
        with self.assertRaises(ValueError):
            openmtf.run("modwfn", h2o, steps=[("write_wfn", "--json")])

    @unittest.skipUnless(CLI, "set OPENMTF_CLI to enable CLI parity tests")
    def test_run_batch5_artifacts_match_cli(self):
        """P8-M4 batch 5: export/intgrid return the same files as the CLI."""
        h2o = str(EXAMPLES / "H2O.fch")
        for command, kwargs, name in (("export", {"format": "xyz", "out": "new.xyz"}, "new.xyz"),
                                      ("intgrid", {"radpot": 2, "sphpot": 6, "out": "intpt.txt"}, "intpt.txt")):
            r = openmtf.run(command, h2o, **kwargs)
            self.assertEqual([a["name"] for a in r["artifacts"]], [name])
            with tempfile.TemporaryDirectory() as td:
                args = [CLI, command, h2o]
                for key, value in kwargs.items():
                    args += ["--" + key.replace("_", "-"), str(value)]
                p = subprocess.run(args + ["--json-envelope"], cwd=td, check=True, capture_output=True, text=True)
                cli = json.loads(p.stdout)
                self.assertEqual((Path(td) / name).read_text(), r["artifacts"][0]["content"])
                self.assertEqual(cli["result"], r["result"])
                self.assertEqual(cli["report"], r["report"])


if __name__ == "__main__":
    unittest.main()
