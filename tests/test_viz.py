#!/usr/bin/env python3
"""openmtf.viz (P7): data contracts and readers; 2D/3D output when Matplotlib/VTK are installed (skipped otherwise)."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

if os.environ.get("OPENMTF_PYTHONPATH"):
    sys.path.insert(0, os.environ["OPENMTF_PYTHONPATH"])

import numpy as np
from openmtf import viz
from openmtf.viz import data as D
from openmtf.viz.plot2d import original_contour_levels

HAVE_MPL = importlib.util.find_spec("matplotlib") is not None
HAVE_VTK = importlib.util.find_spec("vtk") is not None
B2A = D.BOHR_TO_ANGSTROM


class DataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_elements_and_bonds(self):
        # water: O-H bonded, H-H not (1.15 x covalent radii, plot.f90:240)
        mol = D.Molecule([8, 1, 1], [[0, 0, 0.2253], [0, 1.435, -0.901], [0, -1.435, -0.901]])
        self.assertEqual(mol.symbols, ["O", "H", "H"])
        self.assertEqual(mol.labels(), ["O1", "H2", "H3"])
        self.assertEqual(sorted(mol.bonds()), [(0, 1), (0, 2)])
        self.assertAlmostEqual(D.vdw_radius_bohr(1), 1.2 / B2A)
        self.assertEqual(D.element_symbol(0), "Bq")
        self.assertEqual(D.element_symbol(200), "??")

    def test_line_txt_true_distance(self):
        # the original writes position i*step (1-based); the reader returns the true distance (i-1)*step
        step = 0.1
        rows = [[0, 0, i * step * B2A, (i + 1) * step * B2A, float(i)] for i in range(5)]
        np.savetxt(self.dir / "line.txt", rows)
        c = D.Curve.read_line_txt(self.dir / "line.txt")
        np.testing.assert_allclose(c.x_bohr, np.arange(5) * step, atol=1e-12)
        np.testing.assert_allclose(c.y, np.arange(5))
        self.assertEqual(len(c.source["sha256"]), 64)

    def test_plane_txt_six_columns(self):
        # 3 x 4 plane with v1 = (0.2, 0, 0), v2 = (0, 0.1, 0) Bohr; columns 4, 5 are i*d1, j*d2 (1-based)
        n1, n2, d1, d2 = 3, 4, 0.2, 0.1
        rows = []
        for i in range(n1):
            for j in range(n2):
                xyz = np.array([1.0 + i * d1, 2.0 + j * d2, 0.5]) * B2A
                rows.append([*xyz, (i + 1) * d1 * B2A, (j + 1) * d2 * B2A, 10 * i + j])
        np.savetxt(self.dir / "plane.txt", rows)
        f = D.PlaneField.read_plane_txt(self.dir / "plane.txt")
        self.assertEqual(f.shape, (n1, n2))
        np.testing.assert_allclose(f.values[2, 3], 23)
        np.testing.assert_allclose(f.x_bohr, np.arange(n1) * d1, atol=1e-5)  # map coordinate (i-1)*d1
        np.testing.assert_allclose(f.y_bohr, np.arange(n2) * d2, atol=1e-5)
        xy, dist = f.project([[1.0 + 2 * d1, 2.0 + d2, 0.5 + 0.3]])
        np.testing.assert_allclose(xy[0], [2 * d1, d2], atol=1e-5)
        self.assertAlmostEqual(abs(dist[0]), 0.3, places=5)

    def test_plane_txt_four_columns(self):
        # XY plane at z = 0.5: map axes are the Cartesian X, Y
        rows = [[x * B2A, y * B2A, 0.5 * B2A, x + y] for x in (-1.0, 0.0, 1.0) for y in (-2.0, -1.5, -1.0, -0.5)]
        np.savetxt(self.dir / "plane.txt", rows)
        f = D.PlaneField.read_plane_txt(self.dir / "plane.txt")
        self.assertEqual(f.shape, (3, 4))
        np.testing.assert_allclose(f.x_bohr, [-1, 0, 1], atol=1e-5)
        np.testing.assert_allclose(f.y_bohr, [-2, -1.5, -1, -0.5], atol=1e-5)

    def test_topology_files(self):
        (self.dir / "CPs.txt").write_text("     2\n     1   0.0 0.0 0.0  1\n     2   0.0 0.0 1.0  2\n")
        (self.dir / "paths.txt").write_text(
            "         1\n\nPath index:         1\n         3\n"
            " 0.0E+00 0.0E+00 1.0E+00\n 0.0E+00 0.0E+00 0.5E+00\n 0.0E+00 0.0E+00 0.0E+00\n")
        t = D.Topology.read_files(self.dir / "CPs.txt", self.dir / "paths.txt")
        np.testing.assert_array_equal(t.cp_types, [1, 2])
        self.assertEqual(len(t.paths_bohr), 1)
        self.assertEqual(t.paths_bohr[0].shape, (3, 3))
        from openmtf.viz.scene3d import path_type

        self.assertEqual(path_type(t.paths_bohr[0], t.cps_bohr, t.cp_types), 1)  # (3,-1) -> (3,-3)

    def test_contour_levels(self):
        lv = original_contour_levels()
        self.assertEqual(len(lv), 62)  # gencontour(0): 31 positive, 31 negative
        self.assertAlmostEqual(lv[0], 1e-3)
        self.assertAlmostEqual(lv[30], 8e-3 * 10**9)
        np.testing.assert_allclose(original_contour_levels("elf"), np.arange(21) * 0.05)

    def test_volume_axes(self):
        v = D.Volume(np.zeros((2, 3, 4)), [1, 2, 3], [[0.5, 0, 0], [0.1, 0.5, 0], [0, 0, 0.25]])
        self.assertFalse(v.orthogonal)
        np.testing.assert_allclose(v.index_to_bohr([[1, 2, 3]])[0], [1 + 0.5 + 0.2, 2 + 1.0, 3 + 0.75])


def _sphere_volume(axes):
    """f = |r|^2 on a skewed grid around the origin; the isosurface f = 1 is the unit sphere."""
    axes = np.asarray(axes, float)
    n = 31
    origin = -np.sum(axes, axis=0) * (n - 1) / 2
    i, j, k = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    pts = origin + i[..., None] * axes[0] + j[..., None] * axes[1] + k[..., None] * axes[2]
    return D.Volume(np.sum(pts**2, axis=-1), origin, axes)


@unittest.skipUnless(HAVE_VTK, "vtk not installed")
class SceneTests(unittest.TestCase):
    def test_isosurface_on_skewed_grid(self):
        # vertices of the isosurface lie on the unit sphere also for non-orthogonal grid axes
        vol = _sphere_volume([[0.1, 0, 0], [0.03, 0.1, 0], [0.02, 0.01, 0.1]])
        s = viz.Scene(size_px=(200, 200), offscreen=True)
        poly = s._contour(vol, 1.0)
        from vtk.util.numpy_support import vtk_to_numpy

        r = np.linalg.norm(vtk_to_numpy(poly.GetPoints().GetData()), axis=1)
        self.assertGreater(len(r), 100)
        self.assertLess(np.max(np.abs(r - 1.0)), 0.02)  # linear interpolation of r^2 over a 0.1 Bohr cell

    def test_render_and_export(self):
        vol = _sphere_volume(np.eye(3) * 0.1)
        vol.values = 1.0 - vol.values  # positive inside, negative far out: two signs
        mol = D.Molecule([8, 1], [[0, 0, 0], [0, 0, 1.8]])
        with tempfile.TemporaryDirectory() as d:
            s = viz.Scene(size_px=(200, 200), offscreen=True).add_molecule(mol).add_isosurface(vol, 0.5)
            s.render_png(Path(d) / "a.png")
            s.export(Path(d) / "a.vtp")
            self.assertGreater((Path(d) / "a.png").stat().st_size, 1000)
            self.assertGreater((Path(d) / "a.vtp").stat().st_size, 1000)
            p = s.params()
            self.assertEqual(p["layers"][0]["nbonds"], 1)
            self.assertGreater(p["layers"][1]["mesh"]["positive"]["vertices"], 0)


@unittest.skipUnless(HAVE_MPL, "matplotlib not installed")
class CliTests(unittest.TestCase):
    def test_plane_scene_roundtrip(self):
        from openmtf.viz.cli import run

        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            rows = [[x * B2A, y * B2A, 0.0, np.exp(-x * x - y * y)] for x in np.linspace(-2, 2, 21)
                    for y in np.linspace(-2, 2, 21)]
            np.savetxt(d / "plane.txt", rows)
            out = d / "p.png"
            self.assertEqual(run(["plane", str(d / "plane.txt"), "--kind", "fill+contour", "-o", str(out)]), 0)
            scene = json.loads(Path(str(out) + ".scene.json").read_text())
            self.assertEqual(scene["view"], "plane")
            self.assertEqual(scene["inputs"][0]["sha256"], D.file_source(d / "plane.txt", "")["sha256"])
            again = d / "q.png"
            self.assertEqual(run(["scene", str(out) + ".scene.json", "-o", str(again)]), 0)
            self.assertEqual(out.read_bytes(), again.read_bytes())


if __name__ == "__main__":
    unittest.main(verbosity=2)
