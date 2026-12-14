"""3D views with VTK (P7-M2/M3): molecule, isosurfaces, plane slices, meshes, topology, basins and cells.

Coordinates are drawn in Bohr, as the original's 3D views (plot.f90 drawmol). Defaults follow the original:
atom spheres of vdW radius / 4 with the colours of loadsetting (fileIO.f90:9725), bonds as tubes of radius 0.2 Bohr
in (0.1, 1, 0.1) between atoms closer than 1.15 x (sum of covalent radii), isosurface colours of define.f90:445,
CP spheres and colours of define.f90:419 and plot.f90, path colours by path type (topology.f90:2044 path_cp),
surface minima blue / maxima red spheres of 0.15 Bohr. Every ``add_*`` records its parameters in ``self.layers``;
``Scene.params()`` gives the complete description that ``openmtf.viz.scene`` writes to a scene file.

Without a display VTK renders off screen (EGL or OSMesa, whichever the VTK build provides); ``show()`` needs one.
"""
from __future__ import annotations

import os

import numpy as np

from .data import CP_TYPE_NAMES, Basins, Mesh, Molecule, PlaneField, Topology, Volume, vdw_radius_bohr

SIZE_3D_PX = (2000, 2000)  # graph3Dwidth/height of settings.ini
BOND_RGB = (0.1, 1.0, 0.1)  # bondclrR/G/B, define.f90:417
BOND_RADIUS = 0.2  # define.f90:465
ISO_SAME_RGB = (0.3, 0.75, 0.3)  # clrRcub1same..., define.f90:445
ISO_OPPO_RGB = (0.3, 0.45, 0.9)
ISO2_SAME_RGB = (0.4, 0.5, 0.0)  # isosurface 2, define.f90:446
ISO2_OPPO_RGB = (0.35, 0.1, 0.9)
CP_RGB = {1: (0.72, 0.0, 0.72), 2: (1.0, 0.5, 0.0), 3: (1.0, 1.0, 0.0), 4: (0.0, 1.0, 0.0)}  # define.f90:419
CP_RADIUS = {1: 0.15, 2: 0.1, 3: 0.1, 4: 0.1}  # plot.f90 drawmol
PATH_RGB = {0: (0.8, 0.8, 0.8), 1: (0.9, 0.7, 0.0), 2: (0.2, 0.7, 0.2), 3: (0.8, 0.8, 0.3)}
PATH_RADIUS = 0.03
PATH_END_CRIT = 0.05  # discritpathfin, define.f90:542
ATTRACTOR_RADIUS = 0.1  # attsphsize, define.f90:465
EXTREMUM_RADIUS = 0.15
VIEW_AZIMUTH, VIEW_ELEVATION = 150.0, 30.0  # XVU, YVU of define.f90:466 (DISLIN defaults)


def atom_rgb(z: int) -> tuple[float, float, float]:
    """atm3Dclr defaults of loadsetting (fileIO.f90:9725-9737)."""
    table = {0: (0.3, 0.8, 0.85), 1: (0.95, 0.95, 0.95), 5: (0.95, 0.7, 0.7), 6: (0.85, 0.85, 0.55),
             7: (0.5, 0.5, 1.0), 8: (1.0, 0.2, 0.2), 9: (0.6, 0.9, 0.9), 15: (0.9, 0.4, 0.0), 16: (0.9, 0.7, 0.1),
             17: (0.1, 0.9, 0.1)}
    return table.get(int(z), (0.85, 0.6, 0.5))


def path_type(path: np.ndarray, cps: np.ndarray, types: np.ndarray, crit: float = PATH_END_CRIT) -> int:
    """path_cp of topology.f90:2044: 1 = (3,-1)->(3,-3), 2 = (3,+1)->(3,+3), 3 = (3,-1)<->(3,+1), 0 otherwise."""
    if len(cps) == 0:
        return 0

    def end_cp(p):
        d = np.sum((cps - p) ** 2, axis=1)
        k = int(np.argmin(d))
        return int(types[k]) if d[k] < crit**2 else 0

    t1, t2 = end_cp(path[0]), end_cp(path[-1])
    if t1 == 0 or t2 == 0:
        return 0
    if (t1, t2) == (2, 1):
        return 1
    if (t1, t2) == (3, 4):
        return 2
    if (t1, t2) in ((2, 3), (3, 2)):
        return 3
    return 0


def _vtk():
    try:
        import vtk  # vtk is an optional dependency of openmtf.viz, needed for the 3D views only
        from vtk.util import numpy_support
    except ImportError as exc:
        raise ImportError("the 3D views of openmtf.viz need VTK (pip install vtk); the 2D views need only "
                          "Matplotlib") from exc

    return vtk, numpy_support


def _has_display() -> bool:
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def _rgb_list(c):
    return [float(v) for v in c]


def _lut(vtk, cmap: str, lo: float, hi: float):
    """Lookup table: 'bwr' (blue-white-red), 'bgr' (blue-green-red, VMD BGR of the original's NCI scripts),
    'rainbow' (blue->red), or any Matplotlib colormap name."""
    lut = vtk.vtkLookupTable()
    lut.SetNumberOfTableValues(256)
    lut.SetTableRange(lo, hi)
    if cmap == "bwr":
        for i in range(256):
            t = i / 255.0
            if t < 0.5:
                s = t / 0.5
                lut.SetTableValue(i, s, s, 1.0, 1.0)
            else:
                s = (1.0 - t) / 0.5
                lut.SetTableValue(i, 1.0, s, s, 1.0)
    elif cmap == "bgr":
        # VMD 'color scale method BGR' of the original's NCI/IRI scripts (examples/RDGfill.vmd): blue-green-red
        for i in range(256):
            t = i / 255.0
            lut.SetTableValue(i, max(0.0, 2 * t - 1), 1.0 - abs(2 * t - 1), max(0.0, 1 - 2 * t), 1.0)
    elif cmap == "dislin_rain":
        from ._colormaps import DISLIN_RAIN

        for i, rgb in enumerate(DISLIN_RAIN):
            lut.SetTableValue(i, *rgb, 1.0)
    elif cmap in ("rainbow", "jet"):
        lut.SetHueRange(0.667, 0.0)
        lut.Build()
    else:
        import matplotlib

        cm = matplotlib.colormaps[cmap]
        for i in range(256):
            lut.SetTableValue(i, *cm(i / 255.0))
    return lut


class Scene:
    """A 3D scene. Layers are added with ``add_*``; ``render_png`` / ``export`` / ``show`` produce the output."""

    def __init__(self, size_px=SIZE_3D_PX, background=(1.0, 1.0, 1.0), offscreen: bool | None = None):
        vtk, _ = _vtk()
        self.vtk = vtk
        self.size_px = tuple(int(v) for v in size_px)
        self.background = tuple(background)
        self.offscreen = (not _has_display()) if offscreen is None else offscreen
        self.renderer = vtk.vtkRenderer()
        self.renderer.SetBackground(*self.background)
        self.layers: list[dict] = []
        self.meshes: dict[str, object] = {}  # name -> vtkPolyData, for geometry export
        self.camera_state: dict | None = None
        self._bounds_points: list[np.ndarray] = []
        self._labels: dict = {}
        self._label_actors: list = []

    # ------------------------------------------------------------------------------------------- helpers
    def _actor(self, poly_or_port, rgb=None, opacity=1.0, scalars=False, lut=None, style="solid"):
        vtk = self.vtk
        mapper = vtk.vtkPolyDataMapper()
        if isinstance(poly_or_port, vtk.vtkAlgorithmOutput):
            mapper.SetInputConnection(poly_or_port)
        else:
            mapper.SetInputData(poly_or_port)
        if scalars and lut is not None:
            mapper.SetLookupTable(lut)
            mapper.SetScalarRange(*lut.GetTableRange())
            mapper.SetScalarModeToUsePointData()
            mapper.ScalarVisibilityOn()
        else:
            mapper.ScalarVisibilityOff()
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        if rgb is not None:
            prop.SetColor(*rgb)
        prop.SetOpacity(opacity)
        if style == "mesh":
            prop.SetRepresentationToWireframe()
        elif style == "points":
            prop.SetRepresentationToPoints()
            prop.SetPointSize(2)
        prop.SetSpecular(0.3)
        prop.SetSpecularPower(30)
        self.renderer.AddActor(actor)
        return actor

    def _polydata(self, points, triangles=None, values=None, lines=None):
        vtk, nps = _vtk()
        poly = vtk.vtkPolyData()
        pts = vtk.vtkPoints()
        pts.SetData(nps.numpy_to_vtk(np.ascontiguousarray(points, dtype=float), deep=True))
        poly.SetPoints(pts)
        if triangles is not None and len(triangles):
            tri = np.asarray(triangles, dtype=np.int64)
            cells = np.hstack([np.full((len(tri), 1), 3, dtype=np.int64), tri]).ravel()
            ca = vtk.vtkCellArray()
            ca.SetCells(len(tri), nps.numpy_to_vtkIdTypeArray(cells, deep=True))
            poly.SetPolys(ca)
        if lines is not None:
            ca = vtk.vtkCellArray()
            for line in lines:
                ca.InsertNextCell(len(line))
                for k in line:
                    ca.InsertCellPoint(int(k))
            poly.SetLines(ca)
        if values is not None:
            arr = nps.numpy_to_vtk(np.ascontiguousarray(values, dtype=float), deep=True)
            arr.SetName("value")
            poly.GetPointData().SetScalars(arr)
        return poly

    def _spheres(self, centers, radii, colors, resolution=20, name=None):
        """Many spheres in one actor (glyphs scaled by radius and coloured per sphere)."""
        vtk, nps = _vtk()
        centers = np.asarray(centers, dtype=float).reshape(-1, 3)
        if not len(centers):
            return None
        poly = self._polydata(centers)
        r = nps.numpy_to_vtk(np.asarray(radii, dtype=float).reshape(-1), deep=True)
        r.SetName("radius")
        poly.GetPointData().AddArray(r)
        c = nps.numpy_to_vtk((np.asarray(colors, dtype=float).reshape(-1, 3) * 255).astype(np.uint8), deep=True)
        c.SetName("rgb")
        poly.GetPointData().AddArray(c)
        src = vtk.vtkSphereSource()
        src.SetRadius(1.0)
        src.SetThetaResolution(resolution)
        src.SetPhiResolution(resolution)
        glyph = vtk.vtkGlyph3D()
        glyph.SetInputData(poly)
        glyph.SetSourceConnection(src.GetOutputPort())
        glyph.SetScaleModeToScaleByScalar()
        glyph.SetInputArrayToProcess(0, 0, 0, 0, "radius")
        glyph.SetInputArrayToProcess(3, 0, 0, 0, "rgb")
        glyph.SetColorModeToColorByScalar()
        glyph.SetScaleFactor(1.0)
        glyph.Update()
        out = glyph.GetOutput()
        out.GetPointData().SetActiveScalars("rgb")
        mapper = vtk.vtkPolyDataMapper()
        mapper.SetInputData(out)
        mapper.SetColorModeToDirectScalars()
        mapper.ScalarVisibilityOn()
        mapper.SetScalarModeToUsePointFieldData()
        mapper.SelectColorArray("rgb")
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().SetSpecular(0.3)
        actor.GetProperty().SetSpecularPower(30)
        self.renderer.AddActor(actor)
        if name:
            self.meshes[name] = out
        self._bounds_points.append(centers)
        return actor

    def _tubes(self, segments, radius, rgb, name=None, sides=12):
        """Tubes along polylines; ``segments`` is a list of (n, 3) arrays."""
        vtk, _ = _vtk()
        segs = [np.asarray(s, dtype=float).reshape(-1, 3) for s in segments if len(s) >= 2]
        if not segs:
            return None
        pts = np.vstack(segs)
        lines, k = [], 0
        for s in segs:
            lines.append(list(range(k, k + len(s))))
            k += len(s)
        poly = self._polydata(pts, lines=lines)
        tube = vtk.vtkTubeFilter()
        tube.SetInputData(poly)
        tube.SetRadius(radius)
        tube.SetNumberOfSides(sides)
        tube.CappingOn()
        tube.Update()
        if name:
            self.meshes[name] = tube.GetOutput()
        return self._actor(tube.GetOutput(), rgb)

    def _label(self, text, pos, rgb=(0, 0, 0), size=14, occlude=False):
        """Text at a 3D point, drawn over the scene. With ``occlude`` a label whose point is hidden behind other
        geometry is not drawn (for points on a surface, e.g. surface extrema seen from the back)."""
        key = (tuple(float(c) for c in rgb), int(size), bool(occlude))
        self._labels.setdefault(key, []).append((str(text), np.asarray(pos, float)))

    def _build_labels(self):
        vtk, nps = _vtk()
        for actor in self._label_actors:
            self.renderer.RemoveViewProp(actor)
        self._label_actors = []
        for (rgb, size, occlude), items in self._labels.items():
            poly = self._polydata(np.array([p for _, p in items]))
            arr = vtk.vtkStringArray()
            arr.SetName("label")
            for t, _ in items:
                arr.InsertNextValue(t)
            poly.GetPointData().AddArray(arr)
            mapper = vtk.vtkLabeledDataMapper()
            if occlude:
                vis = vtk.vtkSelectVisiblePoints()
                vis.SetInputData(poly)
                vis.SetRenderer(self.renderer)
                vis.SetTolerance(0.01)
                mapper.SetInputConnection(vis.GetOutputPort())
            else:
                mapper.SetInputData(poly)
            mapper.SetLabelModeToLabelFieldData()
            mapper.SetFieldDataName("label")
            tp = mapper.GetLabelTextProperty()
            tp.SetColor(*rgb)
            tp.SetFontSize(max(8, int(size * self.size_px[1] / 1000)))
            tp.SetBold(True)
            tp.ShadowOff()
            tp.ItalicOff()
            actor = vtk.vtkActor2D()
            actor.SetMapper(mapper)
            self.renderer.AddViewProp(actor)
            self._label_actors.append(actor)

    # ------------------------------------------------------------------------------------------- layers
    def add_molecule(self, mol: Molecule, atom_scale: float = 1.0, bond_radius: float = BOND_RADIUS,
                     bondcrit: float = 1.15, show_hydrogens: bool = True, labels: bool = False, label_size=22,
                     highlight=()):
        """Ball-and-stick molecule (plot.f90:198-250). ``highlight``: 1-based atoms drawn in (0.3, 1, 1)."""
        keep = np.ones(mol.natoms, dtype=bool) if show_hydrogens else (mol.Z != 1)
        idx = np.nonzero(keep)[0]
        radii = [vdw_radius_bohr(int(mol.Z[i])) / 4 * (atom_scale if mol.Z[i] != 0 else 1.0) for i in idx]
        hl = set(int(h) for h in highlight)
        colors = [(0.3, 1.0, 1.0) if (i + 1) in hl else atom_rgb(int(mol.Z[i])) for i in idx]
        self._spheres(mol.xyz_bohr[idx], radii, colors, resolution=30 if mol.natoms < 100 else 16, name="atoms")
        bonds = [(i, j) for i, j in mol.bonds(bondcrit) if keep[i] and keep[j]]
        if bonds:
            self._tubes([mol.xyz_bohr[[i, j]] for i, j in bonds], bond_radius, BOND_RGB, name="bonds")
        if labels:
            lab = mol.labels()
            for i in idx:
                self._label(lab[i], mol.xyz_bohr[i], (0, 0, 0), label_size)
        if mol.cell_bohr is not None:
            self.add_cell(mol.cell_bohr)
        self.layers.append({"layer": "molecule", "natoms": int(mol.natoms), "nbonds": len(bonds),
                            "atom_scale": atom_scale, "bond_radius": bond_radius, "bondcrit": bondcrit,
                            "show_hydrogens": show_hydrogens, "labels": labels, "highlight": sorted(hl),
                            "source": mol.source})
        return self

    def add_atom_labels(self, mol: Molecule, rgb=(0.0, 0.0, 0.0), size=22):
        """Atom labels (symbol + index) without drawing the atoms, as the original after generating paths."""
        for lab, xyz in zip(mol.labels(), mol.xyz_bohr):
            self._label(lab, xyz, rgb, size)
        self._bounds_points.append(mol.xyz_bohr)
        self.layers.append({"layer": "atom_labels", "natoms": int(mol.natoms), "source": mol.source})
        return self

    def add_cell(self, cell_bohr, origin_bohr=(0.0, 0.0, 0.0), rgb=(0.2, 0.2, 0.2), radius=0.03):
        """The 12 edges of a cell (rows = cell vectors, Bohr)."""
        a, b, c = np.asarray(cell_bohr, dtype=float).reshape(3, 3)
        o = np.asarray(origin_bohr, dtype=float)
        corners = {(i, j, k): o + i * a + j * b + k * c for i in (0, 1) for j in (0, 1) for k in (0, 1)}
        edges = []
        for (i, j, k), p in corners.items():
            for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                q = (i + d[0], j + d[1], k + d[2])
                if q in corners:
                    edges.append(np.array([p, corners[q]]))
        self._tubes(edges, radius, rgb, name="cell")
        self._bounds_points.append(np.array(list(corners.values())))
        self.layers.append({"layer": "cell", "cell_bohr": np.asarray(cell_bohr).tolist(), "origin_bohr": list(o)})
        return self

    def _contour(self, vol: Volume, value: float, color_by: Volume | None = None):
        """Isosurface of ``vol`` at ``value`` in Cartesian Bohr, for any (also non-orthogonal) grid axes.

        Marching is done in index space and the vertices are mapped by origin + index @ axes, so the surface is
        exact for skewed grids; normals are recomputed after the mapping."""
        vtk, nps = _vtk()
        img = vtk.vtkImageData()
        nx, ny, nz = vol.shape
        img.SetDimensions(nx, ny, nz)
        img.SetSpacing(1.0, 1.0, 1.0)
        img.SetOrigin(0.0, 0.0, 0.0)
        arr = nps.numpy_to_vtk(np.ascontiguousarray(vol.values.ravel(order="F")), deep=True)
        arr.SetName("value")
        img.GetPointData().SetScalars(arr)
        if color_by is not None:
            if color_by.shape != vol.shape:
                raise ValueError(f"colouring grid {color_by.shape} differs from the isosurface grid {vol.shape}")
            carr = nps.numpy_to_vtk(np.ascontiguousarray(color_by.values.ravel(order="F")), deep=True)
            carr.SetName("color")
            img.GetPointData().AddArray(carr)
        cf = vtk.vtkFlyingEdges3D()
        cf.SetInputData(img)
        cf.SetValue(0, float(value))
        cf.ComputeNormalsOff()
        cf.ComputeScalarsOff()
        if color_by is not None:
            cf.InterpolateAttributesOn()
        cf.Update()
        m = vtk.vtkMatrix4x4()
        for r in range(3):
            for c in range(3):
                m.SetElement(r, c, float(vol.axes_bohr[c, r]))
            m.SetElement(r, 3, float(vol.origin_bohr[r]))
        tr = vtk.vtkTransform()
        tr.SetMatrix(m)
        tf = vtk.vtkTransformFilter()
        tf.SetInputConnection(cf.GetOutputPort())
        tf.SetTransform(tr)
        nf = vtk.vtkPolyDataNormals()
        nf.SetInputConnection(tf.GetOutputPort())
        nf.ConsistencyOn()
        nf.SplittingOff()
        if np.linalg.det(vol.axes_bohr) < 0:
            nf.FlipNormalsOn()
        nf.Update()
        out = nf.GetOutput()
        if color_by is not None:
            out.GetPointData().SetActiveScalars("color")
        return out

    def add_isosurface(self, vol: Volume, isovalue: float, both_signs: bool = True, style: str = "solid",
                       opacity: float = 1.0, colors=None, second: bool = False, name: str | None = None):
        """Isosurface(s) of grid data (GUI.f90 drawisosurgui). With ``both_signs`` the surface at -isovalue is drawn
        too, in the 'opposite sign' colour (orbital phases). ``style``: solid, mesh or points."""
        same, oppo = colors or ((ISO2_SAME_RGB, ISO2_OPPO_RGB) if second else (ISO_SAME_RGB, ISO_OPPO_RGB))
        name = name or f"iso{len(self.layers) + 1}"
        counts = {}
        for sign, rgb in ((1, same), (-1, oppo)) if both_signs else ((1, same),):
            poly = self._contour(vol, sign * isovalue)
            counts["positive" if sign > 0 else "negative"] = {"vertices": int(poly.GetNumberOfPoints()),
                                                               "triangles": int(poly.GetNumberOfCells())}
            if poly.GetNumberOfPoints():
                self._actor(poly, rgb, opacity, style=style)
                self.meshes[f"{name}_{'pos' if sign > 0 else 'neg'}"] = poly
        self._bounds_points.append(vol.index_to_bohr([[0, 0, 0], [s - 1 for s in vol.shape]]))
        self.layers.append({"layer": "isosurface", "isovalue": float(isovalue), "both_signs": both_signs,
                            "style": style, "opacity": opacity, "colors": [_rgb_list(same), _rgb_list(oppo)],
                            "grid_shape": list(vol.shape), "origin_bohr": vol.origin_bohr.tolist(),
                            "axes_bohr": vol.axes_bohr.tolist(), "orthogonal_grid": vol.orthogonal,
                            "mesh": counts, "source": vol.source})
        return self

    def add_colored_isosurface(self, vol: Volume, isovalue: float, color_by: Volume, vmin: float, vmax: float,
                               cmap: str = "bwr", opacity: float = 1.0, colorbar: str | None = None, name="colored_iso"):
        """Isosurface of ``vol`` coloured by another grid on the same points (e.g. the RDG isosurface coloured by
        sign(lambda2)rho in NCI, blue-green-red). Values outside [vmin, vmax] take the end colours."""
        vtk = self.vtk
        poly = self._contour(vol, isovalue, color_by)
        lut = _lut(vtk, cmap, vmin, vmax)
        if poly.GetNumberOfPoints():
            self._actor(poly, None, opacity, scalars=True, lut=lut)
            self.meshes[name] = poly
        if colorbar:
            self.add_colorbar(lut, colorbar)
        self._bounds_points.append(vol.index_to_bohr([[0, 0, 0], [s - 1 for s in vol.shape]]))
        self.layers.append({"layer": "colored_isosurface", "isovalue": float(isovalue), "vmin": vmin, "vmax": vmax,
                            "cmap": cmap, "opacity": opacity, "vertices": int(poly.GetNumberOfPoints()),
                            "triangles": int(poly.GetNumberOfCells()), "source": vol.source,
                            "color_source": color_by.source})
        return self

    def add_plane(self, field: PlaneField, cmap: str = "dislin_rain", vmin=None, vmax=None, opacity: float = 1.0,
                  colorbar: str | None = None):
        """A plane of values placed in 3D at its true position and coloured by value."""
        vtk = self.vtk
        n1, n2 = field.shape
        pts = field.points_bohr().reshape(-1, 3)
        tri = []
        for i in range(n1 - 1):
            for j in range(n2 - 1):
                a, b, c, d = i * n2 + j, (i + 1) * n2 + j, (i + 1) * n2 + j + 1, i * n2 + j + 1
                tri += [(a, b, c), (a, c, d)]
        lo = float(np.nanmin(field.values)) if vmin is None else float(vmin)
        hi = float(np.nanmax(field.values)) if vmax is None else float(vmax)
        poly = self._polydata(pts, np.array(tri), np.clip(field.values.reshape(-1), lo, hi))
        lut = _lut(vtk, cmap, lo, hi)
        act = self._actor(poly, None, opacity, scalars=True, lut=lut)
        act.GetProperty().SetSpecular(0.0)
        self.meshes["plane"] = poly
        self._bounds_points.append(pts)
        if colorbar:
            self.add_colorbar(lut, colorbar)
        self.layers.append({"layer": "plane", "shape": [n1, n2], "cmap": cmap, "vmin": lo, "vmax": hi,
                            "opacity": opacity, "source": field.source})
        return self

    def add_mesh(self, mesh: Mesh, cmap: str = "bwr", vmin=None, vmax=None, rgb=(0.7, 0.7, 0.7), opacity=1.0,
                 colorbar: str | None = None, name="surface"):
        """A triangulated surface (e.g. the molecular surface of main function 12), coloured by its vertex values
        (``values`` in a.u.; ``vmin``/``vmax`` set the colour range) or in one colour."""
        vtk = self.vtk
        has_values = mesh.values is not None and len(mesh.values) == len(mesh.vertices_bohr)
        lo = hi = None
        if has_values:
            used = np.unique(mesh.triangles) if len(mesh.triangles) else np.arange(len(mesh.values))
            lo = float(np.min(mesh.values[used])) if vmin is None else float(vmin)
            hi = float(np.max(mesh.values[used])) if vmax is None else float(vmax)
        poly = self._polydata(mesh.vertices_bohr, mesh.triangles, mesh.values if has_values else None)
        nf = vtk.vtkPolyDataNormals()
        nf.SetInputData(poly)
        nf.ConsistencyOn()
        nf.SplittingOff()
        nf.Update()
        poly = nf.GetOutput()
        if has_values:
            lut = _lut(vtk, cmap, lo, hi)
            self._actor(poly, None, opacity, scalars=True, lut=lut)
            if colorbar:
                self.add_colorbar(lut, colorbar)
        else:
            self._actor(poly, rgb, opacity)
        self.meshes[name] = poly
        self._bounds_points.append(mesh.vertices_bohr)
        self.layers.append({"layer": "mesh", "name": name, "vertices": int(len(mesh.vertices_bohr)),
                            "triangles": int(len(mesh.triangles)), "cmap": cmap if has_values else None,
                            "vmin": lo, "vmax": hi, "rgb": None if has_values else _rgb_list(rgb), "opacity": opacity,
                            "source": mesh.source})
        return self

    def add_points(self, xyz_bohr, rgb, radius: float, labels=None, label_rgb=(0, 0, 0), name="points", layer="points",
                   occlude_labels=False):
        """Spheres at given positions (surface extrema, attractors, ...), with optional text labels."""
        xyz = np.asarray(xyz_bohr, dtype=float).reshape(-1, 3)
        self._spheres(xyz, [radius] * len(xyz), [rgb] * len(xyz), name=name)
        if labels is not None:
            for t, p in zip(labels, xyz):
                self._label(str(t), p, label_rgb, occlude=occlude_labels)
        self.layers.append({"layer": layer, "name": name, "count": int(len(xyz)), "rgb": _rgb_list(rgb),
                            "radius": radius, "labels": list(map(str, labels)) if labels is not None else None})
        return self

    def add_topology(self, topo: Topology, show_types=(1, 2, 3, 4), paths: bool = True, cp_scale: float = 1.0,
                     labels: bool = False):
        """CPs as spheres (colour and size by type) and paths as thin tubes coloured by path type."""
        shown = {}
        for t in show_types:
            sel = np.nonzero(topo.cp_types == t)[0]
            if len(sel):
                self._spheres(topo.cps_bohr[sel], [CP_RADIUS[t] * cp_scale] * len(sel), [CP_RGB[t]] * len(sel),
                              name=f"cp{t}")
                shown[CP_TYPE_NAMES[t]] = (sel + 1).tolist()
                if labels:
                    for k in sel:
                        self._label(str(k + 1), topo.cps_bohr[k], (0.2, 0.2, 0.2), 11)
        ptypes = []
        if paths and topo.paths_bohr:
            groups: dict[int, list] = {}
            for p in topo.paths_bohr:
                t = path_type(p, topo.cps_bohr, topo.cp_types)
                ptypes.append(t)
                groups.setdefault(t, []).append(p)
            for t, segs in groups.items():
                self._tubes(segs, PATH_RADIUS, PATH_RGB[t], name=f"paths{t}", sides=8)
        self.layers.append({"layer": "topology", "cps": shown, "paths": len(topo.paths_bohr), "path_types": ptypes,
                            "cp_scale": cp_scale, "source": topo.source})
        return self

    def add_basins(self, basins: Basins, which=None, opacity: float = 0.6, attractors: bool = True, labels=True,
                   min_value: float | None = None, smooth: int = 15):
        """Basins as closed surfaces of their grid points (isosurface 0.5 of the 0/1 indicator) plus attractors.

        ``min_value``: only grid points where the partitioned function is at least this value (the original's
        'basin within vdW surface', ishowbasinmethod=2, uses rho >= 0.001; default None = the entire basin, as
        ishowbasinmethod=1). ``smooth``: windowed-sinc smoothing iterations of the stair-step surface (display
        only, 0 = off)."""
        import colorsys

        vtk = self.vtk
        ids = sorted(int(b) for b in np.unique(basins.labels) if b > 0) if which is None else [int(b) for b in which]
        mask = None
        if min_value is not None:
            if basins.grid_values is None:
                raise ValueError("min_value needs the grid values of the partitioned function (Basins.grid_values)")
            mask = basins.grid_values >= float(min_value)
        for n, b in enumerate(ids):
            rgb = colorsys.hsv_to_rgb((n * 0.618034) % 1.0, 0.55, 0.95)
            vol = basins.volume(b)
            if mask is not None:
                vol.values = vol.values * mask
            poly = self._contour(vol, 0.5)
            if smooth and poly.GetNumberOfPoints():
                sm = vtk.vtkWindowedSincPolyDataFilter()
                sm.SetInputData(poly)
                sm.SetNumberOfIterations(int(smooth))
                sm.SetPassBand(0.1)
                sm.NormalizeCoordinatesOn()
                sm.BoundarySmoothingOff()
                nf = vtk.vtkPolyDataNormals()
                nf.SetInputConnection(sm.GetOutputPort())
                nf.SplittingOff()
                nf.Update()
                poly = nf.GetOutput()
            if poly.GetNumberOfPoints():
                self._actor(poly, rgb, opacity)
                self.meshes[f"basin{b}"] = poly
        if attractors and len(basins.attractors_bohr):
            # real attractors in (0.65, 0.9, 0.45) as drawmol does (plot.f90)
            sel = [b - 1 for b in ids if 0 < b <= len(basins.attractors_bohr)]
            self._spheres(basins.attractors_bohr[sel], [ATTRACTOR_RADIUS] * len(sel), [(0.65, 0.9, 0.45)] * len(sel),
                          name="attractors")
            if labels:
                for k in sel:
                    self._label(str(k + 1), basins.attractors_bohr[k], (0.1, 0.1, 0.6), 12)
        self._bounds_points.append(basins.attractors_bohr)
        self.layers.append({"layer": "basins", "basins": ids, "opacity": opacity, "attractors": attractors,
                            "min_value": min_value, "smooth": smooth,
                            "grid_shape": list(basins.labels.shape), "source": basins.source})
        return self

    def add_colorbar(self, lut, title: str = ""):
        vtk = self.vtk
        bar = vtk.vtkScalarBarActor()
        bar.SetLookupTable(lut)
        bar.SetTitle(title)
        bar.SetNumberOfLabels(5)
        bar.SetOrientationToHorizontal()  # horizontal at the bottom, so long titles fit
        bar.SetPosition(0.2, 0.03)
        bar.SetWidth(0.6)
        bar.SetHeight(0.09)
        for tp in (bar.GetTitleTextProperty(), bar.GetLabelTextProperty()):
            tp.SetColor(0, 0, 0)
            tp.ItalicOff()
            tp.ShadowOff()
        bar.SetLabelFormat("%-#.3g")
        bar.UnconstrainedFontSizeOn()
        scale = self.size_px[1] / 1000
        bar.GetTitleTextProperty().SetFontSize(int(18 * scale))
        bar.GetLabelTextProperty().SetFontSize(int(16 * scale))
        self.renderer.AddViewProp(bar)

    # ------------------------------------------------------------------------------------------- camera
    def set_view(self, azimuth: float = VIEW_AZIMUTH, elevation: float = VIEW_ELEVATION, zoom: float = 1.0,
                 focus=None, parallel: bool = False):
        """Camera looking at the scene centre (or ``focus``, Bohr) from the direction of the original's DISLIN
        view angles: the viewer lies along (sin XVU cos YVU, cos XVU cos YVU, sin YVU), Z up. With the defaults
        XVU=150, YVU=30 the viewer is on the +X/-Y side, as in the pictures the original saves (checked against
        main function 5 option 1 for H2O)."""
        self.renderer.ResetCamera()
        cam = self.renderer.GetActiveCamera()
        center = np.array(cam.GetFocalPoint()) if focus is None else np.asarray(focus, dtype=float)
        dist = cam.GetDistance()
        az, el = np.radians(azimuth), np.radians(elevation)
        direction = np.array([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
        cam.SetFocalPoint(*center)
        cam.SetPosition(*(center + direction * dist))
        # Z up; looking straight along Z (elevation +-90) the Y axis is up instead
        cam.SetViewUp(*((0, 1, 0) if abs(abs(elevation) - 90.0) < 1e-6 else (0, 0, 1)))
        cam.SetParallelProjection(bool(parallel))
        self.renderer.ResetCamera()
        cam.Zoom(zoom)
        self.renderer.ResetCameraClippingRange()
        self.camera_state = {"azimuth": azimuth, "elevation": elevation, "zoom": zoom,
                             "focus_bohr": None if focus is None else list(map(float, focus)), "parallel": parallel}
        return self

    def camera(self) -> dict:
        cam = self.renderer.GetActiveCamera()
        return {"position": list(cam.GetPosition()), "focal_point": list(cam.GetFocalPoint()),
                "view_up": list(cam.GetViewUp()), "view_angle": cam.GetViewAngle(),
                "parallel": bool(cam.GetParallelProjection()), "parallel_scale": cam.GetParallelScale()}

    def set_camera(self, state: dict):
        cam = self.renderer.GetActiveCamera()
        cam.SetPosition(*state["position"])
        cam.SetFocalPoint(*state["focal_point"])
        cam.SetViewUp(*state["view_up"])
        cam.SetViewAngle(state["view_angle"])
        cam.SetParallelProjection(bool(state["parallel"]))
        cam.SetParallelScale(state["parallel_scale"])
        self.renderer.ResetCameraClippingRange()
        return self

    # ------------------------------------------------------------------------------------------- output
    def _window(self, offscreen: bool):
        vtk = self.vtk
        win = vtk.vtkRenderWindow()
        win.SetOffScreenRendering(1 if offscreen else 0)
        win.SetSize(*self.size_px)
        win.SetMultiSamples(0)
        win.SetAlphaBitPlanes(1)
        self.renderer.SetUseDepthPeeling(1)
        self.renderer.SetMaximumNumberOfPeels(50)
        self.renderer.SetOcclusionRatio(0.0)
        self.renderer.UseFXAAOn()
        win.AddRenderer(self.renderer)
        self._build_labels()
        if self.camera_state is None and self.renderer.GetActiveCamera().GetDistance() == 1.0:
            self.set_view()
        return win

    def render_png(self, path) -> str:
        """Render off screen to a PNG file of ``size_px``."""
        vtk = self.vtk
        if self.camera_state is None:
            self.set_view()
        win = self._window(True)
        win.Render()
        w2i = vtk.vtkWindowToImageFilter()
        w2i.SetInput(win)
        w2i.SetInputBufferTypeToRGB()
        w2i.ReadFrontBufferOff()
        w2i.Update()
        writer = vtk.vtkPNGWriter()
        writer.SetFileName(str(path))
        writer.SetInputConnection(w2i.GetOutputPort())
        writer.Write()
        win.Finalize()
        if not os.path.isfile(str(path)):
            raise RuntimeError(f"VTK did not write {path}; off-screen rendering failed (no EGL/OSMesa/X?)")
        return str(path)

    def export(self, path) -> str:
        """Geometry export by extension: .gltf/.glb (whole scene with colours), .vtm (all meshes, VTK multiblock),
        .vtp (all meshes appended), .obj (whole scene, OBJ+MTL)."""
        vtk = self.vtk
        p = str(path)
        ext = os.path.splitext(p)[1].lower()
        if ext in (".gltf", ".glb", ".obj"):
            if self.camera_state is None:
                self.set_view()
            win = self._window(True)
            win.Render()
            if ext == ".obj":
                ex = vtk.vtkOBJExporter()
                ex.SetFilePrefix(os.path.splitext(p)[0])
            else:
                ex = vtk.vtkGLTFExporter()
                ex.SetFileName(p)
                ex.InlineDataOn()
            ex.SetRenderWindow(win)
            ex.Write()
            win.Finalize()
        elif ext == ".vtm":
            mb = vtk.vtkMultiBlockDataSet()
            for k, (name, poly) in enumerate(self.meshes.items()):
                mb.SetBlock(k, poly)
                mb.GetMetaData(k).Set(vtk.vtkCompositeDataSet.NAME(), name)
            w = vtk.vtkXMLMultiBlockDataWriter()
            w.SetFileName(p)
            w.SetInputData(mb)
            w.Write()
        elif ext == ".vtp":
            app = vtk.vtkAppendPolyData()
            for poly in self.meshes.values():
                app.AddInputData(poly)
            app.Update()
            w = vtk.vtkXMLPolyDataWriter()
            w.SetFileName(p)
            w.SetInputData(app.GetOutput())
            w.Write()
        else:
            raise ValueError(f"unknown geometry format {ext!r}: use .gltf, .glb, .obj, .vtm or .vtp")
        return p

    def show(self, title: str = "openMTF"):
        """Interactive window (rotate: left drag, zoom: wheel/right drag, pan: middle drag or shift+left,
        reset view: 'r', save screenshot: 's'). Needs a display."""
        if not _has_display():
            raise RuntimeError("no display (DISPLAY/WAYLAND_DISPLAY unset): use render_png() or export() instead")
        vtk = self.vtk
        win = self._window(False)
        win.SetWindowName(title)
        win.SetSize(min(self.size_px[0], 1000), min(self.size_px[1], 1000))
        iren = vtk.vtkRenderWindowInteractor()
        iren.SetRenderWindow(win)
        iren.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())

        def on_key(obj, _evt):
            if obj.GetKeySym() in ("s", "S"):
                out = "openmtf_view.png"
                w2i = vtk.vtkWindowToImageFilter()
                w2i.SetInput(win)
                w2i.Update()
                wr = vtk.vtkPNGWriter()
                wr.SetFileName(out)
                wr.SetInputConnection(w2i.GetOutputPort())
                wr.Write()
                print(f"saved {out}")

        iren.AddObserver("KeyPressEvent", on_key)
        iren.Initialize()
        win.Render()
        iren.Start()
        self.camera_state = None
        return self.camera()

    def params(self) -> dict:
        return {"view": "scene3d", "size_px": list(self.size_px), "background": list(self.background),
                "camera": self.camera_state, "camera_vtk": self.camera(), "layers": self.layers}
