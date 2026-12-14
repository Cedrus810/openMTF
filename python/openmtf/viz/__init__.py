"""openmtf.viz: plots and 3D views of openMTF results (P7).

2D maps use Matplotlib, 3D scenes VTK; both are optional and imported when first used.

    from openmtf import viz
    curve = viz.Curve.read_line_txt("line.txt")
    fig, params = viz.plot_line(curve, unit="angstrom"); viz.save(fig, "line.png")

    vol = viz.Volume.read_cube("MO.cub")
    s = viz.Scene().add_molecule(vol.molecule).add_isosurface(vol, 0.05)
    s.render_png("MO.png")

Command line: ``python3 -m openmtf.viz --help``.
"""
from .data import (BOHR_TO_ANGSTROM, Basins, Curve, Matrix, Mesh, Molecule, PlaneField, Scatter, Topology, Volume,
                   call_source, file_source)

__all__ = ["BOHR_TO_ANGSTROM", "Basins", "Curve", "Matrix", "Mesh", "Molecule", "PlaneField", "Scatter", "Topology",
           "Volume", "call_source", "file_source", "plot_line", "plot_plane", "plot_scatter", "plot_matrix", "save",
           "original_contour_levels", "Scene"]


def __getattr__(name):
    if name in ("plot_line", "plot_plane", "plot_scatter", "plot_matrix", "save", "original_contour_levels"):
        from . import plot2d

        return getattr(plot2d, name)
    if name == "Scene":
        from .scene3d import Scene

        return Scene
    raise AttributeError(name)
