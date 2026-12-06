"""openMTF: C++20 rewrite of Multiwfn 2026.11.29 (Tian Lu).

Cite: T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012); T. Lu, J. Chem. Phys. 161, 082503 (2024).

    import openmtf
    w = openmtf.load("x.fch")
    d = w.density([[0.0, 0.0, 0.0]], deriv=2)      # rho, rho_alpha, rho_beta, grad, hess
    v = w.orbitals([[0.0, 0.0, 0.0]], [1, 2])       # orbital indices are 1-based, as in Multiwfn
    f = w.func(1, [[0.0, 0.0, 0.0]])                # standard real-space function 1..25 or 44
    r = w.point_report([0.0, 0.0, 0.0])              # Multiwfn main-function-1 properties
    line = w.line(1, atoms=[1, 2], npts=100)
    plane = w.plane(1, atoms=[1, 2, 3], n=[20, 20])
    grid = w.grid(1, {"origin": [0, 0, 0], "spacing": 0.5, "n": [10, 10, 10]})
    integral = w.integrate(1)
    cube = openmtf.read_cube("density.cub")
    stats = openmtf.gridproc(cube, 17)              # main menu 13 (process grid data), option 17
    becke = openmtf.becke_grid(w)
    t = openmtf.Topology(w); t.select_function(1); t.search_nuclei(); t.search_pairs()  # main menu 2
"""
from ._core import other, Basins, BasinGridSetup, Surface, NaoInfo, ParseError, Topology, TopoParams, aim_charges, aim_di, Unsupported, Wavefunction, becke_grid, aigm, anci, chg_interaction, gridproc, load, read_cube, read_grid_file, read_nbo_output, scf_monitor_text

__all__ = ["load", "other", "read_cube", "read_grid_file", "scf_monitor_text", "read_nbo_output", "chg_interaction", "gridproc", "anci", "aigm", "becke_grid", "Wavefunction", "Topology", "TopoParams", "Basins", "BasinGridSetup", "Surface", "aim_charges", "aim_di", "NaoInfo", "ParseError", "Unsupported"]
