"""openMTF: C++20 rewrite of Multiwfn 2026.11.29 (Tian Lu).

Cite: T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012); T. Lu, J. Chem. Phys. 161, 082503 (2024).

    import openmtf
    w = openmtf.load("x.fch")
    d = w.density([[0.0, 0.0, 0.0]], deriv=2)      # rho, rho_alpha, rho_beta, grad, hess
    v = w.orbitals([[0.0, 0.0, 0.0]], [1, 2])       # orbital indices are 1-based, as in Multiwfn
    f = w.func(1, [[0.0, 0.0, 0.0]])                # real-space function 1..25, 44 or 100 (user-defined, user=N)
    r = w.point_report([0.0, 0.0, 0.0])              # Multiwfn main-function-1 properties
    line = w.line(1, atoms=[1, 2], npts=100)
    plane = w.plane(1, atoms=[1, 2, 3], n=[20, 20])
    grid = w.grid(1, {"origin": [0, 0, 0], "spacing": 0.5, "n": [10, 10, 10]})
    integral = w.integrate(1)
    cube = openmtf.read_cube("density.cub")
    stats = openmtf.gridproc(cube, 17)              # main menu 13 (process grid data), option 17
    becke = openmtf.becke_grid(w)
    t = openmtf.Topology(w); t.select_function(1); t.search_nuclei(); t.search_pairs()  # main menu 2
    result = openmtf.run("func", "x.fch", func=1, points=[[0, 0, 0]])  # same envelope as CLI --json-envelope
    text = openmtf.render_text(result)
"""
from pathlib import Path as _Path

from ._core import command_help, command_specs, run, other, Basins, BasinGridSetup, Surface, NaoInfo, ParseError, Topology, TopoParams, aim_charges, aim_di, Unsupported, Wavefunction, becke_grid, aigm, anci, chg_interaction, gridproc, load, read_cube, read_grid_file, read_nbo_output, read_excitations, analyze_excitation, read_spectrum, analyze_spectrum, scf_monitor_text

__all__ = ["run", "render_text", "write_artifacts", "command_specs", "command_help", "load", "other", "read_cube", "read_grid_file", "scf_monitor_text", "read_nbo_output", "read_excitations", "analyze_excitation", "read_spectrum", "analyze_spectrum", "analyze_dos", "analyze_polar", "chg_interaction", "gridproc", "anci", "aigm", "becke_grid", "Wavefunction", "Topology", "TopoParams", "Basins", "BasinGridSetup", "Surface", "aim_charges", "aim_di", "NaoInfo", "ParseError", "Unsupported"]


def render_text(result):
    """Text report of a result returned by run() (the CLI screen output)."""
    return result["report"]


def write_artifacts(result, directory="."):
    """Write the file products of a result returned by run(); returns the written paths."""
    out = _Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for artifact in result["artifacts"]:
        path = out / artifact["name"]
        path.write_text(artifact["content"])
        written.append(str(path))
    return written


def _analyze(command, path, type, options):
    import numpy as np

    envelope = run(command, path, type=type, **options)
    out = {k: np.array(v, dtype=float) if isinstance(v, list) else v for k, v in envelope["result"].items()}
    out["report"] = envelope["report"]
    return out, envelope["artifacts"]


def analyze_dos(path, type="dos", **options):
    """DOS, COHP, local DOS or photoelectron spectrum (main menu 10); type: dos, cohp, ldos, ldos-line or pes.

    Options are those of run("dos", ...). Returns the result dictionary with its lists as numpy arrays (pdos,
    line_pdos and map: one row per fragment or point), plus report, curve_text and, except for ldos-line, line_text.
    """
    out, artifacts = _analyze("dos", path, type, options)
    for key, artifact in zip(("curve_text", "line_text"), artifacts):
        out[key] = artifact["content"]
    return out


def analyze_polar(path, type="parse", **options):
    """(Hyper)polarizabilities (main menu 24); type: parse, sos, vectors, density or inputs.

    Options are those of run("polar", ...). Returns the result dictionary with tensors and tables as numpy arrays
    (a.u.), plus report and files (name -> text of the files the command line would write).
    """
    out, artifacts = _analyze("polar", path, type, options)
    out["files"] = {a["name"]: a["content"] for a in artifacts}
    return out
