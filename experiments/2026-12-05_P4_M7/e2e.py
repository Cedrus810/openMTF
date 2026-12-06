"""P4 M7 end-to-end chains (plan "M7 接入口与验收产物" and acceptance item 3): one fch and one wfn each for topology,
basin and surface analysis, plus cube -> basins -> integration.

For every chain:
  1. CLI with --json, the same actions as a P4-R reference case: the JSON report must equal that case's cpp/out.txt
     (which the milestone comparison checked against the original Multiwfn) and every file listed in "files" must
     equal the case's cpp/<file>.
  2. Python API, the key steps of the same chain: text, files and structured results must equal the CLI's.

usage: e2e.py OUT_DIR CLI   (PYTHONPATH must contain the build's python/ directory; OMP_NUM_THREADS=1)
"""
import importlib.util
import json
import os
import subprocess
import sys
import time

import numpy as np

import openmtf

EXP = "/home/kasuga/scratch/openMTF_p0/experiments"
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
M4, M5, M6 = f"{EXP}/2026-12-04_P4R_M4", f"{EXP}/2026-12-05_P4R_M5", f"{EXP}/2026-12-05_P4R_M6"
TYPES = {1: "(3,-3)", 2: "(3,-1)", 3: "(3,+1)", 4: "(3,+3)"}


def log(msg):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), msg, flush=True)


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def cli_chain(out, cli, milestone, case, command):
    """Run the reference case's CLI actions with --json; check against the milestone's cpp/ output."""
    m = load(f"{milestone}/run_cpp.py", os.path.basename(milestone).replace("-", "_"))
    cdir = f"{milestone}/cases/{case}"
    steps = open(f"{cdir}/in.txt").read().split("\n")[:-1]
    main = open(f"{cdir}/main.txt").read().strip()
    inp = main if main.startswith("/") else os.path.join(EX, main)
    args = m.args_from_stdin(steps, inp.endswith(".cub")) if command == "basin" else m.args_from_stdin(steps)
    wd = os.path.join(out, f"{command}_{case}")
    os.makedirs(wd, exist_ok=True)
    p = subprocess.run([cli, command, inp] + args + ["--json"], cwd=wd, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"), check=True)
    d = json.loads(p.stdout)
    errs = []
    if d["report"] != open(f"{cdir}/cpp/out.txt").read():
        errs.append("JSON report differs from the reference case's cpp/out.txt")
    for f in d["files"]:
        if open(os.path.join(wd, f), "rb").read() != open(f"{cdir}/cpp/{f}", "rb").read():
            errs.append(f"{f} differs from the reference case's cpp/{f}")
    return inp, wd, d, errs


def topo(out, cli, case):
    inp, wd, d, errs = cli_chain(out, cli, M4, case, "topo")
    t = openmtf.Topology(openmtf.load(inp))
    text = t.entry_report + t.search_nuclei() + t.search_pairs() + t.search_triangles() + t.search_pyramids()
    text += t.generate_paths(1) + t.generate_paths(2)
    if not d["report"].startswith(text):
        errs.append("Python text (entry + searches 2-5 + paths 8/9) is not the start of the CLI report")
    if [c["type"] for c in d["cps"]] != [TYPES[x] for x in t.cp_types]:
        errs.append("CP types differ between Python and CLI JSON")
    if not np.array_equal(np.array([c["xyz_bohr"] for c in d["cps"]]), t.cps):
        errs.append("CP positions differ between Python and CLI JSON")
    if d["num_paths"] != len(t.paths):
        errs.append("number of paths differs")
    for name, txt in (("CPs.txt", t.cps_txt()), ("paths.txt", t.paths_txt())):
        if open(os.path.join(wd, name)).read() != txt:
            errs.append(f"Python {name} differs from the CLI file")
    return f"{len(t.cp_types)} CPs, {len(t.paths)} paths", errs


def basin(out, cli, case):
    inp, wd, d, errs = cli_chain(out, cli, M5, case, "basin")
    if inp.endswith(".cub"):  # cube -> basins -> integration of the grid data
        b = openmtf.Basins(openmtf.read_cube(inp))
        texts = [b.regenerate(), b.integrate(0)]
    else:
        b = openmtf.Basins(openmtf.load(inp))
        g = openmtf.BasinGridSetup()
        g.mode = 1
        texts = [b.generate(1, g), b.integrate(1)]
    for k, t in enumerate(texts):
        if t not in d["report"]:
            errs.append(f"Python text {k} (generate / integrate) not found in the CLI report")
    _, txt, _ = b.export_basinana()
    if open(os.path.join(wd, "basinana.txt")).read() != txt:
        errs.append("Python basinana.txt differs from the CLI file")
    if not np.array_equal(np.array([a["xyz_bohr"] for a in d["attractors"]]), b.attractors) or \
            [a["value"] for a in d["attractors"]] != list(b.attractor_values):
        errs.append("attractors differ between Python and CLI JSON")
    return f"{len(b.attractor_values)} attractors, function {d['function']}", errs


def surface(out, cli, case):
    inp, wd, d, errs = cli_chain(out, cli, M6, case, "surface")
    s = openmtf.Surface(openmtf.load(inp))
    a = s.analyze()
    _, ext = s.extrema_txt()
    if not d["report"].startswith(a):
        errs.append("Python analyze() text is not the start of the CLI report")
    if open(os.path.join(wd, "surfanalysis.txt")).read() != ext:
        errs.append("Python surfanalysis.txt differs from the CLI file")
    if (d["area_bohr2"], d["volume_bohr3"], d["num_vertices"]) != (s.area, s.volume, s.num_vertices):
        errs.append("area / volume / vertex count differ between Python and CLI JSON")
    return f"{s.num_vertices} vertices, area {s.area:.5f} Bohr^2", errs


def main(out, cli):
    log("START")
    chains = [("topo fch", topo, "H2O_rho"), ("topo wfn", topo, "acet_rho"),
              ("basin fch", basin, "H2O_rho"), ("basin wfn", basin, "acet_rho"), ("basin cube", basin, "H2O_cube"),
              ("surface fch", surface, "H2O_esp"), ("surface wfn", surface, "acet_esp")]
    nbad = 0
    for label, fn, case in chains:
        what, errs = fn(out, cli, case)
        nbad += bool(errs)
        log(f"{'PASS' if not errs else 'FAIL'} {label} ({case}): {what}" + "".join(f"\n    {e}" for e in errs))
    log(f"END {len(chains)} chains, {nbad} failed")
    return nbad


if __name__ == "__main__":
    sys.exit(1 if main(sys.argv[1], sys.argv[2]) else 0)
