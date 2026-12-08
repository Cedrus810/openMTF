"""P6-R M5 step 4: topology analysis (main function 2) of periodic systems, in the P4-R M4 layout (cases compared with
experiments/2026-12-04_P4R_M4/run_cpp.py and cmp2.py). usage: python3 make_topo.py OUT  (cases in OUT/topo/)"""
import os
import sys

OUT = os.path.join(os.path.abspath(sys.argv[1]), "topo")
INP = os.path.join(os.path.abspath(sys.argv[1]), "inputs")
cases = {}


def add(name, wfn, steps):
    out = []
    for t in steps:
        out += [t[1:], ""] if t in ("P8", "P9") else [t]
    cases[name] = (wfn, ["2"] + out + ["-10", "q"])


EXPORT = ["0", "-4", "4", "0", "7", "0", "-5", "1", "4", "9", "0"]
EXPORT_NB = ["0", "-4", "4", "0", "7", "0", "-5", "1", "4", "0"]
mols = {"gra": "graphene.fch", "h2o1d": INP + "/H2O_1d.fch", "bzbox": INP + "/benzene_box.wfn"}
for tag, f in mols.items():
    # graphene: the original aborts writing bpcp.txt (a (3,-1) with fewer than two paths, format error at topology.f90:2869)
    add(f"{tag}_rho", f, ["2", "3", "4", "5", "P8", "P9"] + (EXPORT_NB if tag == "gra" else EXPORT))
add("gra_elf", mols["gra"], ["-11", "9", "2", "3", "P8"] + EXPORT_NB)
add("h2o1d_lapl", mols["h2o1d"], ["-11", "3", "2", "3", "P8"] + EXPORT_NB)
for name, (wfn, steps) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
    open(os.path.join(d, "pbc.txt"), "w").write("1\n")  # cmp2.py: periodic rules (tolerances.toml, user 2026-12-07)
print(len(cases), "cases")
