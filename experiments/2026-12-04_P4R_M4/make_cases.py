"""P4-R M4 (main menu 2, topology analysis) reference cases. Case = 2 -> actions -> -10 -> q.
Files written by the original (CPs.txt, paths.txt, CPprop.txt, bpcp.txt, surpath.txt) stay in the case directory."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cases")
cases = {}


def add(name, wfn, steps):
    # "P8"/"P9" = path generation 8/9, followed by an empty line: when there is no (3,-1)/(3,+1) etc. the original
    # prints "Press ENTER button to continue" and reads one line; otherwise the main menu ignores an empty line
    out = []
    for t in steps:
        out += [t[1:], ""] if t in ("P8", "P9") else [t]
    cases[name] = (wfn, ["2"] + out + ["-10", "q"])


EXPORT = ["0", "-4", "4", "0", "7", "0", "-5", "1", "4", "9", "0"]  # summary, CPs.txt, CPprop.txt, paths summary/txt, bpcp.txt
# bpcp.txt is not exported for non-rho functions: the original aborts there (format (i5,a) given a string first,
# topology.f90:2869) whenever a (3,-1) has fewer than two paths, which happens for ELF/Laplacian
EXPORT_NB = ["0", "-4", "4", "0", "7", "0", "-5", "1", "4", "0"]
mols = {"H2O": "H2O.fch", "benz": "benzene.fch", "acet": "acetic_acid.wfn", "O2": "O2.fch", "PD": "PhenolDimer.wfn",
        "Cl": "Cl_lanl2.wfx", "COBH3": "COBH3_CCSD.wfn", "C6H5Br": "C6H5Br.mwfn"}
for tag, f in mols.items():
    add(f"{tag}_rho", f, ["2", "3", "4", "5", "P8", "P9"] + EXPORT)            # default parameters (no -11)
for tag in ("H2O", "benz", "acet"):
    add(f"{tag}_rho11", mols[tag], ["-11", "1", "2", "3", "4", "5", "P8", "P9"] + EXPORT)  # -11 resets thresholds
    add(f"{tag}_elf", mols[tag], ["-11", "9", "2", "3", "P8"] + EXPORT_NB)
    add(f"{tag}_lol", mols[tag], ["-11", "10", "2", "3", "P8"] + EXPORT_NB)
    add(f"{tag}_lapl", mols[tag], ["-11", "3", "2", "3", "P8"] + EXPORT_NB)
add("H2O_orb", "H2O.fch", ["-11", "4", "5", "2", "3", "0", "-4", "4", "0"])
add("H2O_rdg", "H2O.fch", ["-11", "13", "2", "3", "0", "-4", "4", "0"])
add("H2O_vdw", "H2O.fch", ["-11", "25", "2", "3", "0", "-4", "4", "0"])
add("acet_bb", "acetic_acid.wfn", ["-1", "12", "2", "0", "2", "3", "0", "-4", "4", "0"])           # Barzilai-Borwein
add("acet_params", "acetic_acid.wfn", ["-1", "1", "80", "2", "0.8", "5", "0.05", "6", "1.2", "11", "0.3", "0",
                                        "2", "3", "0", "-4", "4", "0"])
add("H2O_start", "H2O.fch", ["1", "1", "0.1,0.2,0.3", "1", "0.5,0.5,0.5 A", "2", "1,2", "2", "3", "0",
                             "0", "-4", "4", "0"])
add("H2O_surf", "H2O.fch", ["2", "3", "P8", "10", "0", "o 4", "q", "0"])
add("H2O_cpdel", "H2O.fch", ["2", "3", "4", "-4", "2", "3", "0", "1", "0", "-4", "4", "0"])
add("H2O_measure", "H2O.fch", ["2", "3", "-9", "c1 c4", "a1 c4 a2", "c4 a1 a2 c5", "q"])
add("H2O_curv", "H2O.fch", ["2", "3", "21", "4", "1", "1,0,0", "21", "0.1,0.2,0.3", "1", "2", "1,2,3"])
add("benz_shannon", "benzene.fch", ["2", "3", "P8", "0", "20", "15,16,20,23,22,18", "q"])
add("PD_retain", "PhenolDimer.wfn", ["2", "3", "P8", "-5", "8", "1-13", "14-26", "y", "1", "9", "0", "0"])
add("acet_paramsrange", "acetic_acid.wfn", ["-1", "9", "0.2,0.5", "0", "2", "3", "0"])
add("acet_list", "acetic_acid.wfn", ["-1", "10", "1", "1-4", "0", "2", "3", "4", "0"])
add("PD_frag", "PhenolDimer.wfn", ["-1", "10", "2", "1-13", "14-26", "0", "3", "4", "0"])
add("H2O_cpprop1", "H2O.fch", ["2", "3", "7", "4", "7", "1"])

for name, (wfn, steps) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
print(len(cases), "cases")
