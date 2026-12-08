"""P6-R M5 step 4: basin analysis (main function 17) of periodic systems, in the P4-R M5 layout (compared with
experiments/2026-12-05_P4R_M5/run_cpp.py and cmp.py; pbc.txt marks a periodic case, lowval.txt a generation that asks
how to treat low-value attractors). usage: python3 make_basin.py OUT  (cases in OUT/basin/)"""
import os
import sys

OUT = os.path.join(os.path.abspath(sys.argv[1]), "basin")
INP = os.path.join(os.path.abspath(sys.argv[1]), "inputs")
cases = {}


def add(name, wfn, steps, lowval=None):
    cases[name] = (wfn, ["17"] + steps + ["-10", "q"], lowval)


INFO = ["-3", "y", "-45"]
EXP = ["-4", "1", "-4", "2", "-5", "a"]  # attractors.pdb / .pqr (CRYST1), basin.cub
# integration with a real-space function crashes the original for periodic systems (showprog(ifinish,nz-2) overflows,
# basin.f90:2001); the grid data in memory (0) are integrated instead
add("h2o1d_rho", INP + "/H2O_1d.fch", ["1", "1", "11", "-1,-4,-4", "0,8,8", "0.2"] + INFO + ["2", "0"] + EXP)
add("gra_rho", "graphene.fch", ["1", "1", "11", "0,0,-6", "0,0,12", "0.2"] + INFO + ["2", "0"] + EXP)
# benzene_box: the ring centre sits at the origin; with the grid starting there, the first ascent meets symmetry ties
# (gradients equal to 3e-16) and the greedy attractor clustering then depends on the discovery order. The grid origin
# is shifted off the symmetry elements.
add("bzbox_elf", INP + "/benzene_box.wfn", ["1", "9", "11", "0.11,0.07,0.05", "", "0.3"] + INFO + ["2", "0"] + EXP)
add("bzbox_rho", INP + "/benzene_box.wfn", ["1", "1", "11", "0.11,0.07,0.05", "", "0.3"] + INFO + ["2", "0"] + EXP)
for name, (wfn, steps, lowval) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
    open(os.path.join(d, "pbc.txt"), "w").write("1\n")
    if lowval:
        open(os.path.join(d, "lowval.txt"), "w").write(lowval + "\n")
    elif os.path.exists(os.path.join(d, "lowval.txt")):
        os.remove(os.path.join(d, "lowval.txt"))
print(len(cases), "cases")
