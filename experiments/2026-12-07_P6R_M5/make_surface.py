"""P6-R M5 step 4: quantitative molecular surface analysis (main function 12) of periodic systems, in the P4-R M6 layout
(compared with experiments/2026-12-05_P4R_M6/run_cpp.py and cmp.py). The default mapped function (ESP) is refused for
periodic systems (case err_surf_esp in make_cases.py). usage: python3 make_surface.py OUT  (cases in OUT/surface/)"""
import os
import sys

OUT = os.path.join(os.path.abspath(sys.argv[1]), "surface")
INP = os.path.join(os.path.abspath(sys.argv[1]), "inputs")
cases = {}


def add(name, wfn, settings, post, run="0"):
    cases[name] = (wfn, ["12"] + settings + [run] + post + ["-1", "-1", "q"])


add("h2o1d_alie", INP + "/H2O_1d.fch", ["2", "2"], ["1", "9", "", "0.3,0.8", "5", "1", "11", "n", "7"])
add("bzbox_rho", INP + "/benzene_box.wfn", ["2", "11"], ["1", "6", "100", "11", "n", "12", "1-6", "n", "7"])
add("gra_sl2r", "graphene.fch", ["2", "12"], ["1", "7", "11", "n"])
add("bzbox_hirsh", INP + "/benzene_box.wfn", ["1", "5", "1-6", "2", "11"], ["1", "7", "20", "0", "4", "5", "-1", "-1"])
for name, (wfn, steps) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
print(len(cases), "cases")
