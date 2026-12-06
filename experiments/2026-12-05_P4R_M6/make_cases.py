"""P4-R M6 (main menu 12, quantitative molecular surface analysis) reference cases.
Case = 12 -> settings -> 0 (or 6) -> post-processing items -> -1 -> -1 -> q. Files written by the original stay in the
case directory. Inputs written by openMTF (same files for both sides): inputs/H2O.chg (atomic charges for mapped
function 3) and inputs/H2O_rho.cub (grid data for surface type 10)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cases")
INP = "/home/kasuga/scratch/openMTF_p0/experiments/2026-12-05_P4R_M6/inputs"
cases = {}


def add(name, wfn, settings, post, run="0"):
    cases[name] = (wfn, ["12"] + settings + [run] + post + ["-1", "-1", "q"])


ESP_FULL = ["1", "2", "7", "8", "9", "", "-50,50", "5", "3", "10", "1", "10", "g", "10", "0.1,0.2,0.3", "10", "f",
            "11", "y", "12", "1", "n", "14", "1", "1", "-0.03", "15", "16", "-2", "13", "6"]
add("H2O_esp", "H2O.fch", [], ESP_FULL)
add("H2O_esp_edit", "H2O.fch", [], ["66", "3", "d", "4", "-1,0.01", "18", "1", "1", "19", "2", "1", "1"])
add("acet_esp", "acetic_acid.wfn", [], ["1", "9", "", "-50,50", "5", "3", "11", "n", "12", "1-4", "n", "15", "14", "2", "1", "0.02"])
add("O2_esp", "O2.fch", [], ["1", "7", "11", "n"])
add("C6H5Br_esp", "C6H5Br.mwfn", [], ["1", "11", "n"])
add("benz_alie", "benzene.fch", ["2", "2"], ["1", "9", "", "0.3,0.8", "5", "1", "11", "n", "12", "1-6", "n", "7", "15"])
add("H2O_lea", "H2O.fch", ["2", "4"], ["1", "11", "n", "12", "1", "n", "7"])
add("H2O_leae", "H2O.fch", ["2", "-4"], ["1", "11", "n", "7"])
add("H2O_rho", "H2O.fch", ["2", "11"], ["1", "6", "100", "11", "n", "12", "2,3", "n", "7"])
add("H2O_sl2r", "H2O.fch", ["2", "12"], ["1", "7", "11", "n"])
add("H2O_edr", "H2O.fch", ["2", "5", "0.85"], ["1", "7"])
add("H2O_dr", "H2O.fch", ["2", "6", "2"], ["1", "7"])
add("H2O_chg", "H2O.fch", ["2", "3", INP + "/H2O.chg"], ["1", "7", "11", "n"])
add("H2O_noelim", "H2O.fch", ["4", "2", "0"], ["1", "7"])
add("H2O_nobisec", "H2O.fch", ["4", "3", "0", "0"], ["1"])
add("H2O_vdw", "H2O.fch", ["4", "1", "2.0", "0"], ["1"])
add("H2O_elimcrit", "H2O.fch", ["4", "2", "2", "0.05", "0"], ["1"])
add("H2O_spacing", "H2O.fch", ["3", "0.15"], ["1", "7"])
add("H2O_skip", "H2O.fch", [], ["7"], run="6")
add("H2O_iso", "H2O.fch", ["1", "1", "0.002"], ["1"])
add("H2O_elf", "H2O.fch", ["1", "2", "9", "0.8"], ["1", "7"])
add("H2O_cube", "H2O.fch", ["1", "10", INP + "/H2O_rho.cub", "0.01"], ["1", "7"])
add("PD_hirsh", "PhenolDimer.wfn", ["1", "5", "1-13"],
    ["1", "7", "20", "0", "4", "5", "-1", "1", "", "O", "0", "-1", "3", "-1"])
add("PD_dnorm", "PhenolDimer.wfn", ["1", "5", "1-13", "2", "22"], ["1", "7", "20", "0", "-1", "-1"])
add("PD_di", "PhenolDimer.wfn", ["1", "5", "1-13", "2", "20"], ["7"])
add("PD_becke", "PhenolDimer.wfn", ["1", "6", "1-13"], ["1", "7", "20", "3", "-1"])

for name, (wfn, steps) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
print(len(cases), "cases")
