"""P4-R M2 part 2: IGM (10), mIGM (-10), IGMH (11). Steps after the post-processing menu: 0 (exit IGM), 0 (menu 20), q.
Post-processing 6 asks for the calcatmpairdg grid and then 'output atmdg.pdb? (y/n)'."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
cases = {}
def add(name, wfn, steps):
    cases[name] = (wfn, ["20"] + steps + ["0", "0", "q"])
PD = "PhenolDimer.wfn"
F2 = ["2", "1-13", "c"]
add("igmPD_igm_A", PD, ["10"] + F2 + ["1", "1", "2", "3", "6", "1", "y"])
add("igmPD_igmpro_A", PD, ["10"] + F2 + ["2", "1", "2", "3"])
add("igmPD_migm_A", PD, ["-10"] + F2 + ["1", "1", "2", "3", "6", "2", "y"])
add("igmPD_igmh_A", PD, ["11"] + F2 + ["1", "2", "3", "6", "2", "y"])
add("igmPD_igmh_B", PD, ["11"] + F2 + ["1", "5", "-0.12,0.08", "7", "-0.04,-0.025", "0", "8", "-0.05,0.01", "0.5", "3", "2"])
add("igmPD_igm_3frag", PD, ["10", "3", "1-6", "7-13", "c", "1", "1", "6", "2,3", "1", "n", "2"])
add("igmH2O_igmh_A", "H2O.fch", ["11", "3", "1", "2", "3", "1", "2", "3", "6", "1,3", "2", "y"])
add("igmH2O_igm_a", "H2O.fch", ["10", "1", "a", "2", "1", "2", "3"])
add("igmO2_igmh_A", "O2.fch", ["11", "2", "1", "2", "1", "2", "3", "6", "2", "y"])
add("igmO2_migm_A", "O2.fch", ["-10", "2", "1", "2", "2", "1", "2", "3"])
for name, (wfn, steps) in cases.items():
    d = os.path.join(HERE, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
print(len(cases), "cases")
