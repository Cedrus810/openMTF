"""P4-R M2 (main menu 20) reference cases, part 1: funcvsfunc options 1/2/4/5 (NCI, promolecular NCI, IRI, DORI).
Each case: main menu 20 -> option -> setgrid 1 (low quality, aug3D = 1.5) -> post-processing steps -> 0 -> 0 -> q."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
cases = {}
def add(name, wfn, opt, post):
    cases[name] = (wfn, ["20", str(opt), "1"] + post + ["0", "0", "q"])
A = ["2", "3"]
for mol in ("PhenolDimer.wfn", "H2O.fch", "O2.fch"):
    tag = mol.split(".")[0]
    for opt, name in ((1, "nci"), (2, "ncipro"), (4, "iri"), (5, "dori")):
        add(f"{tag}_{name}_A", mol, opt, A)
add("PhenolDimer_nci_B", "PhenolDimer.wfn", 1, ["-2", "-0.02,0.02", "50", "3"])
add("PhenolDimer_nci_C", "PhenolDimer.wfn", 1, ["-3", "-0.01,0.01", "7", "8", "0.3,0.5"])
add("PhenolDimer_nci_R", "PhenolDimer.wfn", 1, ["-2", "-0.02,0.02", "50", "-4", "3"])
add("PhenolDimer_iri_D", "PhenolDimer.wfn", 4, ["9", "3"])
for name, (wfn, steps) in cases.items():
    d = os.path.join(HERE, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
print(len(cases), "cases")
