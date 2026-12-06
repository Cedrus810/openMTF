"""P4-R M3 (main menu 15, fuzzyana) reference cases.

Each case directory gets in.txt (stdin for the original), main.txt (wavefunction path relative to examples/) and, when
needed, links to atomwfn/ and atmrad/ (partition 2 / deformation density / Hirshfeld-I read them from the working
directory, as the original does). Case = 15 -> [settings] -> task -> [task input] -> 0 -> q.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cases")
cases = {}


def add(name, wfn, steps, links=()):
    cases[name] = (wfn, ["15"] + steps + ["0", "q"], links)


PART = {"becke": [], "hirsh": ["-1", "2"], "hstar": ["-1", "3"], "hi": ["-1", "4", "1"], "mbis": ["-1", "5", "1"]}
PLINK = {"hirsh": ("atomwfn",), "hi": ("atmrad",)}

# --- core tasks under Becke for several wavefunction types
mols = {"H2O": "H2O.fch", "benz": "benzene.fch", "O2": "O2.fch", "acet": "acetic_acid.wfn",
        "COBH3": "COBH3_CCSD.wfn", "Cl": "Cl_lanl2.wfx", "H2Om3": "H2O_m3ub3lyp.wfn"}
for tag, f in mols.items():
    add(f"{tag}_t1_rho", f, ["1", "1"])
    add(f"{tag}_t1_lapl", f, ["1", "3"])
    add(f"{tag}_t2", f, ["2", "1"])
    add(f"{tag}_t3", f, ["3"])
    add(f"{tag}_t4", f, ["4", "y"])
    add(f"{tag}_t8", f, ["8", "3", "y"])
add("H2O_t2_file", "H2O.fch", ["2", "2"])
add("H2O_t1_orb", "H2O.fch", ["1", "4", "3"])
add("H2O_t1_elf", "H2O.fch", ["1", "9"])
add("H2O_t1_esp", "H2O.fch", ["1", "12"])
add("H2O_t1_deform", "H2O.fch", ["1", "-2"], ("atomwfn",))
add("H2O_t9", "H2O.fch", ["9", "y"])
add("H2O_t11", "H2O.fch", ["11", "1,2,3", "q"])
add("O2_t33_1", "O2.fch", ["33", "1", "1"])
add("O2_t44", "O2.fch", ["44", "1", "2"])
add("H2Om3_t44", "H2O_m3ub3lyp.wfn", ["44", "1", "2,3"])
# --- benzene: aromaticity and fragment tasks
add("benz_t5", "benzene.fch", ["5", "1,2,3,4,5,6", "6,5,4,3,2,1", "q"])
add("benz_t6", "benzene.fch", ["6", "1,2,3,4,5,6", "q"])
add("benz_t6_ref", "benzene.fch", ["-4", "6,6,1.40", "q", "6", "1,2,3,4,5,6", "q"])
add("benz_t7", "benzene.fch", ["7", "17,20,21", "1,2,3,4,5,6", "q"])
add("benz_t9", "benzene.fch", ["9", "y"])
add("benz_t10", "benzene.fch", ["10", "1,2,3,4,5,6", "q"])
add("benz_t11", "benzene.fch", ["11", "1,2,3", "1,2,3,4", "1,2,3,4,5,6", "q"])
add("benz_t12_1", "benzene.fch", ["12", "1", "1-6"])
add("benz_t12_2", "benzene.fch", ["12", "2", "1-6"])
add("benz_t12_3", "benzene.fch", ["12", "3", "1-6"])
add("benz_t33_2", "benzene.fch", ["33", "2", "1-6", "7-12"])
add("benz_t44", "benzene.fch", ["44", "1-6", "7-12"])
add("benz_t1_sub", "benzene.fch", ["-5", "1-6", "1", "1"])
add("benz_t2_sub", "benzene.fch", ["-5", "1,2,7", "2", "1"])
# --- partitions
for p in ("hirsh", "hstar", "hi", "mbis"):
    for tag, f in (("H2O", "H2O.fch"), ("benz", "benzene.fch")):
        add(f"{tag}_{p}_t1_rho", f, PART[p] + ["1", "1"], PLINK.get(p, ()))
        add(f"{tag}_{p}_t2", f, PART[p] + ["2", "1"], PLINK.get(p, ()))
        add(f"{tag}_{p}_t4", f, PART[p] + ["4", "n"], PLINK.get(p, ()))
    add(f"O2_{p}_t4", "O2.fch", PART[p] + ["4", "n"], PLINK.get(p, ()))
add("H2O_hstar_t4_mol", "H2O.fch", ["-1", "3", "-6", "2", "4", "n"])
# --- Becke radii / iterations / AOM grid
for r in ("1", "2", "3", "4"):
    add(f"acet_rad{r}_t4", "acetic_acid.wfn", ["-2", r, "0", "4", "n"])
add("acet_rad2_t1", "acetic_acid.wfn", ["-2", "2", "0", "1", "1"])
add("acet_radman_t4", "acetic_acid.wfn", ["-2", "11", "8,0.70", "0", "4", "n"])
add("acet_iter1_t4", "acetic_acid.wfn", ["-3", "1", "4", "n"])
add("acet_iter5_t4", "acetic_acid.wfn", ["-3", "5", "4", "n"])
add("acet_iter5_t8", "acetic_acid.wfn", ["-3", "5", "8", "1", "n"])
add("H2O_molgrid_t4", "H2O.fch", ["-6", "2", "4", "n"])
add("O2_molgrid_t4", "O2.fch", ["-6", "2", "4", "n"])
add("H2O_molgrid_t3", "H2O.fch", ["-6", "2", "3"])
# --- 13: atomic volume / polarizability / C6 (free-atom wavefunctions shipped in examples/SiH4_C6)
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
add("SiH4_t13", "SiH4_C6/SiH4.fch", ["13", f"{EX}/SiH4_C6/H.wfn", f"{EX}/SiH4_C6/Si.wfn"])
add("SiH4_t13_sub", "SiH4_C6/SiH4.fch", ["-5", "1,2", "13", f"{EX}/SiH4_C6/H.wfn", f"{EX}/SiH4_C6/Si.wfn"])
add("SiH4_hstar_t13", "SiH4_C6/SiH4.fch", ["-1", "3", "13", f"{EX}/SiH4_C6/H.wfn", f"{EX}/SiH4_C6/Si.wfn"])

# --- 101 (intHirsh_molgrid) and the ispecial=2 tasks 99/102/103/104 (settings copy with ispecial=2 only)
add("H2O_t101_rho", "H2O.fch", ["101", "1"], ("atomwfn",))
add("H2O_t101_lapl", "H2O.fch", ["101", "3"], ("atomwfn",))
add("acet_t101_rho", "acetic_acid.wfn", ["101", "1"], ("atomwfn",))
SP2 = {}
for tag, f in (("H2O", "H2O.fch"), ("acet", "acetic_acid.wfn")):
    for t in ("99", "102", "103", "104"):
        add(f"sp2_{tag}_t{t}", f, [t], ("atomwfn",))
        SP2[f"sp2_{tag}_t{t}"] = True
add("sp2_H2O_t1_rho", "H2O.fch", ["1", "1"], ("atomwfn",))
SP2["sp2_H2O_t1_rho"] = True
SETTINGS_SP2 = os.path.join(os.path.dirname(OUT), "settings_ispecial2.ini")

for name, (wfn, steps, links) in cases.items():
    if name in SP2:
        os.makedirs(os.path.join(OUT, name), exist_ok=True)
        open(os.path.join(OUT, name, "settings.txt"), "w").write(SETTINGS_SP2 + "\n")
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
    for l in links:
        dst = os.path.join(d, l)
        if not os.path.lexists(dst):
            os.symlink(os.path.join(EX, l), dst)
print(len(cases), "cases")
