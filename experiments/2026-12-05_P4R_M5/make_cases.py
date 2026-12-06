"""P4-R M5 (main menu 17, basin analysis) reference cases. Case = 17 -> actions -> -10 -> q (or a P3 entry: 7 -> 14,
9 -> 12). Files written by the original (basinana.txt/.cub, LIDI.txt, BOM.txt, AOM.txt, multipole.txt, atom_moment.txt,
attractors.*, basin*.cub, orbcomp.txt, *.chg) stay in the case directory. Grids are low quality (0.2 Bohr) unless noted."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cases")
cases = {}


def add(name, wfn, steps, settings=None, main=None):
    cases[name] = (wfn, (main if main is not None else ["17"] + steps + ["-10"]) + ["q"], settings)


def gen(func, grid=("1",)):
    return ["1", func] + list(grid)


INFO = ["-3", "y", "-45"]                                     # attractors (+ sorted), basinana.txt/.cub
UNIFORM_AIM = ["2", "", "1", "3", "", "-1", "-2", "0", "4", "1", "y", "5", "1", "6", "1",
               "-4", "1", "-4", "2", "-4", "3", "-4", "4", "-5", "a", "-2", "a1 c2", "c1 a1 c2", "d1 a1", "q"]
mols = {"H2O": "H2O.fch", "benz": "benzene.fch", "acet": "acetic_acid.wfn", "O2": "O2.fch",
        "COBH3": "COBH3_CCSD.wfn", "C6H5Br": "C6H5Br.mwfn"}

# ---- AIM basins, uniform-grid analyses
for tag in ("H2O", "acet", "O2"):
    add(f"{tag}_rho", mols[tag], gen("1") + INFO + UNIFORM_AIM + ["11", "2", "-4", "-9", "1", "2", "0"])
add("O2_orbb", "O2.fch", gen("1") + ["11", "3b", "-1", "0"])
add("COBH3_rho", mols["COBH3"], gen("1") + INFO + ["2", "", "1", "4", "1", "y", "5", "1"])
add("benz_rho", mols["benz"], gen("1") + INFO + ["2", "", "1", "4", "1", "y"])
add("C6H5Br_rho", mols["C6H5Br"], gen("1") + INFO + ["2", "", "1", "7", "1", "1"])
# ---- generation methods (-1 -> 1) and the minima switch (-1 -> 2)
for m in ("1", "2"):
    add(f"H2O_m{m}", "H2O.fch", ["-1", "1", m, "0"] + gen("1") + INFO + ["2", "", "1"])
    add(f"acet_m{m}", "acetic_acid.wfn", ["-1", "1", m, "0"] + gen("1") + INFO)
add("H2O_rdg_min", "H2O.fch", ["-1", "2", "0"] + gen("13") + INFO)
# ---- mixed grids (7, 8) and mixed-grid LI/DI; 7 -> 2 refines and rewrites the basin labels
add("H2O_mix", "H2O.fch", gen("1") + ["7", "1", "1", "8", "y", "4", "2", "y", "7", "2", "1", "-45", "7", "3", "3"])
add("acet_mix", "acetic_acid.wfn", gen("1") + ["7", "2", "1", "-45", "4", "2", "y", "8", "y"])
add("O2_mix", "O2.fch", gen("1") + ["7", "1", "1", "4", "2", "y", "6", "2"])
# ---- ELF / LOL / Laplacian / ESP basins
for tag in ("H2O", "acet"):
    add(f"{tag}_elf", mols[tag], gen("9") + INFO + ["2", "1", "3", "-1", "0", "4", "y", "10", "0", "1-4", "1", "0.7", "2",
                                                   "0.01", "0", "1,2", "-1", "12", "11", "3", "0"])
add("benz_elf", "benzene.fch", gen("9") + INFO + ["12", "4", "y"])
add("H2O_lol", "H2O.fch", gen("10") + INFO + ["2", "1"])
add("H2O_lapl", "H2O.fch", gen("3") + INFO + ["2", "0"])
add("H2O_esp", "H2O.fch", gen("12") + INFO)
# ---- grid set-up modes
add("H2O_grid5", "H2O.fch", gen("1", ("5", "0.25")) + INFO + ["2", "", "1"])
add("H2O_grid6", "H2O.fch", gen("1", ("6", "40,45,42")) + ["-45"] + ["2", "", "1"])
add("H2O_grid7", "H2O.fch", gen("1", ("7", "-5,-6,-5", "0.25,0.25,0.25", "41,49,41")) + ["-45"] + ["2", "", "1"])
add("H2O_grid8", "H2O.fch", gen("1", ("8", "a1", "0.25", "10,11,10")) + ["-45"] + ["2", "", "1"])
add("acet_grid8", "acetic_acid.wfn", gen("1", ("8", "a1,a2", "0.25", "12,12,12")) + ["-45"])
add("H2O_ext1", "H2O.fch", gen("1", ("-10", "1", "4.5", "1")) + INFO + ["2", "", "1"])
add("H2O_ext2", "H2O.fch", gen("1", ("-10", "2", "1.8", "1")) + INFO + ["2", "", "1"])
add("H2O_ext3", "H2O.fch", gen("1", ("-10", "3", "2", "1")) + INFO + ["2", "", "1"])
add("H2O_medium", "H2O.fch", gen("1", ("2",)) + INFO + ["2", "", "1"])
# ---- clustering (-6), regeneration in one session, basin cubes (-5), external basins (9)
add("benz_clus", "benzene.fch", ["-6", "1", "1", "2", "3", "0"] + gen("9") + INFO + ["-6", "3", "1,2", "0", "-3", "y", "-45"])
add("H2O_regen", "H2O.fch", gen("1") + ["1", "1", "9", "1", "-45", "1", "n", "2", "-3", "y"])  # n: do not load basinana.*
add("H2O_load", "H2O.fch", gen("1") + ["-45", "1", "y", "-3", "y", "2", "", "1"])
add("H2O_cubes", "H2O.fch", gen("1") + ["-5", "1,2", "1", "-5", "2", "2", "-5", "3", "3", "-5", "1", "0",
                                        "-5", "c", "1,3", "0", "-5", "b", "1", "2,3"])
# -5 a writes the interior grid ((nx-2)*(ny-2)*(nz-2)), so option 9 always reports an inconsistent basin.cub (original)
add("H2O_extbasin", "H2O.fch", gen("9") + ["-5", "a", "1", "1", "1", "1", "9", ""])
# ---- grid data as the main input: a rho cube written by openMTF `grid` (inputs/H2O_rho.cub, same file for both sides);
# 1 -> 2 (grid data in memory); the function label is 0, so 2 -> 0 integrates the grid data
CUBE = "/home/kasuga/scratch/openMTF_p0/experiments/2026-12-05_P4R_M5/inputs/H2O_rho.cub"
add("H2O_cube", CUBE, ["1", "2", "-3", "y", "-45", "2", "0", "-4", "3"])
# B (2026-12-05): frozen high-precision H2O Laplacian field on the H2O_lapl grid, written by make_frozen_cube.py with 17
# significant digits (both sides read the same bits); labels, final boundary flags and per-basin integrals compared
add("H2O_lapl_frozen", "/home/kasuga/scratch/openMTF_p0/experiments/2026-12-05_P4R_M5/inputs/H2O_lapl_frozen.cub",
    ["1", "2", "-3", "y", "-45", "2", "0"])
# ---- P3 entries: AIM charges (7 -> 14), AIM DI (9 -> 12)
for tag in ("H2O", "acet", "O2"):
    add(f"{tag}_aimchg", mols[tag], [], main=["7", "14", "1", "y", "0"])
    add(f"{tag}_aimdi", mols[tag], [], main=["9", "12", "1", "0"])

for name, (wfn, steps, settings) in cases.items():
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "main.txt"), "w").write(wfn + "\n")
    if settings:
        open(os.path.join(d, "settings.txt"), "w").write(settings + "\n")
print(len(cases), "cases")
