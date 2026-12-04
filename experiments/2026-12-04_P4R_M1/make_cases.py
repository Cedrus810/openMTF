"""P4-R M1 (main menu 13, procgriddata) reference cases: one directory per case with in.txt (stdin) and main.txt
(the grid file loaded as the main input file). run_ref.sh runs the original Multiwfn 2026.11.29 in each directory.
Every case ends by returning to the main menu (-1) and quitting (q). Cases that change the grid export it with 0 to
out.cub so that the modified data can be compared.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = os.path.join(HERE, "gen")
RHO, LAP, SK, SK2 = (os.path.join(G, f) for f in ("density.cub", "laplacian.cub", "skew.cub", "skew2.cub"))
EXPORT = ["0", "out.cub"]

cases = {}


def add(name, main, steps):
    cases[name] = (main, steps + ["-1", "q"])


# ---- orthogonal grid (benzene density, 59 x 63 x 36)
add("rho_00_export", RHO, EXPORT)
add("rho_01_allpoints", RHO, ["1"])
add("rho_02_xy", RHO, ["2", "0.52"])
add("rho_03_yz", RHO, ["3", "-1.2"])
add("rho_04_xz", RHO, ["4", "0.7"])
add("rho_05_avgxy", RHO, ["5", "-1.0 1.5"])
add("rho_06_avgyz", RHO, ["6", "-2 2"])
add("rho_07_avgxz", RHO, ["7", "-1.5 1.5"])
add("rho_08_atomplane", RHO, ["8", "1,2,7"])  # benzene is in the XY plane: original warns and returns
add("rho_09_proj_xy", RHO, ["9", "0,0,0", "1,0,0.5", "0,1,0.3", "0", "1"])
add("rho_09_noproj", RHO, ["9", "0,0,0", "1,0,0.5", "0,1,0.3", "0", "2"])
add("rho_09_steep", RHO, ["9", "0,0,0", "0,1,0", "0.1,0,1", "0.2", "1"])
add("rho_09_steep_ab_pos", RHO, ["9", "0,0,0", "0,1,0.2", "0.1,0,1", "0", "1"])
add("rho_09_steep_ab_neg", RHO, ["9", "0,0,0", "0,1,-0.2", "0.1,0,1", "0", "1"])
add("rho_10_range", RHO, ["10", "0.5,0.9"])
add("rho_10_same", RHO, ["10", "0.1,0.1"])
for op, val in ((1, "0.1"), (3, "0.25"), (5, "2.5"), (7, "5.2"), (9, "1.3")):
    add(f"rho_11_{op:02d}_const", RHO, ["11", str(op), val] + EXPORT)
for op in (2, 4, 6, 10, 11, 12, 19, 21, 22):
    add(f"rho_11_{op:02d}_file", RHO, ["11", str(op), LAP] + EXPORT)
add("rho_11_18_file", RHO, ["11", "18", LAP, "0.4"] + EXPORT)
for op in (13, 14, 15, 16, 17):
    add(f"rho_11_{op:02d}_func", RHO, ["11", str(op)] + EXPORT)
for var in "XYZ":
    add(f"rho_11_20_{var}", RHO, ["11", "20", var] + EXPORT)
add("rho_12_map", RHO, ["12", "0.05", "4", LAP])
add("rho_13_outside", RHO, ["13", "1.3", "100", "2", "1,3-5"] + EXPORT)
add("rho_13_inside", RHO, ["13", "-1.0", "-5", "2", "1-12"] + EXPORT)
add("rho_14_overlap", RHO, ["14", "1.5", "0", "2", "1,2", "3,7"] + EXPORT)
add("rho_15_setrange", RHO, ["15", "0.1,0.3", "9"] + EXPORT)
add("rho_16_scale_auto", RHO, ["16", "0,0", "0,255"] + EXPORT)
add("rho_16_scale", RHO, ["16", "0.01,0.5", "-1,1"] + EXPORT)
add("rho_17_all", RHO, ["17", "1"])
add("rho_17_rect", RHO, ["17", "2", "0.01,10", "1", "-3,3", "-3,3", "-2,2", "y"])
add("rho_17_cyl", RHO, ["17", "2", "", "2", "0,0,-1.5", "0,0,1.5", "2.1", "y"])
add("rho_17_sph", RHO, ["17", "2", "-1,0.2", "3", "1.0,0.5,-0.1", "2.5", "y"])
add("rho_18_z", RHO, ["18", "Z", "", "7", "8", "9", "11", "1", "0.3", "11", "3", "-1.0", "0"])
add("rho_18_x_sub", RHO, ["18", "X", "-2,2", "7", "8", "9", "0"])
add("rho_18_y", RHO, ["18", "Y", "a", "7", "8", "9", "11", "2", "2.2", "0"])
add("rho_19_nowrap", RHO, ["19", "0.4", "-0.3", "", "n"] + EXPORT)
add("rho_19_wrap", RHO, ["19", "0.4", "-0.3", "", "y"] + EXPORT)
add("rho_20_dup_grid", RHO, ["20", "2", "", "3", "n"] + EXPORT)
add("rho_20_dup_atoms", RHO, ["20", "2", "2", "", "y"] + EXPORT)

# ---- skewed grid (9 x 8 x 7, gridv2 skewed in XY)
add("sk_00_export", SK, EXPORT)
add("sk_01_allpoints", SK, ["1"])
add("sk_02_nonortho", SK, ["2", ""])  # error: only for orthogonal grid, press ENTER
add("sk_09_proj", SK, ["9", "0,0,0", "1,0,0.5", "0,1,0.3", "0", "1"])
add("sk_10_range", SK, ["10", "-0.2,0.3"])
add("sk_11_20_Y", SK, ["11", "20", "Y"] + EXPORT)
add("sk_11_02_file", SK, ["11", "2", os.path.join(G, "skew2.cub")] + EXPORT)
add("sk_11_inconsistent", SK, ["11", "2", RHO, ""])  # different grid: error, press ENTER
add("sk_12_map", SK, ["12", "0.2", "30", os.path.join(G, "skew2.cub")])
add("sk_13_outside", SK, ["13", "1.2", "7", "2", "1"] + EXPORT)
add("sk_17_all", SK, ["17", "1"])
add("sk_17_sph", SK, ["17", "2", "", "3", "0,0,0", "1.0", "y"])
add("sk_18_z", SK, ["18", "Z", "", "7", "8", "9", "0"])
add("sk_18_x_err", SK, ["18", "X", ""])  # grid vector 1 is not perpendicular to vector 2: error, press ENTER
add("sk_20_dup", SK, ["20", "", "2", "2", "n"] + EXPORT)

for name, (main, steps) in cases.items():
    d = os.path.join(HERE, "cases", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.txt"), "w") as f:
        f.write("13\n" + "\n".join(steps) + "\n")
    with open(os.path.join(d, "main.txt"), "w") as f:
        f.write(main + "\n")
print(len(cases), "cases")
