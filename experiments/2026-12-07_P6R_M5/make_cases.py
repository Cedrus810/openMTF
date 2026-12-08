"""P6-R M5 cases (periodic systems). Uses the M1 harness:
  python3 make_inputs.py OUT ; python3 make_cases.py OUT
  ls -d OUT/cases/<prefix>* | xargs -P 16 -I{} bash ../2026-12-05_P6R_M1/run_ref.sh {}
  python3 ../2026-12-05_P6R_M1/run_cpp.py OUT <CLI> [--only ...]"""
import os
import shutil
import sys

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
INP = os.path.join(OUT, "inputs")


def case(name, inp, keys, cpp_args, files=(), block=None, cmd="modwfn", expect_error=None):
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    for f in ("block.txt", "files.txt", "expect_error.txt"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(keys) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(cpp_args) + "\n")
    open(os.path.join(d, "cmd.txt"), "w").write(cmd + "\n")
    if files:
        open(os.path.join(d, "files.txt"), "w").write("\n".join(files) + "\n")
    if block:
        open(os.path.join(d, "block.txt"), "w").write("\n".join(block) + "\n")
    if expect_error:
        open(os.path.join(d, "expect_error.txt"), "w").write(expect_error + "\n")


W = {"gra_fch": "graphene.fch", "gra_wfn": INP + "/graphene.wfn", "gra_molden": INP + "/graphene.molden",
     "gra_mwfn": INP + "/graphene.mwfn", "bzbox_wfn": INP + "/benzene_box.wfn", "h2o1d_fch": INP + "/H2O_1d.fch"}

# ---- step 1: point reports (main function 1)
PTS = {"gra": ["0.3,0.2,0.1", "-1.1,3.9,0.6", "4.7,-0.2,-1.2"], "bzbox": ["0.5,0.4,0.3", "13.9,-0.5,1.0"], "h2o1d": ["0.1,0.2,0.3", "5.8,1.4,-1.1"]}
n = 0
for k, f in W.items():
    for i, p in enumerate(PTS[k.split("_")[0]]):
        case(f"pt_{k}_{i}", f, ["1", p, "1", "q", "q"], ["--xyz"] + p.split(","), cmd="point-report",
             block=[" Density of all electrons", "Calculate properties at a point", "", " Density of all electrons"])
        n += 1
print(n, "point cases")

# ---- step 1: grids (main function 5, periodic setgrid options 1-4 and 9)
CUB = {1: "density.cub", 3: "laplacian.cub", 9: "ELF.cub", 13: "RDG.cub", 14: "RDGprodens.cub", 22: "Delta_g.cub"}
GBLK = [" Coordinate of origin", "Post-processing menu", "Progress|Note:|Constructing|Calculation of grid data took|<blank>",
        " Coordinate of origin"]
n = 0
for k, f in W.items():
    sysn = k.split("_")[0]
    funcs = [1, 3, 9, 13, 14, 22] if k in ("gra_fch", "bzbox_wfn") else [1]
    for fn in funcs:
        case(f"gr_{k}_f{fn}_o1", f, ["5", str(fn), "1", "2", "0", "q"], ["--func", str(fn), "--quality", "low", "--cube", CUB[fn]],
             files=[CUB[fn]], cmd="grid", block=GBLK)
        n += 1
    if sysn == "gra":
        case(f"gr_{k}_f1_o9", f, ["5", "1", "9", "0,0,-3", "0,0,6", "0.2", "2", "0", "q"],
             ["--func", "1", "--origin", "0,0,-3", "--lengths", "0,0,6", "--spacing", "0.2", "--cube", "density.cub"],
             files=["density.cub"], cmd="grid", block=GBLK)
        n += 1
    if k == "gra_fch":
        case(f"gr_{k}_f1_o4", f, ["5", "1", "4", "0.3", "2", "0", "q"], ["--func", "1", "--spacing", "0.3", "--cube", "density.cub"],
             files=["density.cub"], cmd="grid", block=GBLK)
        case(f"gr_{k}_f1_o2", f, ["5", "1", "2", "2", "0", "q"], ["--func", "1", "--quality", "medium", "--cube", "density.cub"],
             files=["density.cub"], cmd="grid", block=GBLK)
        n += 2
    if k == "h2o1d_fch":
        case(f"gr_{k}_f1_o9", f, ["5", "1", "9", "-2,-3,-3", "0,6,6", "0.25", "2", "0", "q"],
             ["--func", "1", "--origin", "-2,-3,-3", "--lengths", "0,6,6", "--spacing", "0.25", "--cube", "density.cub"],
             files=["density.cub"], cmd="grid", block=GBLK)
        n += 1
print(n, "grid cases")

# ---- step 1: lines (main function 3) and planes (main function 4)
n = 0
for k, f in W.items():
    case(f"ln_{k}", f, ["3", "1", "1", "1,2", "2", "0", "q"], ["--func", "1", "--atoms", "1,2", "--out", "line.txt"],
         files=["line.txt"], cmd="line")
    n += 1
case("ln_gra_fch_pts", "graphene.fch", ["3", "1", "2", "-3,-1,0.5,6,7,0.5", "2", "0", "q"],
     ["--func", "1", "--points", " -3,-1,0.5,6,7,0.5", "--out", "line.txt"], files=["line.txt"], cmd="line")
case("ln_gra_fch_f9", "graphene.fch", ["3", "9", "1", "1,2", "2", "0", "q"], ["--func", "9", "--atoms", "1,2", "--out", "line.txt"],
     files=["line.txt"], cmd="line")
n += 2
case("pl_gra_fch_t5", "graphene.fch", ["4", "1", "1", "100,100", "5", "0,0,0.3", "4.6,0,0.3", "-2.3,4,0.3", "-6", "-5", "q"],
     ["--func", "1", "--n", "100,100", "--points", "0,0,0.3;4.6,0,0.3;-2.3,4,0.3", "--out", "plane.txt"], files=["plane.txt"], cmd="plane")
case("pl_gra_fch_t1", "graphene.fch", ["4", "1", "1", "80,90", "1", "0.4", "-6", "-5", "q"],
     ["--func", "1", "--n", "80,90", "--axis", "xy", "--at", "0.4", "--out", "plane.txt"], files=["plane.txt"], cmd="plane")
case("pl_bzbox_wfn_t5", INP + "/benzene_box.wfn", ["4", "1", "1", "60,60", "5", "0,0,0", "14,0,0", "0,15,0", "-6", "-5", "q"],
     ["--func", "1", "--n", "60,60", "--points", "0,0,0;14,0,0;0,15,0", "--out", "plane.txt"], files=["plane.txt"], cmd="plane")
n += 3
print(n, "line/plane cases")

# ---- step 1: writers of a periodic wavefunction (cell written; read back by the gra_* cases above)
case("ow_gra_fch", "graphene.fch", ["6", "0", "-1", "q"], ["--write-wfn", "new.wfn"], files=["new.wfn"])
case("of_gra_fch", "graphene.fch", ["100", "2", "7", "new.fch", "0", "q"], ["--write-fch", "new.fch"], files=["new.fch"])
case("om_gra_fch", "graphene.fch", ["100", "2", "32", "new.mwfn", "0", "0", "q"], ["--write-mwfn", "new.mwfn;0"], files=["new.mwfn"])
case("ow_bzbox_wfn", INP + "/benzene_box.wfn", ["6", "0", "-1", "q"], ["--write-wfn", "new.wfn"], files=["new.wfn"])
print(4, "writer cases")

# ---- step 1: ESP of periodic systems (doinitlibreta prints the error; the original then continues "may crash")
case("err_gra_fch_esp_grid", "graphene.fch", ["5", "12", "1", "", "2", "0", "q"], ["--func", "12", "--quality", "low"], cmd="grid",
     expect_error="Evaluation of ESP does not support periodic systems")

# ---- step 1: structure-only periodic files (promolecular density summed over the image cells)
for st in ("Urea.cif", "COF_PBC.mol2"):
    k = st.split(".")[0]
    case(f"pt_{k}", st, ["1", "0.3,0.2,0.1", "1", "q", "q"], ["--xyz", "0.3", "0.2", "0.1"], cmd="point-report",
         block=[" Density of electrons", "Calculate properties at a point", "", " Density of electrons"])
    case(f"gr_{k}_f1_o1", st, ["5", "1", "1", "2", "0", "q"], ["--func", "1", "--quality", "low", "--cube", "density.cub"],
         files=["density.cub"], cmd="grid", block=GBLK)

# ---- step 2: analyses based on the periodic overlap matrix (ask_Sbas_PBC -> genSbas, k = 0)
S2 = {"gra_fch": ("graphene.fch", 6), "h2o1d_fch": (INP + "/H2O_1d.fch", 5), "gra_mwfn": (INP + "/graphene.mwfn", 6)}
for k, (f, homo) in S2.items():
    case(f"c5_{k}", f, ["7", "5", "1", "n", "0", "0", "q"], ["--method", "5"], cmd="charge",
         block=[" Population of basis functions:", "If outputting atom coordinates", "<blank>"])
    case(f"c6_{k}", f, ["7", "6", "", "n", "0", "q"], ["--method", "6"], cmd="charge",
         block=[" Population of basis functions:", "If outputting atom coordinates", "<blank>"])
    for m in (7, 8, 9):
        case(f"c{m}_{k}", f, ["7", str(m), "n", "0", "q"], ["--method", str(m)], cmd="charge",
             block=[" Atom     1(", "If outputting atom coordinates", "<blank>"])
    # 8 -> 1/2/3 and 9 -> 1-6: their screen text is not in the original's format (P3 compares them through --json);
    # see make_p3root.py (tools/parity/p3_m1_parity.py on a mini refroot)
    case(f"om2_{k}", f, ["100", "2", "32", "new.mwfn", "2", "0", "q"], ["--write-mwfn", "new.mwfn;2"], files=["new.mwfn"])

# ---- step 2: main function 19, Pipek-Mezey (Mulliken / Lowdin) with the periodic overlap matrix
B19 = [" Localizing", " Exporting localized orbitals", "<blank>|took up wall clock|Calculating intermediate|Progress|Generating overlap",
       " Localizing", "skip_ours"]
for k, f in (("gra_fch", "graphene.fch"), ("h2o1d_fch", INP + "/H2O_1d.fch")):
    case(f"l19_pm_{k}", f, ["19", "1", "q"], ["--orbloc", "isel=1"], files=["new.fch"], block=B19)
    if k != "gra_fch":  # graphene: S (images +-1) has a negative eigenvalue; the original iterates on NaN, openMTF stops
        case(f"l19_lowdin_{k}", f, ["19", "-6", "2", "1", "q"], ["--orbloc", "isel=1;method=2"], files=["new.fch"], block=B19)

# ---- step 2: menu 6 / 1000 items that use the periodic overlap matrix
MAINMENU = '"q": Exit program gracefully'
for k, f in (("gra_fch", "graphene.fch"), ("h2o1d_fch", INP + "/H2O_1d.fch")):
    case(f"v71_{k}", f, ["6", "7", "1", "2", "-1", "q"], ["--intmat", "1;intmat.txt"], files=["intmat.txt"])
    case(f"f0gen_{k}", f, ["6", "7", "0", "2", "1", "-1", "q"], ["--fock", "gen;intmat.txt"], files=["intmat.txt"])
    for t in ("2", "3"):
        case(f"o10100_{t}_{k}", f, ["1000", "100", t, "", "q"], ["--sanity", t],
             block=["AFTER:3 Check Tr(P*S)", MAINMENU, "<blank>|Press ENTER button to continue|Generating overlap|Progress|Calculation took up"])
case("o10100_1_gra_fch", "graphene.fch", ["1000", "100", "1", "", "q"], ["--sanity", "1"],
     block=["AFTER:3 Check Tr(P*S)", MAINMENU, "<blank>|Press ENTER button to continue"])

# ---- step 3: free regions and free volume (26 -> 11 = 300 -> 1, freeregion)
FBLK = [" Coordinate of origin", "Post-processing menu", "Progress|<blank>|took up time"]
FR = {  # name: (file, menu keys before "1", grid keys, post keys, --free-region spec, files)
    "fr_urea_def": ("Urea.cif", [], ["", "", ""], ["2", "4"], "", ["free_prim.cub", "free_smooth.cub"]),
    "fr_urea_gauss": ("Urea.cif", ["4", "1", "1.8", "6", "1.2", "5"], ["0.5,0.5,0.5", "4,4,4", "0.3"], ["2", "4"],
                      "method=1;fwhm=1.8;scale=1.2;close=0;org=0.5,0.5,0.5;len=4,4,4;spc=0.3", ["free_prim.cub", "free_smooth.cub"]),
    "fr_urea_becke_nopbc": ("Urea.cif", ["2", "4", "2", "2"], ["", "", "0.3"], ["2", "4"], "pbc=0;method=2;becke=2;spc=0.3",
                            ["free_prim.cub", "free_smooth.cub"]),
    "fr_urea_nosmooth": ("Urea.cif", ["3"], ["-1,-1,-1", "", "0.2"], ["2"], "smooth=0;org=-1,-1,-1;spc=0.2", ["free_prim.cub"]),
    "fr_zeolite": ("zeolite.cif", [], ["", "", "0.6"], ["2", "4"], "spc=0.6", ["free_prim.cub", "free_smooth.cub"]),
    "fr_cof_mol2": ("COF_PBC.mol2", ["4", "3", "0.5"], ["", "", "0.5"], ["2", "4"], "erf=0.5;spc=0.5", ["free_prim.cub", "free_smooth.cub"]),
}
for name, (f, pre, grid, post, spec, fl) in FR.items():
    case(name, f, ["26", "11"] + pre + ["1"] + grid + post + ["0", "0", "0", "q"], ["--free-region", spec], files=fl, cmd="geom", block=FBLK)

# ---- step 3: cavity diameter (26 -> 15, shortcut "cav"; nearest images for periodic systems)
CBLK = [" X/Y/Z of", "draw sphere {", "<blank>"]
CAV = {  # name: (file, keys after the atom list, --cavity spec)
    "cav_C60_adj1": ("C60.xyz", ["1", "1"], "cen=1;adjust=1"),
    "cav_C60_adj0": ("C60.xyz", ["2", "0.1,0.2,0.3", "0"], "cen=2;pt=0.1,0.2,0.3;adjust=0"),
    "cav_zeolite_cell": ("zeolite.cif", ["3", "1"], "cen=3;adjust=1"),
    "cav_zeolite_fract_xy": ("zeolite.cif", ["4", "0.25,0.3,0.5", "5"], "cen=4;pt=0.25,0.3,0.5;adjust=5"),
    "cav_urea_cell": ("Urea.cif", ["3", "1"], "cen=3;adjust=1"),
    "cav_cof_cell_z": ("COF_PBC.mol2", ["3", "4"], "cen=3;adjust=4"),
}
for name, (f, keys, spec) in CAV.items():
    case(name, f, ["26", "15", ""] + keys + ["0", "q"], ["--cavity", spec], cmd="geom", block=CBLK)
case("cav_urea_sel_shortcut", "Urea.cif", ["cav", "1-4", "1", "1", "q"], ["--cavity", "atoms=1-4;cen=1;adjust=1"], cmd="geom", block=CBLK)

# ---- step 3: 26 -> 10 surface distance map of periodic systems (promolecular / electron density summed over images)
DM = {
    "dm_urea_cif_promol": ("Urea.cif", ["4", "40", "5", "30", "6", "0.1"], "nx=40;ny=30;zstep=0.1"),
    "dm_cof_promol": ("COF_PBC.mol2", ["1", "1", "0.02", "4", "40", "5", "40", "6", "0.1"], "iso=0.02;nx=40;ny=40;zstep=0.1"),
    "dm_graphene_rho": ("graphene.fch", ["1", "2", "0.01", "4", "30", "5", "30", "6", "0.05"], "surf=2;iso=0.01;nx=30;ny=30;zstep=0.05"),
}
DSK = "<blank>|<dropmid:Surface distance projection map>|-1 Return|0 Start calculation|9 Set number of contour lines|Progress:"
for name, (inp, keys, spec) in DM.items():
    case(name, inp, ["26", "10"] + keys + ["0", "-2", "-1", "-1", "0", "q"], ["--distmap", spec], files=["distmap.txt"], cmd="geom",
         block=["  ====================== Surface distance projection map", " Calculation took up wall clock", DSK,
                "  ====================== Surface distance projection map"])

# ---- step 4: EEM (17), QEq / EQEq (24) of periodic systems (3D Ewald, 2D corrected Ewald, 1D lattice sum)
EBLK = [" Calculating...", "If outputting atom coordinates", "<blank>"]
QSK = "|".join(["<blank>", "-1 Return", "Set net charge of system", "Start QEq calculation", "Choose QEq implementation",
                "Start EQEq calculation", "Select QEq implementation", "Original QEq (Rappe", "QEq^HF (Rappe", "=OldQEq (Rappe",
                "Charge Equilibration (QEq / EQEq)", "q style)"])
QBLK = ["AFTER:Citation of EQEq method", "If outputting atom coordinates", QSK]
EMP = {  # name: (file, keys after "7", cpp args, block, chg stem)
    "eem_urea": ("Urea.cif", ["17", "g", "0", "y", "-1"], ["--method", "17"], EBLK, "Urea"),
    "eem_zeolite": ("zeolite.cif", ["17", "g", "0", "y", "-1"], ["--method", "17"], EBLK, "zeolite"),
    "eem_cof_mol2": ("COF_PBC.mol2", ["17", "0", "y", "-1"], ["--method", "17"], EBLK, "COF_PBC"),
    "eem_graphene": ("graphene.fch", ["17", "g", "0", "y", "-1"], ["--method", "17"], EBLK, "graphene"),
    "eem_h2o1d": (INP + "/H2O_1d.fch", ["17", "g", "0", "y", "-1"], ["--method", "17"], EBLK, "H2O_1d"),
    "qeq1_urea": ("Urea.cif", ["24", "1", "y", "-1"], ["--method", "24"], QBLK, "Urea"),
    "qeq3_urea": ("Urea.cif", ["24", "2", "3", "1", "y", "-1"], ["--method", "24", "--qeq-variant", "3"], QBLK, "Urea"),
    "eqeq_urea": ("Urea.cif", ["24", "3", "y", "-1"], ["--method", "24", "--eqeq"], QBLK, "Urea"),
    "qeq1_zeolite": ("zeolite.cif", ["24", "1", "y", "-1"], ["--method", "24"], QBLK, "zeolite"),
    "qeq1_graphene": ("graphene.fch", ["24", "1", "y", "-1"], ["--method", "24"], QBLK, "graphene"),
    "eqeq_graphene": ("graphene.fch", ["24", "3", "y", "-1"], ["--method", "24", "--eqeq"], QBLK, "graphene"),
    "qeq1_h2o1d": (INP + "/H2O_1d.fch", ["24", "1", "y", "-1"], ["--method", "24"], QBLK, "H2O_1d"),
    "eqeq_h2o1d": (INP + "/H2O_1d.fch", ["24", "3", "y", "-1"], ["--method", "24", "--eqeq"], QBLK, "H2O_1d"),
    "qeq1_cof_mol2": ("COF_PBC.mol2", ["24", "1", "y", "-1"], ["--method", "24"], QBLK, "COF_PBC"),
}
DIMS = {"Urea": 3, "zeolite": 3, "COF_PBC": 3, "graphene": 2, "H2O_1d": 1}
for name, (f, keys, args, blk, stem) in EMP.items():
    if blk is QBLK:
        blk = QBLK + [f" {DIMS[stem]}D periodic boundary"]
    if name == "eem_zeolite":  # no EEM parameter for Si in the default set: both report it
        case(name, f, ["7"] + keys + ["0", "q"], args, cmd="charge", expect_error="is unavailable!")
        continue
    case(name, f, ["7"] + keys + ["0", "q"], args + ["--chg", "cpp.chg"], files=[f"cpp.chg={stem}.chg"], cmd="charge", block=blk)
for name, f, stem in (("gas_urea", "Urea.cif", "Urea"), ("gas_cof_mol2", "COF_PBC.mol2", "COF_PBC"), ("gas_graphene", "graphene.fch", "graphene")):
    case(name, f, ["7", "19", "y", "0", "q"], ["--method", "19", "--chg", "cpp.chg"], files=[f"cpp.chg={stem}.chg"], cmd="charge",
         block=[" Generating bonding relationship", "If outputting atom coordinates", "<blank>"])

# ---- step 4: Hirshfeld (1), CM5 (16 / -16) of periodic wavefunctions: spacecharge_evengrid (uniform grid along the cell)
HSK = "<blank>|Progress|Note:|Constructing|Calculation of grid data took|Calculation took up|Choose integration algorithm|Evenly distributed|Atomic center grids|NOTE: For periodic|If directly pressing|Now input grid spacing|The smaller the spacing|will be used|automatically slightly altered|Coordinate of|Grid vector|Number of points"
for name, f, keys, args, stem in (
        ("hir_graphene", "graphene.fch", ["1", "", ""], ["--method", "1"], "graphene"),
        ("hir_graphene_spc", "graphene.fch", ["1", "1", "0.3"], ["--method", "1", "--pbc-spacing", "0.3"], "graphene"),
        ("cm5_graphene", "graphene.fch", ["16", "", ""], ["--method", "16"], "graphene"),
        ("cm5s_graphene", "graphene.fch", ["-16", "", "0.3"], ["--method", "-16", "--pbc-spacing", "0.3"], "graphene"),
        ("hir_h2o1d", INP + "/H2O_1d.fch", ["1", "", "0.3"], ["--method", "1", "--pbc-spacing", "0.3"], "H2O_1d"),
        ("cm5_h2o1d", INP + "/H2O_1d.fch", ["16", "", "0.3"], ["--method", "16", "--pbc-spacing", "0.3"], "H2O_1d"),
        ("hir_bzbox", INP + "/benzene_box.wfn", ["1", "", "0.4"], ["--method", "1", "--pbc-spacing", "0.4"], "benzene_box")):
    case(name, f, ["7"] + keys + ["y", "0", "q"], args + ["--chg", "cpp.chg"], files=[f"cpp.chg={stem}.chg"], cmd="charge",
         block=["AFTER:24 Charge Equilibration (QEq) and EQEq", "If outputting atom coordinates", HSK])
for m in ("2", "10", "11", "12", "13", "18"):
    case(f"err_chg{m}_graphene", "graphene.fch", ["7", m, "", "0", "q"], ["--method", m], cmd="charge",
         expect_error="This method currently does not support periodic wavefunction!")

# ---- step 4: fuzzy atomic space (15) of periodic systems: Hirshfeld partition on the uniform grid (intatmspace_evengrid)
FSK = "<blank>|Progress|Note:|Constructing|Calculation of grid data took|Calculation totally took|Now input grid spacing|The smaller the spacing|will be used|automatically slightly altered|Coordinate of|Grid vector|Number of points|Press ENTER"
for name, f, keys, args in (
        ("fz1_rho_graphene", "graphene.fch", ["1", "1", "", ""], ["--task", "1", "--func", "1"]),
        ("fz1_lapl_graphene", "graphene.fch", ["1", "3", "", "0.3"], ["--task", "1", "--func", "3", "--pbc-spacing", "0.3"]),
        ("fz1_rho_h2o1d", INP + "/H2O_1d.fch", ["1", "1", "", "0.25"], ["--task", "1", "--func", "1", "--pbc-spacing", "0.25"]),
        ("fz1_rho_bzbox", INP + "/benzene_box.wfn", ["1", "1", "", "0.4"], ["--task", "1", "--func", "1", "--pbc-spacing", "0.4"])):
    case(name, f, ["15"] + keys + ["0", "q"], args, cmd="fuzzy",
         block=["AFTER:Calculating atomic contributions...", "Fuzzy atomic space analysis", FSK, "   Atomic space"])

# ---- step 4: AOM-based tasks of 15 and the fuzzy bond order (9 -> 7) of periodic systems: AOMFOM_evengrid
ASK = ("<blank>|Progress|Now input grid spacing|The smaller the spacing|If directly pressing|Note: The grid spacing|Constructing|"
       "totally took|If also outputting|Input |Select the way|Calculate and export|s directly specified|with any atom in fragment 1|"
       "Note: If an atom not in fragment 1|in fragment 1 larger than|  in fragment 2|Calculation took up")
GF, HF, BF = "graphene.fch", INP + "/H2O_1d.fch", INP + "/benzene_box.wfn"
for name, f, keys, args, files in (
        ("fza3_graphene", GF, ["3", "", ""], ["--task", "3"], ["AOM.txt"]),
        ("fza33_graphene", GF, ["33", "", "2", "1", "2", ""], ["--task", "33", "--frag1", "1", "--frag2", "2"], ["FOM.txt"]),
        ("fza33m1_graphene", GF, ["33", "", "1", "1", ""], ["--task", "33", "--frag1", "1"], ["FOM.txt"]),
        ("fza33m3_h2o1d", HF, ["33", "", "3", "1", "0.1", "0.3"], ["--task", "33", "--frag1", "1", "--fom-mayer", "0.1", "--pbc-spacing", "0.3"], ["FOM.txt"]),
        ("fza4_graphene", GF, ["4", "", "", "y"], ["--task", "4"], ["LIDI.txt"]),
        ("fza4_h2o1d", HF, ["4", "", "0.3", "y"], ["--task", "4", "--pbc-spacing", "0.3"], ["LIDI.txt"]),
        ("fza4_bzbox", BF, ["4", "", "0.4", "y"], ["--task", "4", "--pbc-spacing", "0.4"], ["LIDI.txt"]),
        ("fza44_h2o1d", HF, ["44", "1", "2,3", "", "0.3"], ["--task", "44", "--frag1", "1", "--frag2", "2,3", "--pbc-spacing", "0.3"], []),
        ("fza44_bzbox", BF, ["44", "1-6", "7-12", "", "0.4"], ["--task", "44", "--frag1", "1-6", "--frag2", "7-12", "--pbc-spacing", "0.4"], []),
        ("fza5_bzbox", BF, ["5", "", "0.4", "1,2,3,4,5,6", "q"], ["--task", "5", "--ring", "1,2,3,4,5,6", "--pbc-spacing", "0.4"], []),
        ("fza6_bzbox", BF, ["6", "", "0.4", "1,2,3,4,5,6", "q"], ["--task", "6", "--ring", "1,2,3,4,5,6", "--pbc-spacing", "0.4"], []),
        ("fza7_bzbox", BF, ["7", "", "0.4", "17,20,21", "1,2,3,4,5,6", "q"], ["--task", "7", "--orbitals", "17,20,21", "--ring", "1,2,3,4,5,6", "--pbc-spacing", "0.4"], []),
        ("fza9_graphene", GF, ["9", "", "", "y"], ["--task", "9"], ["CLRK.txt"]),
        ):
    last = " 7 Calculate FLU-pi" if f == BF else " 10 Calculate PLR (Para linear response index)"  # .wfn: no 9/10 (no CObasa)
    case(name, f, ["15"] + keys + ["0", "q"], args, files=files, cmd="fuzzy", block=["AFTER:" + last, "Fuzzy atomic space analysis", ASK])
for name, f, keys, args in (
        ("fbo_graphene", GF, ["", ""], []),
        ("fbo_h2o1d", HF, ["", "0.3"], ["--pbc-spacing", "0.3"]),
        ("fbo_bzbox", BF, ["", "0.5"], ["--pbc-spacing", "0.5"])):
    case(name, f, ["9", "7"] + keys + ["y", "0", "q"], ["--method", "7", "--out", "bndmat.txt"] + args, cmd="bondorder",
         files=["bndmat.txt"], block=[" Note: The fuzzy bond order will be calculated", "If outputting bond order matrix", ASK])
case("err_lbo_graphene", GF, ["9", "8", "", "0", "q"], ["--method", "8"], cmd="bondorder",
     expect_error="This function does not support periodic systems currently!")
case("aomcmd_graphene", GF, ["15", "3", "", "", "0", "q"], ["--nthreads", "1"], files=["AOM.txt"], cmd="aom")  # openmtf aom = 15 -> 3

# ---- step 4: Hirshfeld-I (7 -> 15) and MBIS (7 -> 20) of periodic systems: Hirshfeld_I_evengrid(1,1), MBIS(1,1)
ATMRAD = EX + "/atmrad"
HISK = ("<blank>|Progress|IMPORTANT HINT|=====|Switch if|Toggle if|0 Return|1 Start calculation|2 Set the maximum|3 Set convergence|"
        "Now input grid spacing|The smaller the spacing|If directly pressing|Note:|Constructing|Calculation of grid data took|Calculation took up")
for name, f, meth, spc, stem in (
        ("hi_graphene", GF, "15", "", "graphene"), ("hi_bzbox", BF, "15", "0.4", "benzene_box"),
        ("mbis_graphene", GF, "20", "", "graphene"), ("mbis_h2o1d", HF, "20", "0.3", "H2O_1d"), ("mbis_bzbox", BF, "20", "0.4", "benzene_box")):
    args = ["--method", meth, "--chg", "cpp.chg"] + (["--pbc-spacing", spc] if spc else []) + (["--atmrad", ATMRAD] if meth == "15" else [])
    case(name, f, ["7", meth, "1", spc, "y", "0", "q"], args, files=[f"cpp.chg={stem}.chg"], cmd="charge",
         block=["AFTER:24 Charge Equilibration (QEq) and EQEq", "If outputting atom coordinates", HISK])
    if meth == "15" and not os.path.islink(os.path.join(OUT, "cases", name, "atmrad")):
        os.symlink(ATMRAD, os.path.join(OUT, "cases", name, "atmrad"))
# H2O_1d (all-electron, uniform grid): O reaches charge +4.97 and O+4.rad does not exist; both stop with this error
case("hi_h2o1d", HF, ["7", "15", "1", "0.3", "0", "q"], ["--method", "15", "--pbc-spacing", "0.3", "--atmrad", ATMRAD], cmd="charge",
     expect_error="+4.rad is needed but was not prepared!")
if not os.path.islink(os.path.join(OUT, "cases", "hi_h2o1d", "atmrad")):
    os.symlink(ATMRAD, os.path.join(OUT, "cases", "hi_h2o1d", "atmrad"))

# ---- step 4: 15 with the Hirshfeld-I / MBIS partition (option -1 -> 4 / 5) of periodic systems
MENU = ("Fuzzy atomic space analysis| -1 Select method| 0 Return| 1 Perform integration| 3 Calculate and output| 33 Calculate and output|"
        " 4 Calculate localization| 44 Calculate fragment| 5 Calculate PDI| 6 Calculate FLU| 7 Calculate FLU-pi| 9 Calculate condensed|"
        " 10 Calculate PLR|Select atomic space partition| 3 Hirshfeld| 4 Hirshfeld-I| 5 MBIS")
PSK = (ASK + "|" + MENU + "|IMPORTANT HINT|=====|Toggle if| 1 Start calculation| 2 Set the maximum| 3 Set convergence|"
       "Note: Virtual orbitals higher|Note: All exponential|Note: Previous orbital|Calculation of grid data took")
for name, f, part, spc, task_keys, args, files, end in (
        ("fzp4_t4_graphene", GF, "4", "", ["4", "", "", "y"], ["--task", "4"], ["LIDI.txt"], "If also outputting LI and DI"),
        ("fzp4_t1_bzbox", BF, "4", "0.4", ["1", "1", "", "0.4"], ["--task", "1", "--func", "1", "--pbc-spacing", "0.4"], [],
         "Summing up absolute value"),
        ("fzp5_t4_bzbox", BF, "5", "0.4", ["4", "", "0.4", "y"], ["--task", "4", "--pbc-spacing", "0.4"], ["LIDI.txt"], "If also outputting LI and DI"),
        ("fzp5_t1_graphene", GF, "5", "", ["1", "1", "", ""], ["--task", "1", "--func", "1"], [], "Summing up absolute value")):
    pargs = ["--partition", part] + (["--pbc-partition-spacing", spc] if spc else []) + (["--atmrad", ATMRAD] if part == "4" else [])
    last = " 7 Calculate FLU-pi" if f == BF else " 10 Calculate PLR (Para linear response index)"
    blk = ["AFTER:" + last, end, PSK]
    if task_keys[0] == "1":  # the function list follows the menu: compare from the atomic contributions on
        blk = ["AFTER:Calculating atomic contributions...", end, PSK, "   Atomic space"]
    case(name, f, ["15", "-1", part, "1", spc] + task_keys + ["0", "q"], args + pargs, files=files, cmd="fuzzy", block=blk)
    if part == "4" and not os.path.islink(os.path.join(OUT, "cases", name, "atmrad")):
        os.symlink(ATMRAD, os.path.join(OUT, "cases", name, "atmrad"))

# ---- step 4: 8 -> 8 Hirshfeld orbital composition of periodic systems (gen_orbatmcomp_space, 0.35 Bohr uniform grid).
# The CLI screen format is not the original's, so these are compared by cmp_orbcomp.py (JSON vs the original's screen).
for name, f, orbs in (("oc8_gra", GF, ["1", "4", "5", "6", "7"]), ("oc8_h2o", HF, ["3", "5", "6"]), ("oc8_bz", BF, ["17", "21", "22"])):
    d = os.path.join(OUT, "probe", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(f + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(["8", "8"] + orbs + ["0", "-10", "q"]) + "\n")
for m in ("9", "10"):  # orbcomp.f90:45
    case(f"err_oc{m}_graphene", GF, ["8", m, "", "-10", "q"], ["--method", m], cmd="orbcomp",
         expect_error="This analysis does not support periodic wavefunctions!")

# ---- step 4: LMO composition by Hirshfeld (19, -9 -> 2) and LOBA (8 -> 100) of periodic systems: gen_orbatmcomp_space
# on the 0.35 Bohr uniform grid
for k, f in (("gra_fch", GF), ("h2o1d_fch", HF)):
    b19 = [B19[0], B19[1], B19[2] + "|Constructing neighbouring", B19[3], B19[4]]
    case(f"l19_pm_hirsh_{k}", f, ["19", "-9", "2", "1", "q"], ["--orbloc", "isel=1;comp=2"], files=["new.fch"], block=b19)
    case(f"loba_{k}", f, ["8", "100", "50", "0", "-10", "q"], ["--method", "100", "--loba-threshold", "50"], cmd="orbcomp",
         block=["AFTER:Input 0 can exit", "Input percentage threshold", "<blank>", " Oxidation state"])

# ---- step 4: main function 20 of periodic systems (setgrid 1 -> setgrid_for_PBC(0.4,2), quick-path evaluation)
NCIF = ["output.txt", "func1.cub", "func2.cub"]
for name, f, opt in (("w20nci_gra", GF, "1"), ("w20ncipro_bzbox", BF, "2"), ("w20iri_h2o1d", HF, "4"), ("w20dori_gra", GF, "5"),
                     ("w20nci_bzbox", BF, "1")):
    case(name, f, ["20", opt, "1", "2", "3", "0", "0", "q"], ["--option", opt, "--grid-quality", "1", "--scatter", "--cubes"],
         files=NCIF, cmd="weak")
IGMF = ["output.txt", "sl2r.cub", "dg_inter.cub", "dg_intra.cub", "dg.cub", "atmdg.txt", "IBSIW.txt", "atmdg.pdb"]
case("w20igm_h2o1d", HF, ["20", "10", "2", "1", "2,3", "1", "1", "2", "3", "6", "2", "y", "0", "0", "q"],
     ["--type", "1", "--frag", "1", "--frag", "2,3", "--sl2r", "1", "--grid-quality", "1", "--scatter", "--cubes", "--pairs", "1,2",
      "--pair-grid", "2", "--pdb"], files=IGMF, cmd="igm")
case("w20igmh_bzbox", BF, ["20", "11", "2", "1-6", "c", "1", "2", "3", "0", "0", "q"],
     ["--type", "2", "--frag", "1-6", "--frag", "c", "--grid-quality", "1", "--scatter", "--cubes"], files=IGMF[:5], cmd="igm")
case("w20migm_gra", GF, ["20", "-10", "2", "1", "2", "2", "1", "2", "3", "0", "0", "q"],
     ["--type", "-1", "--frag", "1", "--frag", "2", "--sl2r", "2", "--grid-quality", "1", "--scatter", "--cubes"], files=IGMF[:5], cmd="igm")
for name, f in (("w20vdw_gra", GF), ("w20vdw_bzbox", BF)):
    case(name, f, ["20", "6", "1", "4", "5", "6", "0", "0", "q"], ["--grid-quality", "1", "--cubes"],
         files=["repul.cub", "disp.cub", "vdW.cub"], cmd="vdwpot")

# ---- step 4: main function 12 on a periodic system with the default mapped function (ESP): refused (doinitlibreta)
case("err_surf_esp_gra", GF, ["12", "0", "", "-1", "-1", "q"], ["--analyze"], cmd="surface",
     expect_error="Evaluation of ESP does not support periodic systems")

# ---- step 4: cMBIS (7 -> 21) of periodic systems: MBIS_frj(1,1) on the uniform grid. EMBIS/AEMBIS (22/23) of periodic
# systems give NaN / unchanged nuclear charges in the original (broken uniform-grid branch, ledger); openMTF refuses them.
CMSK = "<blank>|Atomic multipoles have been saved|First (unormalized) charges|  then Cartesian|Then the atom to molecule|Result have been saved|Columns 1 to 5|Calculating density matrix based on GTFs|Progress|Now input grid spacing|The smaller the spacing|If directly pressing|Note: The grid spacing|took up|If outputting atom coordinates|Output atomic multipoles|Calculating electric dipole|Note: Virtual|Note: All exponential|Note: Previous|Constructing|Calculation of grid data"
for name, f, spc, stem in (("cmbis_gra", GF, "", "graphene"), ("cmbis_bzbox", BF, "0.4", "benzene_box")):
    case(name, f, ["7", "21", "0", "1", spc, "y", "y", "0", "0", "0", "q"],
         ["--method", "21", "--chg", "cpp.chg", "--cmbis-mpl"] + (["--pbc-spacing", spc] if spc else []),
         files=[f"cpp.chg={stem}.chg", f"{stem}.mbis_mpl"], cmd="charge",
         block=["AFTER:3 Set convergence criterion of atomic charges", "Proceed to double numerical integration", CMSK])
