"""P6-R M7 cases (main functions 100/200/300 remaining analyses), compared with `openmtf other`.
Same layout and harness as M1-M6:
  python3 make_cases.py OUT ; ls -d OUT/cases/<prefix>* | xargs -P 16 -I{} bash ../2026-12-05_P6R_M1/run_ref.sh {}
  python3 ../2026-12-05_P6R_M1/run_cpp.py OUT <CLI> --only ..."""
import os
import sys

OUT = os.path.abspath(sys.argv[1])


def case(name, inp, keys, actions, block=None, files=(), cmd="other", extra=None, cpp_args=(), bugfix=()):
    d = os.path.join(OUT, "cases", name)
    os.makedirs(os.path.join(d, "cpp"), exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(keys) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(["--actions", actions] + list(cpp_args)) + "\n")
    open(os.path.join(d, "cmd.txt"), "w").write(cmd + "\n")
    open(os.path.join(d, "files.txt"), "w").write("\n".join(files) + "\n")
    if block:
        open(os.path.join(d, "block.txt"), "w").write("\n".join(block) + "\n")
    if bugfix:  # lines that differ because openMTF fixes a bug of the original ("FILE:L1,L2", "screen:..." = block lines)
        open(os.path.join(d, "bugfix.txt"), "w").write("\n".join(bugfix) + "\n")
    for fn, txt in (extra or {}).items():
        open(os.path.join(d, fn), "w").write(txt)
        open(os.path.join(d, "cpp", fn), "w").write(txt)


END = ["0", "q"]
M100 = "AFTER: 23 Fit function distribution to atomic value"
M200 = "AFTER: 21 Perform Lowdin orthogonalization between occupied orbitals"
M300 = "AFTER: 9 Determine Fermi level"

# ---- step 1
HF = [M100, "============ Other functions"]
for f in ("H2O.fch", "benzene.wfn", "Au_def2TZVP.fch", "CH3Cl_631+Gxx.fch"):
    case("hf_" + f.replace(".", "_").replace("+", "p"), f, ["100", "20"] + END, "hfforce", HF)

CI = [M200, "============ Other functions"]
for f in ("COBH3_CCSD.wfn", "H2_CCSD.wfn", "C4H8-UNO.wfn", "H2O_m3ub3lyp.wfn", "benzene.fch"):
    case("ci_" + f.replace(".", "_").replace("-", "_"), f, ["200", "15"] + END, "corridx", CI)

EI = [M200, "============ Other functions"]
for f, at in (("EI_BPI/CH3.fch", [1, 2]), ("EI_BPI/CH3F.fch", [1, 2, 5]), ("EI_BPI/ethane.fch", [1, 3]),
              ("EI_BPI/F.fch", [1]), ("EI_BPI/N2H4.fch", [1, 3]), ("Au_def2TZVP.fch", [1]), ("COBH3_CCSD.wfn", [1])):
    nm = "ei_" + os.path.basename(f).replace(".", "_")
    mc = f.endswith(".wfn")  # multiconfiguration: the original returns before asking for atoms
    case(nm, f, ["200", "12"] + ([] if mc else [str(a) for a in at] + ["0"]) + END, "ei=" + ",".join(map(str, at)), EI)

FE = [M300, "============ Other functions"]
for f, temps in (("benzene.fch", ["", "1000", "thres", "1E-9", "50"]), ("EI_BPI/CH3.fch", ["", "5000"]),
                 ("N2.fch", ["0", "", "300"]), ("COBH3_CCSD.wfn", []), ("H2O.fch", ["298.15"])):
    nm = "fe_" + os.path.basename(f).replace(".", "_")
    keys, acts, it = [], [], iter(temps)
    for t in it:
        if t == "thres":
            x = next(it)
            keys += ["thres", x]
            acts.append("thres=" + x)
        else:
            keys.append(t)
            acts.append(t)
            if t == "0":
                keys.append("")  # Press ENTER button to return
    keys.append("q")
    case(nm, f, ["300", "9"] + keys + END, "fermi=" + "|".join(acts) if acts else "fermi=q", FE)

# 100 -> 10: spherically averaged atomic radial density (file only)
for f in ("atomwfn/Ar.wfn", "atomwfn/Cl.wfn", "atomwfn/Be.wfn"):
    case("sra_" + os.path.basename(f).replace(".", "_"), f, ["100", "10"] + END, "sphrad", files=["sphavgval.txt"])


def menu(items):
    """'3:12' -> original keys ['3', '12']; '3:4:5' -> ['3', '4', '5']; '4:0,0,1' -> ['4', '0,0,1']"""
    keys = []
    for it in items:
        keys += it.split(":")
    return keys


# 200 -> 11: one calculation per case (the screen block ends at the next menu)
MOM = [" Radial points:", " -1 Toggle using absolute", "wall clock time", "", "skip_ours"]
# fixed bugs of the original (P6-R ledger): "Norm" of the first moment printed as its square (line natoms + 9); the
# system quadrupole subtracts the second moment after diagmat overwrote it (lines natoms + 29..31, function 1)
for nm, f, nat, it in (("rho_H2O_fch", "H2O.fch", 3, ["1"]), ("rho_cen_benzene_wfn", "benzene.wfn", 12, ["4:0.5,0,1", "1"]),
                       ("elf_abs_H2O_fch", "H2O.fch", 3, ["-1", "3:9", "1"]), ("lapl_H2O_fch", "H2O.fch", 3, ["3:3", "1"]),
                       ("center_CO_fch", "CO.fch", 2, ["2:n"]), ("abscenter_orb_CO_fch", "CO.fch", 2, ["3:4:5", "5:y"]),
                       ("spin_CH3_fch", "EI_BPI/CH3.fch", 4, ["3:5", "1"])):
    fx = []
    if it[-1] == "1":
        fx = [nat + 9] + ([nat + 29, nat + 30, nat + 31] if not any(x.startswith("3:") for x in it) else [])
    case("mom_" + nm, f, ["200", "11"] + menu(it) + ["0"] + END, "moment=" + "|".join(it + ["0"]), MOM,
         bugfix=["screen:" + ",".join(map(str, fx))] if fx else ())

# 200 -> 19
SDI = [" Radial points:", "Other functions (Part 2)", "wall clock time", "", "skip_ours"]
for nm, f, it in (("rho_benzene_wfn", "benzene.wfn", ["1:1"]), ("elf_p15_H2O_fch", "H2O.fch", ["-1:1.5", "1:9"]),
                  ("orb_H2O_fch", "H2O.fch", ["2:1-5"]), ("orb_benzene_fch", "benzene.fch", ["2:1-21"]),
                  ("orbsel_H2O_fch", "H2O.fch", ["2:3,5"])):
    # fixed bug: the original stores the results in an array of the size of the selection, indexed by orbital index
    fx = ["screen:6,7"] if nm == "orbsel_H2O_fch" else ()
    case("sdi_" + nm, f, ["200", "19"] + menu(it) + END, "sdi=" + "|".join(it), SDI, bugfix=fx)

# 200 -> 1
CVB = [" Original paper of CVB index", "Other functions (Part 2)"]
case("cvb_HF_HF_wfn", "HF_HF.wfn", ["200", "1", "2,1,3"] + END, "cvb=2,1,3", CVB)

# 200 -> 5
RDF = [" Integrating the RDF", "-1 Switch the length unit"]
for nm, f, it in (("rho_H2O_fch", "H2O.fch", ["0", "5", "6", "7"]),
                  ("elf_set_benzene_wfn", "benzene.wfn", ["1:9", "2:0,0,0.5", "3:0.2,4", "4:302", "5:120", "0", "5", "6", "7"])):
    case("rdf_" + nm, f, ["200", "5"] + menu(it) + ["0", "-1"] + END, "rdf=" + "|".join(it + ["0", "-1"]), RDF,
         files=["RDF.txt", "intRDF.txt", "sphavgval.txt"])

# 100 -> -4/-5 (the main file is copied into the case folder: the original writes its reuse file next to it)
import shutil  # noqa: E402

EXD = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def local(name, f, cpp_copy=False):
    d = os.path.join(OUT, "cases", name)
    os.makedirs(os.path.join(d, "cpp"), exist_ok=True)
    shutil.copy(os.path.join(EXD, f), os.path.join(d, os.path.basename(f)))
    if cpp_copy:
        shutil.copy(os.path.join(EXD, f), os.path.join(d, "cpp", os.path.basename(f)))
    return os.path.join(d, os.path.basename(f))


ID = [" Radial points:", "Data of the firstly loaded", "wall clock time", "", "skip_ours"]
for nm, f, it, f2, cut, fn in (("id2_rho_phenol_wfn", "phenol.wfn", "-4", "phenol_N+1.wfn", "0", "1"),
                               ("id5_elf_cut_phenol_wfn", "phenol.wfn", "-5", "phenol_N-1.wfn", "0.5", "9"),
                               ("id2_rho_benzene_fch", "benzene.fch", "-4", "benzene.wfn", "0", "1"),
                               ("id5_orb_benzene_fch", "benzene.fch", "-5", "benzene.wfn", "0.2", "4:21")):
    m = local(nm, f)
    case(nm, m, ["100", it] + fn.split(":") + [os.path.join(EXD, f2), cut] + END,
         ("intdiff2=" if it == "-4" else "intdiffabs=") + "|".join([fn, os.path.join(EXD, f2), cut]), ID)

# 100 -> 4a
FS = [" Radial points:", "integrate.txt has been exported", "wall clock time", "", "skip_ours"]
case("fs_phenol_wfn", "phenol.wfn", ["100", "4a", os.path.join(EXD, "phenol_N+1.wfn")] + END,
     "fukui-shannon=" + os.path.join(EXD, "phenol_N+1.wfn"), FS, files=["integrate.txt", "neg_rhodiff.txt"])

# 1000 -> 92 / 93 / 14
KED = [" Radial points:", " Press ENTER button to continue"]
# fixed bug: LG94 (KED 21) uses a6*s**6 (the original a6*s*6); block line 1 + natoms + 20
for f, nat in (("H2O.fch", 3), ("benzene.wfn", 12), ("EI_BPI/CH3.fch", 4), ("Au_def2TZVP.fch", 1)):
    case("ked_" + os.path.basename(f).replace(".", "_"), f, ["1000", "92", "", "q"], "ked", KED, bugfix=[f"screen:{nat + 21}"])
for f, yn in (("H2O.fch", "y"), ("CO.fch", "n")):
    case("ipt_" + yn + "_" + f.replace(".", "_"), f, ["1000", "93", yn, "q"], "intpt=" + yn, files=["intpt.txt"])
for f in ("atomwfn/Ar.wfn", "atomwfn/Be.wfn", "atomwfn/Fe.wfn"):
    nm = "rad_" + os.path.basename(f).replace(".", "_")
    m = local(nm, f, cpp_copy=True)
    case(nm, m, ["1000", "14", "q"], "atmrad", files=[os.path.basename(f)[:-3] + "rad"])
    open(os.path.join(OUT, "cases", nm, "cpp_main.txt"), "w").write(os.path.join(OUT, "cases", nm, "cpp", os.path.basename(f)) + "\n")

# 300 -> 9 with orbital energies from a plain text file (restricted: nocc nvir; unrestricted: nocc nvir noccB nvirB)
for nm, txt in (("r", "3 2\n -0.52 -0.41\n -0.30\n 0.05 0.12\n"),
                ("u", "2 2 1 3\n -0.52 -0.31\n 0.02 0.11\n -0.50\n -0.05 0.03 0.2\n")):
    d = os.path.join(OUT, "cases", "fet_" + nm)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "orbene.txt"), "w").write(txt)
    case("fet_" + nm, os.path.join(d, "orbene.txt"), ["300", "9", "", "1000", "q"] + END, "fermi=|1000|q", FE)

# ---- step 2
# 200 -> 3 (grid answers: setgrid keys; action field: the same answers joined by ':')
MC = ["AFTER:" + M200[len("AFTER:"):], "Other functions (Part 2)"]
for nm, f, sel, grid, mode, out in (
        ("sep_H2O_fch", "H2O.fch", "1-3", ["1"], "1", ["orb000001.cub", "orb000002.cub", "orb000003.cub"]),
        ("one_benzene_fch", "benzene.fch", "20,21", ["-10", "4.5", "4", "0.3"], "2", ["orbital.cub"]),
        ("cnt_CO_fch", "CO.fch", "5,7", ["4", "40,41,50"], "2", ["orbital.cub"]),
        ("box_CO_fch", "CO.fch", "5", ["5", "-3,-3,-4", "0.2,0.2,0.25", "31,31,33"], "1", ["orb000005.cub"]),
        ("lab_benzene_fch", "benzene.fch", "h-1", ["6", "0,0,0.5", "30,30,20", "4,4,3"], None, ["h-1.cub"]),
        ("lab_CH3_fch", "EI_BPI/CH3.fch", "lb+1", ["7", "1,2", "20,20,20", "3,3,3"], None, ["lb+1.cub"]),
        ("frag_benzene_fch", "benzene.fch", "l", ["11", "1-2", "3.5 A", ""], None, ["l.cub"])):
    keys = ["200", "3", sel] + grid + ([mode] if mode else []) + END
    case("mc_" + nm, f, keys, "multicube=" + "|".join([sel, ":".join(grid), mode or "1"]), MC, files=out)

# 100 -> 14 LOLIPOP (benzene pi orbitals 17, 20, 21)
SAVECUB = "<blank>|Progress:|Note: All exponential functions|Unique GTFs have been constructed|Calculation of grid data took"
LP = [" Geometry center of the ring", "Calculate LOLIPOP", SAVECUB]
for nm, f, it, files in (("benzene_wfn", "benzene.wfn", ["1:17,20,21", "0:1-6"], []),
                         ("side_pt_benzene_fch", "benzene.fch", ["1:17,20,21", "2:0.15", "3:1.5", "4:0.7", "5:2", "6", "0:1,2,3,4,5,6"], ["pt.xyz"]),
                         ("side1_benzene_fch", "benzene.fch", ["1:17,20,21", "2:0.12", "5:1", "0:1-6"], [])):
    case("lp_" + nm, f, ["100", "14"] + menu(it) + ["-1"] + END, "lolipop=" + "|".join(it + ["-1"]), LP, files=files)
case("lp_err_benzene_wfn", "benzene.wfn", ["100", "14", "0", "-1"] + END, "lolipop=0|-1", [" Error: You should use option 1", "Calculate LOLIPOP"])

# 200 -> 13: fit f- = rho(N) - rho(N-1) of butadiene (cube made by the original, prep_edd/fminus.cub) by orbital densities
FM = os.path.join(OUT, "prep_edd", "fminus.cub")
OF = [" \n", " 0 Exit", SAVECUB]
for nm, it, files in (("occ_cons", ["0:o", "1", "0"], ["fitted.cub"]), ("cons_mem", ["0:13-15", "1", "0"], ["fitted.cub"]),
                      ("sel_nocons", ["1:1", "0:11-15", "0"], []),
                      ("sel_cons2", ["1:2:0.8", "0:12,14,15", "1", "0"], ["fitted.cub"]),
                      ("file_mode", ["2", "0:13-15", "0", "n"], ["rho_00013.cub", "rho_00014.cub", "rho_00015.cub"])):
    keys = []
    for x in it:
        keys += x.split(":") if x[:2] in ("0:", "1:") else [x]
    case("of_" + nm, "orb_densdiff/butadiene/butadiene.fch", ["200", "13", FM] + keys + ["-1"] + END,
         "orbfit=" + "|".join([FM] + it + ["-1"]), [" Input index of the orbitals to be taken", " 0 Exit", SAVECUB], files=files)
    if nm == "occ_cons":  # user 2026-12-09: ill-conditioned (cond ~7e10), recorded as a known difference, reported only
        open(os.path.join(OUT, "cases", "of_" + nm, "illcond.txt"), "w").write("fitted.cub:*\nscreen:" + ",".join(str(i) for i in range(6, 23)) + "\n")

# 100 -> 1 (block: from the function prompt to the first post-processing menu; option 8: from its prompt)
SC = [" Select function 1 (as X axis)", "Post-processing menu", SAVECUB]
for nm, f, fs, okeys, grid, post, files in (
        ("rho_elf_H2O_fch", "H2O.fch", "1,9", [], ["1"], ["2", "3"], ["output.txt", "func1.cub", "func2.cub"]),
        ("nci_benzene_wfn", "benzene.wfn", "15,13", [], ["1"], ["-2:-0.01,0.01:100", "3", "-4", "2"], ["output.txt", "func1.cub", "func2.cub"]),
        ("orb_H2O_fch", "H2O.fch", "4:5,1", ["5"], ["4", "40,40,40"], ["9", "2"], ["output.txt"]),
        ("iri_H2O_fch", "H2O.fch", "15,24", [], ["6", "0,0,0", "30,30,30", "3,3,3"], ["-3:-0.02,0.02:5", "3"], ["func1.cub", "func2.cub"]),
        ("promol_benzene_wfn", "benzene.wfn", "16,14", [], ["1"], ["2"], ["output.txt"]),
        ("lapl_lol_CO_fch", "CO.fch", "3,10", [], ["-10", "4", "2"], ["8:0.3,0.6"], ["output.txt"])):
    keys = ["100", "1", fs.replace("4:5", "4")] + okeys + grid
    for p in post:
        keys += p.split(":")
    keys += ["0"] + END
    blk = SC if not post[0].startswith("8") else [" Input range of", "Post-processing menu", "<blank>|Progress:"]
    case("sc_" + nm, f, keys, "scatter=" + "|".join([fs, ":".join(grid)] + post + ["0"]), blk, files=files)

# 100 -> 1 with grid data in memory (a cube file as the main file): "0,0" = memory grid as function 1, a cube file as
# function 2 (rho(N) vs rho(N-1) of butadiene made by the original, prep_edd/); sc_mem_bad: inconsistent grid (the H2O
# func1.cub written by the original in case sc_iri_H2O_fch)
NC, NM1 = os.path.join(OUT, "prep_edd", "N.cub"), os.path.join(OUT, "prep_edd", "Nm1.cub")
case("sc_mem_fminus", NC, ["100", "1", "0,0", NM1, "2", "3", "0"] + END, "scatter=0,0|" + NM1 + "|2|3|0", SC,
     files=["output.txt", "func1.cub", "func2.cub"])
BAD = os.path.join(OUT, "cases", "sc_iri_H2O_fch", "func1.cub")
case("sc_mem_bad", NC, ["100", "1", "0,0", BAD, ""] + END, "scatter=0,0|" + BAD + "|0",
     [" Select function 1 (as X axis)", "============ Other functions"])

# 300 -> 4 STM (isolated). STM.txt: X/Y columns of the original come from the unset plane origin (bug, ledger) -> whole file
# reported; the LDOS values are compared on screen (maximum) and through STM.cub
STMB = [" Lower limit of MO energy", "Plotting "]
for nm, f, it, files, blk, fx in (
        ("h_benzene_fch", "benzene.fch", ["4:60,60", "0", "-2", "-1"], ["STM.txt"], STMB, ["STM.txt:*"]),
        ("c_benzene_fch", "benzene.fch", ["1", "4:1", "0", "2", "0"], ["STM.cub"], [" Lower limit of MO energy", "Post-processing menu", "<blank>|Progress:|took up time|Unique GTFs have been", "", "skip_ours"], []),
        ("cc_benzene_fch", "benzene.fch", ["1", "4:40,40,30", "7:0.5,2.5", "0", "3:0.004", "-1", "0"], [], [" Input constant current value", "Plotting "], []),
        ("bias_CH3_fch", "EI_BPI/CH3.fch", ["2:-9", "5:2", "6:-4,4", "4:50,50", "7:1.5", "0", "-4:2", "-2", "-1"], ["STM.txt"], STMB, ["STM.txt:*"]),
        ("wfn_benzene_wfn", "benzene.wfn", ["4:40,40", "0", "-1"], [], STMB, []),
        ("ef_benzene_fch", "benzene.fch", ["3:-5", "4:40,40", "0", "-1"], [], STMB, []),
        ("efnone_benzene_fch", "benzene.fch", ["3:-3", "4:40,40", "0"], [], [" Lower limit of MO energy", "Simulating scanning tunneling", "<blank>"], [])):
    keys = ["300", "4"]
    for x in it:
        keys += x.split(":")
    keys += ["-1"] + END
    case("stm_" + nm, f, keys, "stm=" + "|".join(it + ["-1"]), blk, files=files, bugfix=fx)

# 100 -> 23 (block: from the radii list back to the 100 menu)
FF = [" Atomic radii used:", "Other functions (Part 1)", "<blank>|Progress:"]
EXTPT = "5\n0 0 2.5\n0 2.5 0\n2.5 0 0\n-2.5 0 0\n0 0 -2.5\n"
EXTV = "-4\n0 0 2.5 0.10\n0 2.5 0 0.20\n2.5 0 0 0.05\n0 0 -2.5 -0.01\n"
# keys: radii asked for elements without one come before the function selection; option 4 asks each layer separately
FFC = [(("esp_H2O_fch", "H2O.fch", ["1:12", "y"], ["funcfitpt.txt"], None), ["1", "12", "y"]),
       (("rho_set_benzene_wfn", "benzene.wfn", ["3:2", "4:1.5,2.0", "2:3", "5:2", "1:1", "n"], [], None),
        ["3", "2", "4", "1.5", "2.0", "2", "3", "5", "2", "1", "1", "n"]),
       (("au_radius_Au_fch", "Au_def2TZVP.fch", ["1:1", "3.4", "n"], [], None), ["1", "3.4", "1", "n"]),
       (("addcen_H2O_fch", "H2O.fch", ["-2:cen.txt", "5:u", "1:12", "n"], [], {"cen.txt": "1\n0.0 0.0 0.3\n"}),
        ["-2", "cen.txt", "5", "u", "1", "12", "n"]),
       (("extpt_H2O_fch", "H2O.fch", ["-1:pts.txt", "1:9", "y"], ["funcfitpt.txt"], {"pts.txt": EXTPT}), ["-1", "pts.txt", "1", "9", "y"]),
       (("extval_H2O_fch", "H2O.fch", ["-1:vals.txt", "5:2", "1:1", "n"], [], {"vals.txt": EXTV}), ["-1", "vals.txt", "5", "2", "1", "n"])]
for (nm, f, it, files, extra), keys in FFC:
    case("ff_" + nm, f, ["100", "23"] + keys + END, "fitfunc=" + "|".join(it), FF, files=files, extra=extra)
# fixed bug: the constraint value is read into a 1-character variable, "0.3" becomes 0 (ledger); lines: centres,
# sum, RMSE of the block (radii 2 lines, blank, 2 point lines, centres from line 6)
case("ff_cons_bug_H2O_fch", "H2O.fch", ["100", "23", "-1", "vals.txt", "5", "0.3", "1", "n"] + END,
     "fitfunc=" + "|".join(["-1:vals.txt", "5:0.3", "1:1", "n"]), FF, extra={"vals.txt": EXTV}, bugfix=["screen:7,8,9,10,11"])

# 200 -> 14 domain analysis (block: from the domain list to the end of the session's last post-processing answer)
def dom_keys(items):
    keys = []
    for x in items:
        if x == "":
            keys.append("")
            continue
        keys += x.split(":")
    return keys


DOM = [" The number of grids satisfying", "Other functions (Part 2)", "<blank>|Progress:|wall clock time|Note: All exponential|Unique GTFs|Calculation of grid data took|Post-processing menu of domain|-1 Merge specific|0 Exit|1 Perform integration|2 Perform integration|2b Perform integration|3 Visualize domains|4 Sort indices|5 Calculate q_bind|6 Calculate IRI|6b The same|10 Export a domain|11 Export boundary|12 Export X,Y,Z|Available real space functions|Electron density (rho)|Value of orbital wavefunction|Electron spin density|kinetic energy density|Electrostatic potential from|Electron localization function|Localized orbital locator|Local information entropy|Total electrostatic potential|Reduced density gradient (RDG)  |Sign(lambda2)*rho  |Correlation hole|Average local ionization|Source function, mode|Electron delocal|Delta-g (promol|Interaction region indicator (IRI)  |User-defined function", "", "skip_ours"]
for nm, f, menu_items, post, keys_post, files, fx in (
        ("iri_HFHF_wfn", "HF_HF.wfn", ["1:1"], ["2:2:1", "1:1:1", "5:1:", "6:", "6:a 1,3", "4", "2b::0:1", "12:1", "11:1", "10:1"], None,
         ["domain.txt", "domain.pdb", "domain.cub"], []),
        ("rdg_HFHF_wfn", "HF_HF.wfn", ["2:13", "3:<0.6", "1:-10:3:5:0.15"], ["2:1", "6b:1:", "2b:1:3:-0.05,0.05:1", "5:1:1.1"], None,
         ["HF_HF.txt"], []),
        ("merge_HFHF_wfn", "HF_HF.wfn", ["1:1"], ["-1:2,3", "2:1", "10:1", "12:2"], None, ["domain.cub", "domain.txt"], [])):
    keys = ["200", "14"] + dom_keys(menu_items) + dom_keys(post) + ["0", "0"] + END
    case("dom_" + nm, f, keys, "domain=" + "|".join(menu_items + post + ["0", "0"]), DOM, files=files, bugfix=fx)

# grid data in memory (the cube f- of butadiene loaded as the main file): 200 -> 19 -> 3, 100 -> 4b, 200 -> 14 -> -1
SD3 = ["AFTER: 3 Calculate SDI based on the grid data in memory", "Other functions (Part 2)", "", " Differential element:"]
case("mem_sdi_fminus", FM, ["200", "19", "3"] + END, "sdi=3", SD3)
case("mem_sdi_p15_fminus", FM, ["200", "19", "-1", "1.5", "3"] + END, "sdi=-1:1.5|3",
     ["AFTER:-1 Set exponent factor, current:  1.5000", "Other functions (Part 2)",
      "<blank>|0 Return|1 Calcluate SDI|2 Calculate SDI|3 Calculate SDI", " Differential element:"])
case("mem_4b_sdi_fminus", FM, ["100", "4b", "0", "200", "19", "3"] + END, "fukui-shannon-grid;sdi=3", SD3)
case("mem_dom_fminus", FM, ["200", "14", "3", ">0.004", "-1", "2", "1", "1", "1", "1", "12", "1", "0", "0"] + END,
     "domain=3:>0.004|-1|2:1|1:1:1|12:1|0|0", DOM, files=["domain.txt"])

# ---- step 3
# FOD: 6 -> 26 -> fod (selected orbitals) and the main-menu "fod" (all orbitals), written back by 6 -> 0 (new.wfn)
def mod(name, inp, keys, args, files=("new.wfn",), block=None):
    d = os.path.join(OUT, "cases", name)
    os.makedirs(os.path.join(d, "cpp"), exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(keys) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    open(os.path.join(d, "cmd.txt"), "w").write("modwfn\n")
    open(os.path.join(d, "files.txt"), "w").write("\n".join(files) + "\n")
    if block:
        open(os.path.join(d, "block.txt"), "w").write("\n".join(block) + "\n")


mod("fod_sel_HNO2", "HNO2_FOD.molden.input", ["6", "26", "1-12", "fod", "q", "0", "-1", "q"], ["--occ", "1-12;fod", "--write-wfn", "new.wfn"],
    block=[" Sum of occupation numbers of selected orbitals:", "Select the orbitals for which", "<blank>"])
mod("fod_all_HNO2", "HNO2_FOD.molden.input", ["fod", "6", "0", "-1", "q"], ["--fod", "--write-wfn", "new.wfn"],
    block=[" N_FOD is", "Density matrix has been updated"])
mod("fod_all_H2O_m3ub3lyp", "H2O_m3ub3lyp.wfn", ["fod", "6", "0", "-1", "q"], ["--fod", "--write-wfn", "new.wfn"])
mod("fod_all_COBH3", "COBH3_CCSD.wfn", ["fod", "6", "0", "-1", "q"], ["--fod", "--write-wfn", "new.wfn"])

# 1000 -> 201 / 202 on the C18 trajectory (500 frames)
case("rr1_C18", "C18_MD_500.xyz", ["1000", "201", "1", "500", "1-9", "10-18", "q"], "ringring=1|500|1-9|10-18", files=["distangle.txt"])
case("rr2_C18", "C18_MD_500.xyz", ["1000", "201", "2", "500", "1,3,5,7,9,11,13,15,17", "q"], "ringring=2|500|1,3,5,7,9,11,13,15,17", files=["angle.txt"])
case("rot_C18", "C18_MD_500.xyz", ["1000", "202", "500", "2.0", "1-18", "1-18", "3.7", "q"], "ringrot=500|2.0|1-18|1-18|3.7",
     [" No frame is skipped", "Column 1: Frame"], files=["rotate.txt", "ring.xyz"])

# 25 -> 1 -> -3..-6: automatic multicenter bond order search (single thread)
MCB = [" Input magnitude threshold for printing bond orders", "Input atom indices"]
for nm, f, n, th in (("3_benzene_fch", "benzene.fch", 3, "0.001"), ("6_benzene_fch", "benzene.fch", 6, "0.02"),
                     ("4_CH3_fch", "EI_BPI/CH3.fch", 4, "0.001"), ("3_H2O2_fch", "H2O2.fch", 3, "0.001"),
                     ("4_butadiene_fch", "butadiene.fch", 4, "0.01"), ("5_CH3CONH2_fch", "CH3CONH2.fch", 5, "0.0005")):
    # fixed bug (ledger): the original compares |MCBO| with the signed running maximum; block line of the maximum
    maxline = {"3_benzene_fch": 112, "3_H2O2_fch": 8, "4_butadiene_fch": 9, "4_CH3_fch": 7, "5_CH3CONH2_fch": 8, "6_benzene_fch": 7}[nm]
    case("mcs" + nm, f, ["25", "1", "-" + str(n), th, "0", "0", "q"], f"mcbo-search={n}|{th}", MCB, bugfix=[f"screen:{maxline}"])

# 300 -> 2 atomic radial density fitting. The original's quality-check option 2 writes fitparm.txt (its -2 is dead,
# bug): ours is asked with -2 for the same file. Block: from the initial guess to the quality-check menu.
FAD = [" Initial guess of fitting functions:", "Quality check & Others", "<blank>"]
for nm, f, setup, keys_setup, post, keys_post, files in (
        ("sto_Be", "atomwfn/Be.wfn", ["3:2", "5:400", "6:0.01"], ["3", "2", "0", "5", "400", "6", "0.01"],
         ["-1", "6", "7:0.5", "5"], ["-1", "6", "7", "0.5", "5"], ["fitdens.txt"]),
        ("gtf7_Ar", "atomwfn/Ar.wfn", ["3:7", "5:300", "6:0.02"], ["3", "7", "0", "5", "300", "6", "0.02"],
         ["-2", "8"], ["2", "8"], ["fitparm.txt", "018_Ar.txt"]),
        ("gtf30fix_Be", "atomwfn/Be.wfn", ["3:3", "5:200", "6:0.02", "12:30"], ["3", "3", "0", "5", "200", "6", "0.02", "12", "30"],
         ["-2"], ["2"], ["fitparm.txt"]),
        ("abs_noscale_Cl", "atomwfn/Cl.wfn", ["3:7", "8:1", "7", "5:300", "6:0.02"], ["3", "7", "0", "8", "1", "7", "5", "300", "6", "0.02"],
         ["5"], ["5"], ["fitdens.txt"]),
        ("comb_Be", "atomwfn/Be.wfn", ["3:7:10:1,2", "11", "10", "5:200", "6:0.02"], ["3", "7", "10", "1,2", "0", "11", "10", "5", "200", "6", "0.02"],
         ["-1"], ["-1"], [])):
    keys = ["300", "2"] + keys_setup + ["1"] + keys_post + ["0", "0"] + END
    case("fad_" + nm, f, keys, "fitatm=" + "|".join(setup + ["1"] + post + ["0", "0"]), FAD, files=files)
    if nm == "gtf30fix_Be":  # user 2026-12-09: 30 fixed-exponent GTFs are ill-conditioned, recorded as known (reported only)
        open(os.path.join(OUT, "cases", "fad_" + nm, "illcond.txt"), "w").write("screen:*\nfitparm.txt:*\n")

# 300 -> 2, options not covered above (step 5 closeout): initial guesses 1 (file), 4, 5; tolerance 4, fixed exponents 9,
# maximum calls 13; quality-check screen output (-1, 1, 6, 7) compared in separate cases from the first quality menu on
GUESS = "0.35 1.5\n54.0 9.3\n"
for nm, f, setup, keys_setup, post, keys_post, files, extra in (
        ("gtf15_Be", "atomwfn/Be.wfn", ["3:4", "5:300", "6:0.02"], ["3", "4", "0", "5", "300", "6", "0.02"], ["8"], ["8"], ["004_Be.txt"], None),
        ("gtf10fix_Be", "atomwfn/Be.wfn", ["3:5", "9", "4:1E-6", "13:5000", "5:200", "6:0.02"],
         ["3", "5", "0", "9", "4", "1E-6", "13", "5000", "5", "200", "6", "0.02"], ["-2"], ["2"], ["fitparm.txt"], None),
        ("sw_Be", "atomwfn/Be.wfn", ["3:2", "2", "5:400", "6:0.01"], ["3", "2", "0", "2", "5", "400", "6", "0.01"], ["-1"], ["-1"], [], None),
        ("load_Be", "atomwfn/Be.wfn", ["3:1:guess.txt", "5:400", "6:0.01"], ["3", "1", "guess.txt", "0", "5", "400", "6", "0.01"],
         ["5"], ["5"], ["fitdens.txt"], {"guess.txt": GUESS})):
    keys = ["300", "2"] + keys_setup + ["1"] + keys_post + ["0", "0"] + END
    case("fad_" + nm, f, keys, "fitatm=" + "|".join(setup + ["1"] + post + ["0", "0"]), FAD, files=files, extra=extra)
    if nm == "gtf15_Be":  # 15 variable-exponent GTFs: chaotic (probe15/: spacing 0.02 -> 0.0200000001 changes the original's
        # final Pearson r from 0.997 to 0.801); same handling as gtf30fix_Be (user 2026-12-09), reported only
        open(os.path.join(OUT, "cases", "fad_" + nm, "illcond.txt"), "w").write("screen:*\n004_Be.txt:*\n")
for opt, keys_post, first in (("-1", ["-1"], " Note: Units are in a.u."), ("1", ["1"], None), ("6", ["6"], " Number of integration points"),
                              ("7:0.5", ["7", "0.5"], " Input radial distance")):
    nm = "fadq" + opt.split(":")[0].replace("-", "m") + "_sto_Be"
    keys = ["300", "2", "3", "2", "0", "5", "400", "6", "0.01", "1"] + keys_post + ["0", "0"] + END
    blk = ["AFTER: 8 Output coefficients and exponents as Fortran code", "Quality check & Others", "<blank>", first or " Radial distance (Angstrom), actual density"]
    case(nm, "atomwfn/Be.wfn", keys, "fitatm=" + "|".join(["3:2", "5:400", "6:0.01", "1", opt, "0", "0"]), blk)

# 26 -> 2 -> 18 random displacements: checked statistically ([p6_random_displacement]); displace.txt = ATOMS;TYPE;SIGMA;N
def disp(name, f, atoms, itype, sigma, n):
    keys = ["26", "2", "18", atoms, str(itype), sigma, str(n), "0", "0", "q"]
    case(name, f, keys, "", cmd="geom", files=["new.xyz"], cpp_args=())
    d = os.path.join(OUT, "cases", name)
    open(os.path.join(d, "cpp_args.txt"), "w").write("--displace\n" + ";".join([atoms, str(itype), sigma, str(n)]) + "\n")
    open(os.path.join(d, "displace.txt"), "w").write(";".join([atoms, str(itype), sigma or "0.03", str(n)]))


disp("dsp_all_xyz_benzene", "benzene.wfn", "", 7, "0.05", 200)
disp("dsp_sel_x_benzene", "benzene.wfn", "1-3,8", 1, "0.02", 300)
disp("dsp_yz_H2O", "H2O.fch", "1", 5, "", 500)
disp("dsp_xz_C60", "C60.xyz", "1-30", 6, "0.1", 40)
