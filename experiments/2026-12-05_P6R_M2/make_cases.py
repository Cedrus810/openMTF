"""P6-R M2 cases (wavefunction writers, menu 6, orbital and integral tools). Uses the M1 harness:
  python3 make_cases.py OUT_DIR ; ls -d OUT_DIR/cases/<prefix>* | xargs -P 16 -I{} bash ../2026-12-05_P6R_M1/run_ref.sh {}
  python3 ../2026-12-05_P6R_M1/run_cpp.py OUT_DIR <CLI> [--only ...]"""
import os
import sys

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
WFN_EXT = (".wfn", ".wfx", ".fch", ".fchk", ".mwfn", ".molden.input")
PERIODIC = {"graphene.fch"}  # cell-carrying wavefunction files: M5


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


# ---- step 1: outwfn (6 -> 0 writes new.wfn) on every top-level example wavefunction file
n = 0
for f in sorted(os.listdir(EX)):
    if not f.endswith(WFN_EXT) or f in PERIODIC:
        continue
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    case("ow_" + stem, f, ["6", "0", "-1", "q"], ["--write-wfn", "new.wfn"], files=["new.wfn"])
    n += 1
print(n, "outwfn cases")

# ---- step 1: outfch (100 -> 2 -> 7) on every top-level example file with basis functions
n = 0
for f in sorted(os.listdir(EX)):
    if not f.endswith((".fch", ".fchk", ".mwfn", ".molden.input")) or f in PERIODIC:
        continue
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    case("of_" + stem, f, ["100", "2", "7", "new.fch", "0", "q"], ["--write-fch", "new.fch"], files=["new.fch"])
    n += 1
print(n, "outfch cases")

# ---- step 1: outmwfn (100 -> 2 -> 32, with density and overlap matrices) on every example file with basis functions
n = 0
for f in sorted(os.listdir(EX)):
    if not f.endswith((".fch", ".fchk", ".mwfn", ".molden.input")) or f in PERIODIC:
        continue
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    case("om_" + stem, f, ["100", "2", "32", "new.mwfn", "2", "0", "q"], ["--write-mwfn", "new.mwfn;2"], files=["new.mwfn"])
    n += 1
print(n, "outmwfn cases")

# ---- step 2: menu 6 viewing (1-4 screen, 5/6/7 the files written by the original)
VIEW_FILES = ["H2O.fch", "CH3Cl_631+Gxx.fch", "ethanol_triplet.fch", "sulfur_cc-pVTZ.fch", "Au_def2TZVP.fch", "HNO2_FOD.molden.input",
              "C6H5Br.mwfn", "O2.fch", "benzene.wfn"]
END = "============ Modify & Check wavefunction"
n = 0
for f in VIEW_FILES:
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    has_basis = not f.endswith(".wfn")
    case("v1_" + stem, f, ["6", "1", "-1", "q"], ["--list-gtf"], block=["     1 Center:", END, "<blank>", "     1 Center:"])
    case("v3_" + stem, f, ["6", "3", "-1", "q"], ["--list-orb"], block=[" Basic information of all orbitals:", END, "<blank>", " Basic information of all orbitals:"])
    case("v4_" + stem, f, ["6", "4", "3", "-1", "q"], ["--orb", "3"], block=[" Occupation number is", END, "<blank>", " Occupation number is"])
    n += 3
    if not has_basis:
        continue
    case("v2_" + stem, f, ["6", "2", "-1", "q"], ["--list-basis"], block=[" Basis:    1", END, "<blank>", " Basis:    1"])
    case("v5_" + stem, f, ["6", "5", "2", "-1", "q"], ["--cmat", "Cmat.txt"], files=["Cmat.txt"])
    case("v6_" + stem, f, ["6", "6", "2", "-1", "q"], ["--pmat", "Pmat.txt"], files=["Pmat.txt"])
    n += 3
    for t in range(1, 9):
        keys = ["6", "7", str(t)] + (["2"] if t <= 5 else []) + ["-1", "q"]
        case(f"v7{t}_" + stem, f, keys, ["--intmat", f"{t};intmat.txt"], files=["intmat.txt"])
        n += 1
print(n, "menu 6 viewing cases")

# ---- step 2: 6 -> 7 -> 0 Fock/KS matrix (generated from orbitals; loaded from synthetic text/.47/.mwfn files)
INP = os.path.join(OUT, "inputs")
os.makedirs(INP, exist_ok=True)
n = 0
for f in ["H2O.fch", "ethanol_triplet.fch", "CH3Cl_631+Gxx.fch", "O2.fch", "HNO2_FOD.molden.input", "C6H5Br.mwfn"]:
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    if f.startswith("HNO2_FOD"):  # natural orbitals (wfntype 3): both report the error
        case("f0gen_" + stem, f, ["6", "7", "0", "2", "-1", "q"], ["--fock", "gen;intmat.txt"],
             expect_error="Fock/KS matrix is only available for single-determinant wavefunction")
    else:
        case("f0gen_" + stem, f, ["6", "7", "0", "2", "1", "-1", "q"], ["--fock", "gen;intmat.txt"], files=["intmat.txt"])
    n += 1


def nbasis_of(fch):
    for l in open(os.path.join(EX, fch)):
        if l.startswith("Number of basis functions"):
            return int(l.split()[-1])


def tri(nb, seed):  # deterministic synthetic symmetric matrix, lower triangle, 4 values per line
    v = [((i * 37 + j * 11 + seed) % 97 - 48) / 61.0 + (2.5 if i == j else 0.0) for i in range(nb) for j in range(i + 1)]
    return "\n".join(" ".join(f"{x:.10f}" for x in v[k:k + 4]) for k in range(0, len(v), 4)) + "\n"


for f, unres in (("H2O.fch", False), ("ethanol_triplet.fch", True)):
    nb = nbasis_of(f)
    stem = f.replace(".", "_")
    texts = {
        "txt": tri(nb, 3) + (tri(nb, 5) if unres else ""),
        "47": " $GENNBO junk $END\n $FOCK\n" + tri(nb, 7) + (tri(nb, 9) if unres else "") + " $END\n",
        "mwfn": "# test\n" + ("$Alpha 1-e Hamiltonian matrix, dim= x\n" if unres else "$1-e Hamiltonian matrix, dim= x\n") + tri(nb, 11)
                + ("\n$Beta 1-e Hamiltonian matrix, dim= x\n" + tri(nb, 13) if unres else ""),
    }
    for kind, text in texts.items():
        path = os.path.join(INP, f"fock_{stem}.{kind}")
        open(path, "w").write(text)
        # the original writes the loaded matrix to fort.10, not intmat.txt (unit 10 reused by loadFockfile; fixed here)
        case(f"f0load_{kind}_" + stem, f, ["6", "7", "0", "2", "2", path, "-1", "q"], ["--fock", f"{path};intmat.txt"], files=["intmat.txt=fort.10"])
        n += 1
    if unres:  # beta missing -> the original uses alpha with a warning (and waits for ENTER)
        path = os.path.join(INP, f"fock_{stem}_alphaonly.txt")
        open(path, "w").write(tri(nb, 3))
        case("f0load_alphaonly_" + stem, f, ["6", "7", "0", "2", "2", path, "", "-1", "q"], ["--fock", f"{path};intmat.txt"], files=["intmat.txt=fort.10"])
        n += 1
print(n, "Fock cases")

# ---- step 3: menu 6 modifications; the result is compared through 6 -> 0 (new.wfn), and Cmat.txt / new.fch where
# basis-function coefficients or electron counts change
MOD = {  # name: (file, keys inside menu 6 before "0", cli args, extra: "cmat" | "fch" | None)
    "m_drop_H2O": ("H2O.fch", ["-4", "1"], ["--drop-atoms", "1"], None),
    "m_keep_benzene": ("benzene.wfn", ["-3", "1-6"], ["--keep-atoms", "1-6"], None),
    "m_swapgtf_H2O": ("H2O.fch", ["11", "3,8", "1", "11", "4,20", "2", "11", "5,6", "3", "11", "9,30", "4", "11", "10,11", "5"],
                      ["--swap-gtf", "3,8,1", "--swap-gtf", "4,20,2", "--swap-gtf", "5,6,3", "--swap-gtf", "9,30,4", "--swap-gtf", "10,11,5"], None),
    "m_setgtf_benzene": ("benzene.wfn", ["21", "5", "2", "22", "6", "XXXX", "22", "7", "YZ", "23", "8", "0.5", "24", "9", "3", "0.123"],
                         ["--gtf-center", "5,2", "--gtf-type", "6;XXXX", "--gtf-type", "7;YZ", "--gtf-exp", "8,0.5", "--gtf-coef", "9,3,0.123"], None),
    "m_setcoef_gtf_benzene": ("benzene.wfn", ["25", "", "1", "-S", "1-3", "0.25"], ["--set-coef", "1;;1;-S;1-3;0.25"], None),
    "m_setcoef_gtf_H2O": ("H2O.fch", ["25", "1", "5-30", "", "P", "", "0.1"], ["--set-coef", "1;5-30;;P;;0.1"], None),
    "m_setcoef_bas_H2O": ("H2O.fch", ["25", "2", "", "2", "S", "1,4", "0"], ["--set-coef", "2;;2;S;1,4;0"], "cmat"),
    "m_occ_H2O": ("H2O.fch", ["26", "1-3", "1.5", "4", "+0.5", "5", "*0.5", "2", "i", "q"],
                  ["--occ", "1-3;1.5", "--occ", "4;+0.5", "--occ", "5;*0.5", "--occ", "2;i"], None),
    "m_occ_noa_O2": ("O2.fch", ["26", "noa"], ["--occ", "noa"], None),
    "m_occ_div_ethanol": ("ethanol_triplet.fch", ["26", "0", "/2", "q"], ["--occ", "0;/2"], None),
    "m_occ_odd_FOD": ("HNO2_FOD.molden.input", ["26", "0", "odd", "q"], ["--occ", "0;odd"], None),
    "m_orbtype_H2O": ("H2O.fch", ["27", "2-4", "1", "q"], ["--orbtype", "2-4;1"], None),
    "m_orbtype_all_O2": ("O2.fch", ["27", "0", "0", "q"], ["--orbtype", "0;0"], None),
    "m_energy_H2O": ("H2O.fch", ["28", "1-3", "2", "1.5", "4", "4", "1.1", "2", "0", "1", "1", "-3.6", "q"],
                     ["--energy", "1-3;2;1.5", "--energy", "4;4;1.1", "--energy", "2;0", "--energy", "1;1;-3.6"], None),
    "m_swaporb_H2O": ("H2O.fch", ["29", "3,7"], ["--swap-orb", "3,7"], None),
    "m_eneocc_eV_benzene": ("benzene.wfn", ["30", "1"], ["--ene-occ", "1"], None),
    "m_eneocc_Ha_O2": ("O2.fch", ["30", "2"], ["--ene-occ", "2"], None),
    "m_translate_H2O": ("H2O.fch", ["31", "1.0,2.0,3.0", "2", "31", "-0.5,0,0.25", "1"], ["--translate", "1.0,2.0,3.0;A", "--translate", "-0.5,0,0.25"], None),
    "m_translatedup_H2O": ("H2O.fch", ["32", "6,0,0", "2", "2"], ["--translate-dup", "6,0,0;2;A"], "fch"),
    "m_rotate_all_CH3Cl": ("CH3Cl_631+Gxx.fch", ["33", "0", "y"], ["--rotate-xyz", "0;coords"], "cmat"),
    "m_rotate_one_benzene": ("benzene.wfn", ["33", "5"], ["--rotate-xyz", "5"], None),
    "m_zeroinner_ethanol": ("ethanol_triplet.fch", ["34"], ["--zero-inner"], "fch"),
    "m_zeroinner_CH3Cl": ("CH3Cl_631+Gxx.fch", ["34"], ["--zero-inner"], "fch"),
    "m_invert_H2O": ("H2O.fch", ["36", "2,4-5"], ["--invert", "2,4-5"], "cmat"),
    "m_split_H2O": ("H2O.fch", ["37"], ["--split-spin"], "cmat"),
    "m_split_FOD": ("HNO2_FOD.molden.input", ["37"], ["--split-spin"], None),
    "m_aufbau_FOD": ("HNO2_FOD.molden.input", ["38"], ["--aufbau"], None),
    "m_aufbau_occ_ethanol": ("ethanol_triplet.fch", ["26", "9-12", "0.5", "q", "38"], ["--occ", "9-12;0.5", "--aufbau"], "fch"),
}
for name, (f, keys, args, extra) in MOD.items():
    k = ["6"] + keys + ["0"]
    a = list(args) + ["--write-wfn", "new.wfn"]
    files = ["new.wfn"]
    if extra == "cmat":
        k += ["5", "2"]
        a += ["--cmat", "Cmat.txt"]
        files.append("Cmat.txt")
    k += ["-1"]
    if extra == "fch":
        k += ["100", "2", "7", "new.fch", "0"]
        a += ["--write-fch", "new.fch"]
        files.append("new.fch")
    k += ["q"]
    case(name, f, k, a, files=files)
BUGFIX = {  # lines that differ because openMTF fixes a bug of the original (see docs/plans/P6R_ledger/README.md)
    "m_swaporb_H2O": "new.wfn:61",          # 29: MOocc(jorb)=enetmp
    "m_swapgtf_H2O": "new.wfn:33,53,64",    # 11: swapGTF's undeclared temp is single precision
}
for name, spec in BUGFIX.items():
    open(os.path.join(OUT, "cases", name, "bugfix.txt"), "w").write(spec + "\n")
print(len(MOD), "modification cases")

# ---- step 3: 6 -> 35 (keep/discard orbitals by irreducible representation); a copy of C6H5Br.mwfn with labels
labs = ["A1", "B1", "B2", "A2"]
src = open(os.path.join(EX, "C6H5Br.mwfn")).read().split("\n")
k = 0
for i, l in enumerate(src):
    if l.startswith("Sym="):
        src[i] = "Sym= " + labs[k % 4]
        k += 1
SYMF = os.path.join(INP, "C6H5Br_sym.mwfn")
open(SYMF, "w").write("\n".join(src))
IRR = {
    "m_irrep_discard_sym": (SYMF, ["35", "1", "2,4", "0"], ["--irrep", "1:2,4"]),
    "m_irrep_reverse_sym": (SYMF, ["35", "1", "3", "3", "0"], ["--irrep", "1:3;3"]),
    "m_irrep_recover_sym": (SYMF, ["26", "1-5", "0", "q", "35", "1", "1", "2", "1", "4", "0"], ["--occ", "1-5;0", "--irrep", "1:1;2;1:4"]),
    "m_irrep_q_C6H5Br": ("C6H5Br.mwfn", ["35", "1", "1", "0"], ["--irrep", "1:1"]),
}
for name, (f, keys, args) in IRR.items():
    case(name, f, ["6"] + keys + ["0", "-1", "q"], args + ["--write-wfn", "new.wfn"], files=["new.wfn"],
         block=[" Note: Only the orbitals that originally occupied", " 0 Save and return", "<blank>", " Note: Only the orbitals that originally occupied"])
print(len(IRR), "irrep cases")

# ---- step 4: 100 -> 5 / 11 / 17
n = 0
for f in ["ethanol_triplet.fch", "O2.fch", "C4H8-UNO.wfn"]:
    stem = f.replace(".", "_")
    END100 = "============ Other functions (Part 1) ============"
    if not f.startswith("C4H8"):  # C4H8-UNO.wfn is not unrestricted: only the error case below
        case("o5a_" + stem, f, ["100", "5", "1", "y", "0", "q"], ["--ab-overlap", "1;ovlpmat.txt"], files=["ovlpmat.txt"],
             block=["AFTER:2 Calculate overlap between alpha MOs and beta MOs", "If write overlap matrix", "<blank>", " Please wait..."])
    if f.startswith("C4H8"):
        case("o5b_" + stem, f, ["100", "5", "2", "0", "q"], ["--ab-overlap", "2"],
             block=[" Error: This function is only available", END100, "<blank>", " Error: This function is only available"])
    else:
        case("o5b_" + stem, f, ["100", "5", "2", "0", "q"], ["--ab-overlap", "2"],
             block=["AFTER:2 Calculate overlap between alpha MOs and beta MOs", END100, "<blank>", " Please wait..."])
    n += 2
for f, ij in (("H2O.fch", "3,5"), ("benzene.wfn", "17,21"), ("ethanol_triplet.fch", "13,40")):
    stem = f.replace(".", "_")
    case("o11_" + stem, f, ["100", "11", ij, "n", "0,0", "0", "q"], ["--orb-centroid", ij],
         block=[" Radial points:", "Do you want to add the two centroids", "<blank>|Progress:", " Radial points:"])
    n += 1
case("o11dummy_H2O_fch", "H2O.fch", ["100", "11", "3,5", "y", "0", "26", "2", "-1", "out.xyz", "-10", "0", "q"],
     ["--orb-centroid", "3,5;dummy", "--export-xyz", "out.xyz"], files=["out.xyz"])
for f in ["H2O.fch", "ethanol_triplet.fch", "C6H5Br.mwfn"]:
    stem = f.replace(".", "_")
    case("o17_" + stem, f, ["100", "17", os.path.join(OUT, "cases", "o17_" + stem, "Fock.txt"), "0", "q"], ["--fock-export", "Fock.txt"], files=["Fock.txt"])
    n += 1
print(n + 1, "100 -> 5/11/17 cases")

# ---- step 4: 100 -> 12 biorthogonalization (biortho.txt, biortho.fch)
BI = {
    "o12_occ_noene_ethanol": ("ethanol_triplet.fch", ["1", "0", "n"], "1;0"),
    "o12_all_gen_order_ethanol": ("ethanol_triplet.fch", ["2", "1", "y", "n"], "2;1;order"),
    "o12_occ_gen_O2": ("O2.fch", ["1", "1", "n", "n"], "1;1"),
    "o12_all_noene_O2": ("O2.fch", ["2", "0", "n"], "2;0"),
}
for name, (f, keys, spec) in BI.items():
    case(name, f, ["100", "12"] + keys + ["0", "q"], ["--write-mwfn", "S_orig.mwfn;2", "--biortho", spec], files=["biortho.txt", "biortho.fch"])
print(len(BI), "biortho cases")

# ---- step 4: 300 -> 6 orbital energies from a loaded Fock/KS matrix (synthetic files of the Fock cases above)
n = 0
E306 = {  # name: (file, Fock file, isel, extra keys after the Fock file (ENTER for the alpha-only warning), check fch)
    "o306_txt_H2O": ("H2O.fch", "fock_H2O_fch.txt", "3", [], True),
    "o306_mwfn_H2O": ("H2O.fch", "fock_H2O_fch.mwfn", "1", [], False),
    "o306_47_ethanol": ("ethanol_triplet.fch", "fock_ethanol_triplet_fch.47", "3", [], True),
    "o306_alphaonly_ethanol": ("ethanol_triplet.fch", "fock_ethanol_triplet_fch_alphaonly.txt", "2", [""], True),
}
for name, (f, fk, isel, extra, fch) in E306.items():
    path = os.path.join(INP, fk)
    keys = ["300", "6", path] + extra + [isel, "0"] + (["100", "2", "7", "new.fch", "0"] if fch else []) + ["q"]
    args = ["--orb-energy", f"{path};{isel}"] + (["--write-fch", "new.fch"] if fch else [])
    files = (["orbene.txt"] if isel in "13" else []) + (["new.fch"] if fch else [])
    case(name, f, keys, args, files=files, block=[" Evaluating orbital energies...", "0 Do nothing"])
    n += 1
case("o306_nobasis_benzene", "benzene.wfn", ["300", "6", "", "0", "q"], ["--orb-energy", "x;0"],
     block=[" Error: To use this function", "Press ENTER button to return"])
print(n + 1, "300 -> 6 cases")

# ---- step 4: 200 -> 21 Lowdin orthogonalization between occupied orbitals; checked through new.fch and new.wfn
n = 0
for f in ("H2O.fch", "benzene.fch", "O2.fch", "ethanol_triplet.fch"):
    stem = f.replace(".", "_")
    case("o221_" + stem, f, ["200", "21", "0", "100", "2", "7", "new.fch", "0", "6", "0", "-1", "q"],
         ["--lowdin-occ", "--write-fch", "new.fch", "--write-wfn", "new.wfn"], files=["new.fch", "new.wfn"])
    bf = os.path.join(OUT, "cases", "o221_" + stem, "bugfix.txt")
    if f in ("O2.fch", "ethanol_triplet.fch"):  # the original leaves Ptot stale for unrestricted wavefunctions (fixed)
        open(bf, "w").write("new.fch:@Total SCF Density\n")
    elif os.path.exists(bf):
        os.remove(bf)
    n += 1
case("o221_FOD_molden", "HNO2_FOD.molden.input", ["200", "21", "0", "q"], ["--lowdin-occ"],
     block=[" Error: Lowdin orthogonalization", " Done!"])
print(n + 1, "200 -> 21 cases")

# ---- step 4: 200 -> 16 natural orbitals from the density matrix of a .fch/.fchk (exported as new.mwfn)
n = 0
NO = {  # name: (file, keys after the density type, notype)
    "o216_H2O": ("H2O.fch", [], "1"),
    "o216_CH3Cl_fchk": ("CH3Cl.fchk", [], "1"),
    "o216_O2_t1": ("O2.fch", ["1"], "1"),
    "o216_O2_t2": ("O2.fch", ["2"], "2"),
    "o216_O2_t3": ("O2.fch", ["3"], "3"),
    "o216_ethanol_t1": ("ethanol_triplet.fch", ["1"], "1"),
    "o216_ethanol_t2": ("ethanol_triplet.fch", ["2"], "2"),
}
for name, (f, keys, t) in NO.items():
    case(name, f, ["200", "16", "SCF"] + keys + ["y", "0", "q"], ["--write-mwfn", "S_orig.mwfn;2", "--fch-no", f"SCF;{t};y"], files=["new.mwfn"],
         block=[" Loading density matrix...", "If next you intend", "<blank>"])
    bf = os.path.join(OUT, "cases", name, "bugfix.txt")
    if t != "2" and f in ("O2.fch", "ethanol_triplet.fch"):  # the original keeps MOtype 1 after UHF -> wfntype 3 (fixed: 0)
        open(bf, "w").write("new.mwfn:~Type=\n")
    elif os.path.exists(bf):
        os.remove(bf)
    n += 1
case("o216_noMP2_H2O", "H2O.fch", ["200", "16", "MP2", "", "0", "q"], ["--fch-no", "MP2;1"],
     block=[" Error: Unable to find", "Press ENTER button to return"])
case("o216_wfn_benzene", "benzene.wfn", ["200", "16", "", "0", "q"], ["--fch-no", "SCF;1"],
     block=[" Error: .fch/.fchk should be used", "Press ENTER button to return"])
print(n + 2, "200 -> 16 cases")

# ---- step 4: 200 -> 10 integrals between orbitals (orbint.txt; range 6 on screen)
n = 0
OI = {  # name: (file, type, range keys, cli spec)
    "o210_t1_occ_benzene": ("benzene.wfn", "1", ["1"], "1;1"),
    "o210_t2_occ_benzene": ("benzene.wfn", "2", ["1"], "2;1"),
    "o210_t3_occ_benzene": ("benzene.wfn", "3", ["1"], "3;1"),
    "o210_t4_occ_benzene": ("benzene.wfn", "4", ["1"], "4;1"),
    "o210_t5_occ_benzene": ("benzene.wfn", "5", ["1"], "5;1"),
    "o210_t2_all_H2O": ("H2O.fch", "2", ["3"], "2;3"),
    "o210_t3_occvir_H2O": ("H2O.fch", "3", ["2"], "3;2"),
    "o210_t4_same_H2O": ("H2O.fch", "4", ["4"], "4;4"),
    "o210_t5_range_H2O": ("H2O.fch", "5", ["5", "1,3", "2,6"], "5;5;1,3;2,6"),
    "o210_t1_occ_ethanol": ("ethanol_triplet.fch", "1", ["1"], "1;1"),
    "o210_t5_FOD": ("HNO2_FOD.molden.input", "5", [], "5;3"),
}
for name, (f, t, rk, spec) in OI.items():
    case(name, f, ["200", "10", t] + rk + ["0", "q"], ["--orb-int", spec], files=["orbint.txt"])
    n += 1
for name, (f, t) in {"o210_t1_pairs_H2O": ("H2O.fch", "1"), "o210_t4_pairs_H2O": ("H2O.fch", "4")}.items():
    case(name, f, ["200", "10", t, "6", "3,5", "2,2", "0,0", "0", "q"], ["--orb-int", f"{t};6;3,5;2,2"],
         block=["AFTER:Input 0,0 can exit", "Other functions (Part 2)", "Input index for the two|Input 0,0 can exit|<blank>"])
    n += 1
print(n, "200 -> 10 cases")

# ---- step 4: 100 -> 19 combining fragment wavefunctions (combine.wfn / combine.mwfn / combine.fch)
n = 0
W4 = [os.path.join(EX, "water_tetramer", "fch", f"{k}.fch") for k in (2, 3, 4)]
ETH = os.path.join(EX, "ETS-NOCV", "ethane")
CB = {  # name: (fragment 1, ifile, nfrag, other fragments, y/n answers for open-shell fragments, cli extra)
    "o119_wfn_water4": ("water_tetramer/fch/1.fch", "1", "4", W4, [], []),
    "o119_mwfn_water4": ("water_tetramer/fch/1.fch", "2", "4", W4, [], []),
    "o119_fch_water4": ("water_tetramer/fch/1.fch", "3", "4", W4, [], []),
    "o119_fch_ethane_flip": ("ETS-NOCV/ethane/CH3_1.fch", "3", "2", [os.path.join(ETH, "CH3_2.fch")], ["n", "y"], ["flip=2"]),
    "o119_mwfn_ethane": ("ETS-NOCV/ethane/CH3_1.fch", "2", "2", [os.path.join(ETH, "CH3_2.fch")], ["n", "n"], []),
    "o119_mwfn_mixed": ("ETS-NOCV/ethane/CH3_1.fch", "2", "2", [os.path.join(EX, "water_tetramer", "fch", "1.fch")], ["n"], []),
    "o119_fch_mixed": ("ETS-NOCV/ethane/CH3_1.fch", "3", "2", [os.path.join(EX, "water_tetramer", "fch", "1.fch")], ["n"], []),
    "o119_same_fch_ethane": ("ETS-NOCV/ethane/ethane.fch", "3", "-2", [os.path.join(ETH, "ethane.fch")], [], ["same"]),
    "o119_wfn_wfnfrags": ("water_tetramer/wfn/water1.wfn", "1", "2", [os.path.join(EX, "benzene.wfn")], [], []),
    "o119_same_mwfn_ethane": ("ETS-NOCV/ethane/ethane.fch", "2", "-2", [os.path.join(ETH, "ethane.fch")], [], ["same"]),
    "o119_same_wfn_CH3": ("ETS-NOCV/ethane/CH3_1.fch", "1", "-2", [os.path.join(ETH, "CH3_1.fch")], ["n", "y"], ["same", "flip=2"]),
}
for name, (f1, ifile, nf, others, yn, extra) in CB.items():
    out = {"1": "combine.wfn", "2": "combine.mwfn", "3": "combine.fch"}[ifile]
    case(name, f1, ["100", "19", ifile, nf] + others + yn + ["0", "q"], ["--combine", ";".join([ifile] + others + extra)],
         files=[out], block=["AFTER:Information of combined wavefunction:", "Dealing with",
                             "<blank>" + ("| Total number of orbitals:" if name.startswith("o119_same_") and ifile != "1" else ""),
                             " Total number of atoms:"])
    bf = os.path.join(OUT, "cases", name, "bugfix.txt")
    if name in ("o119_mwfn_mixed", "o119_same_mwfn_ethane"):  # the original's .mwfn is corrupted (MOtype 0 / 2*nbasis)
        open(bf, "w").write("combine.mwfn:*\n")
    elif os.path.exists(bf):
        os.remove(bf)
    n += 1
print(n, "100 -> 19 cases")

# ---- step 4: 100 -> 15 overlap between MOs of two monomers (wavefunction-file mode; ETS-NOCV example fragments)
n = 0
CO_ = os.path.join(EX, "ETS-NOCV", "COBH3")
IM = {  # name: (dimer, monomer 1, monomer 2, queries)
    "o115_ethane": ("ETS-NOCV/ethane/ethane.fch", os.path.join(ETH, "CH3_1.fch"), os.path.join(ETH, "CH3_2.fch"), ["5,5", "9,24", "99,1", "o"]),
    "o115_COBH3": ("ETS-NOCV/COBH3/COBH3.fch", os.path.join(CO_, "CO.fch"), os.path.join(CO_, "BH3.fch"), ["7,8", "1,99", "o"]),
}
for name, (dm, m1, m2, qs) in IM.items():
    case(name, dm, ["100", "15", m1, m2] + qs + ["q", "0", "q"], ["--intermol-ovlp", ";".join([m1, m2] + qs)], files=["ovlpint.txt"],
         block=[" Calculating the overlap matrix between MOs", "Other functions (Part 1)", "<blank>|Input e.g. 78,79|Input o can output"])
    n += 1
case("o115_badorder_COBH3", "ETS-NOCV/COBH3/COBH3.fch", ["100", "15", os.path.join(CO_, "BH3.fch"), os.path.join(CO_, "CO.fch"), "", "0", "q"],
     ["--intermol-ovlp", ";".join([os.path.join(CO_, "BH3.fch"), os.path.join(CO_, "CO.fch"), "q"])],
     block=["AFTER:Input wavefunction of monomer 2", "Press ENTER button to exit", "<blank>", " The number of basis functions in monomer 2"])
case("o115_badsum_COBH3", "ETS-NOCV/COBH3/COBH3.fch", ["100", "15", os.path.join(CO_, "CO.fch"), os.path.join(CO_, "CO.fch"), "", "0", "q"],
     ["--intermol-ovlp", ";".join([os.path.join(CO_, "CO.fch"), os.path.join(CO_, "CO.fch"), "q"])],
     block=[" Error: Sum of number of basis functions", "Press ENTER button to exit"])
print(n + 2, "100 -> 15 cases")

# ---- step 4: 200 -> 6 correspondence between orbitals of two wavefunctions (Becke grid)
n = 0
OC = {  # name: (present file, range 1, second file, range 2, queries)
    "o206_phenol_N+1": ("phenol.wfn", "", os.path.join(EX, "phenol_N+1.wfn"), "", ["10", "-1", "-2", "-3"]),
    "o206_phenol_631": ("phenol.wfn", "2,20", os.path.join(EX, "phenol_631Gxx.wfn"), "1,24", ["5", "99", "-1"]),
    "o206_H2O_m3": ("H2O.fch", "1,10", os.path.join(EX, "H2O_m3ub3lyp.wfn"), "", ["3", "-3", "-1"]),
}
for name, (f, r1, f2, r2, qs) in OC.items():
    files = [x for q, x in (("-1", "convmat.txt"), ("-2", "Snormmat.txt"), ("-3", "Snorm2mat.txt")) if q in qs]
    case(name, f, ["200", "6", r1, f2, r2] + qs + ["0", "0", "q"], ["--orb-corres", ";".join([f2, r1, r2] + qs)], files=files,
         block=[" The maximum deviation to normalization", "Other functions (Part 2)",
                "<blank>|Input the orbital index|Input -1 can|Input -2 can|Input -3 can|Input 0 can exit"])
    n += 1
print(n, "200 -> 6 cases")

# ---- step 4: 200 -> 17 Coulomb and exchange integrals between two orbitals (uniform grid, GTF mode)
n = 0
CX = {  # name: (orbitals, grid keys, cli grid, action keys, cli actions)
    "o217_H2CO_05": ("5,8", ["5", "0.5"], "5:0.5", ["1", "3"], ["1", "3"]),
    "o217_H2CO_04_self": ("2,2", ["5", "0.4"], "5:0.4", ["1", "3"], ["1", "3"]),
    "o217_H2CO_box_crit": ("6,7", ["7", "-5,-5,-6", "0.45,0.45,0.5", "23,23,25"], "7:-5,-5,-6,0.45,0.45,0.5,23,23,25",
                           ["2", "1E-8", "4", "1E-7", "1", "3"], ["2=1E-8", "4=1E-7", "1", "3"]),
}
SKIP17 = "|".join(["<blank>", "------- Calculate Coulomb", "0 Return", "1 Calculate Coulomb integral", "2 Set truncation",
                   "3 Calculate exchange integral", "4 Set truncation", "Input a value", "Calculating grid data",
                   "Calculating integrals", "Calculation took up", "Progress", "<dropmid:zzzz>"])
for name, (ij, gk, gc, ak, ac) in CX.items():
    case(name, "H2CO.wfn", ["200", "17", ij] + gk + ak + ["0", "0", "q"], ["--coul-exc", ";".join([ij, gc] + ac)],
         block=[" Coordinate of origin in X,Y,Z is", "Other functions (Part 2)", SKIP17, "", "skip_ours"])
    n += 1
print(n, "200 -> 17 cases")

# ---- step 5: 200 -> 2 atomic and bond dipole moments in Hilbert space
n = 0
SKIP22 = "|".join(["<blank>", "----- Atomic and bond dipole", "0 Return", "1 Output atomic dipole", "2 Output bond dipole",
                   "3 Output atomic overall", "10 Export entire", "Input the atom index", "Note: Input 0 can return",
                   "Input index of two atoms", "Note: Input q can return"])
for f in ("benzene.fch", "H2O.fch", "ethanol_triplet.fch"):
    stem = f.replace(".", "_")
    case("o202_" + stem, f, ["200", "2", "1", "-1", "2", "0", "2", "b", "1,2", "q", "3", "-1", "0", "10", "0", "0", "q"],
         ["--atm-bond-dip", "1:-1;1:2;2:b;2:1,2;3:-1;10"], files=["dipmatx.txt", "dipmaty.txt", "dipmatz.txt"],
         block=[" Molecular nuclear dipole moment", "Other functions (Part 2)", SKIP22, "", "skip_ours"])
    n += 1
case("o202_nobasis_benzene", "benzene.wfn", ["200", "2", "", "0", "q"], ["--atm-bond-dip", "10"],
     block=[" Error: No basis function information", "Press ENTER button to return"])
print(n + 1, "200 -> 2 cases")

# ---- step 5: 300 -> 5 electric multipole moments and electronic spatial extent
n = 0
for f in ("benzene.fch", "H2O.fch", "ethanol_triplet.fch", "O2.fch", "CH3Cl.fchk", "acetic_acid.wfn", "benzene.wfn", "HNO2_FOD.molden.input",
          "C6H5Br.mwfn"):
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    case("o305_" + stem, f, ["300", "5", "0", "q"], ["--multipole"],
         block=[" X, Y, Z of center of positive charges", "Other functions (Part 3)"])
    n += 1
case("o305_ClF3_chg", "ClF3.chg", ["300", "5", "0", "q"], ["--multipole"],
     block=[" Note: Wavefunction information is not available", "Other functions (Part 3)"])
print(n + 1, "300 -> 5 cases")

# ---- step 6: 1000 -> 15/-15, 90, 91, 99, 100
n = 0
MAINMENU = '"q": Exit program gracefully'
for f in ("H2O.fch", "ethanol_triplet.fch"):
    stem = f.replace(".", "_")
    for sel in ("15", "-15"):
        case(f"o1015{'m' if sel == '-15' else ''}_" + stem, f, ["1000", sel, "6", "0", "5", "2", "-1", "q"],
             ["--orb-as-basis", sel, "--write-wfn", "new.wfn", "--cmat", "Cmat.txt"], files=["new.wfn", "Cmat.txt"])
        bf = os.path.join(OUT, "cases", f"o1015{'m' if sel == '-15' else ''}_" + stem, "bugfix.txt")
        if sel == "-15":  # the original uses S^1/2 instead of S^-1/2 (non-orthonormal orbitals; fixed)
            open(bf, "w").write("Cmat.txt:*\nnew.wfn:*\n")
        elif os.path.exists(bf):
            os.remove(bf)
        n += 1
case("o1015_nobasis_benzene", "benzene.wfn", ["1000", "15", "", "q"], ["--orb-as-basis", "15"],
     block=[" Error: The input file must contain basis function information!", "Press ENTER button to return"])
for name, (f, orb, frag) in {"o1090_benzene": ("benzene.fch", "21", "1-6"), "o1090_H2O": ("H2O.fch", "3", "1")}.items():
    case(name, f, ["1000", "90", orb, frag, "q"], ["--frag-nucatt", f"{orb};{frag}"],
         block=["AFTER:Input atomic indices to define the fragment", MAINMENU, "<blank>|Processing center", "", "skip_ours"])
    n += 1
for f in ("benzene.wfn", "H2O.fch"):
    stem = f.replace(".", "_")
    case("o1091_" + stem, f, ["1000", "91", "6", "0", "-1", "q"], ["--swap-occ-ene", "--write-wfn", "new.wfn"], files=["new.wfn"])
    n += 1
for f in ("Au_def2TZVP.fch", "Pt_lanl2.wfx", "H2O.fch"):
    stem = f.replace(".", "_")
    case("o1099_" + stem, f, ["1000", "99", "q"], ["--edf-info"], block=["AFTER:1303 Setup fractional calculus", MAINMENU, "<blank>"])
    n += 1
for f, types in (("benzene.fch", ["1", "2", "3"]), ("ethanol_triplet.fch", ["1", "2", "3"]), ("benzene.wfn", ["1"])):
    stem = f.replace(".", "_")
    for t in types:
        keys = ["1000", "100"] + ([t] if f.endswith(".fch") else []) + ["", "q"]
        case(f"o10100_{t}_" + stem, f, keys, ["--sanity", t],
             block=["AFTER:1303 Setup fractional calculus" if not f.endswith(".fch") else "AFTER:3 Check Tr(P*S)",
                    MAINMENU, "<blank>|Press ENTER button to continue"])
        n += 1
print(n + 1, "1000 menu cases")

# ---- step 6: 1000 -> 87 HF energy, 88/89 two-electron integrals (libcint here; original 2eint.f90 / naive_eri)
n = 0
for f in ("H2O.fch", "benzene.fch", "ethanol_triplet.fch", "O2.fch", "CH3Cl.fchk", "C6H5Br.mwfn", "HNO2_FOD.molden.input",
          "Au_def2TZVP.fch", "H2O.wfn" if os.path.exists(os.path.join(EX, "H2O.wfn")) else "acetic_acid.wfn", "benzene.wfn"):
    stem = f.replace(".molden.input", "_molden").replace(".", "_")
    case("o1087_" + stem, f, ["1000", "87", "q"], ["--hf-energy"],
         block=[" Nuclear repulsion (E_nn)", "Calculation took wall time"])
    n += 1
case("o1088_H2O", "H2O.fch", ["1000", "88", "1,2,3,4", "5,5,7,9", "12,30,8,20", "", "q"], ["--gtf-eri", "1,2,3,4;5,5,7,9;12,30,8,20"],
     block=[" Two-electron integral is", MAINMENU, "<blank>|Input four indices|Pressing ENTER", " Two-electron integral is", "skip_ours"])
case("o1088_benzene_wfn", "benzene.wfn", ["1000", "88", "1,10,50,100", "33,33,33,33", "", "q"], ["--gtf-eri", "1,10,50,100;33,33,33,33"],
     block=[" Two-electron integral is", MAINMENU, "<blank>|Input four indices|Pressing ENTER", " Two-electron integral is", "skip_ours"])
for t in ("1", "4"):  # the original accumulates into a shared variable in its OpenMP loop: compare 1 and 4 threads
    case(f"o1089_H2O_t{t}", "H2O.fch", ["1000", "10", t, "1000", "89", "3,3,5,5", "1,2,3,4", "5,6,5,6", "", "q"],
         ["--orb-eri", "3,3,5,5;1,2,3,4;5,6,5,6"],
         block=[" Two-electron integral is", MAINMENU, "<blank>|Input four indices|Pressing ENTER|Calculating...|Progress", " Two-electron integral is", "skip_ours"])
    n += 1
print(n + 2, "1000 -> 87/88/89 cases")

# ---- step 6: 1000 -> 17 promolecular wavefunction from examples/atomwfn (linked into the case folder: the original
# looks for ./atomwfn and copies it into ./wfntmp)
n = 0
ATW = os.path.join(EX, "atomwfn")
for f, yn in (("phenol.xyz", "y"), ("phenol.xyz", "n"), ("acrylonitrile.xyz", "y"), ("dopamine.xyz", "y"), ("anthracene.pdb", "y"),
              ("benzene.wfn", "y")):
    name = f"o1017_{yn}_" + f.replace(".", "_")
    if yn == "y" and not f.endswith(".wfn"):
        case(name, f, ["1000", "17", "y", "6", "0", "-1", "q"], ["--promol-wfn", ATW + ";y", "--write-wfn", "new.wfn"], files=["new.wfn"])
    elif f.endswith(".wfn"):  # the molecule has GTFs: the original requires equal GTF counts and stops otherwise
        case(name, f, ["1000", "17", "", "q"], ["--promol-wfn", ATW + ";y"],
             block=[" Error: The basis set used for calculating atoms", "Press ENTER button to exit", "", " Error: The basis set"])
    else:
        case(name, f, ["1000", "17", "n", "q"], ["--promol-wfn", ATW + ";n"],
             block=[" Done! Promolecular wavefunction information", "Reloading", "<blank>"])
    lk = os.path.join(OUT, "cases", name, "atomwfn")
    if not os.path.lexists(lk):
        os.symlink(ATW, lk)
    n += 1
print(n, "1000 -> 17 cases")

# ==== M3 step 1: main function 19 orbital localization (cases live in the M2 run folder, prefix l19_)
n = 0
L19 = {  # name: (file, option keys before the isel, isel keys, cli spec)
    "l19_pm_H2O": ("H2O.fch", [], ["1"], "isel=1"),
    "l19_pm_all_benzene": ("benzene.fch", [], ["2"], "isel=2"),
    "l19_pm_U_ethanol": ("ethanol_triplet.fch", [], ["1"], "isel=1"),
    "l19_lowdin_ene_scpa_H2O": ("H2O.fch", ["-6", "2", "-4", "1", "-9", "1"], ["2"], "isel=2;method=2;ene=1;comp=1"),
    "l19_boys_becke_nocore_benzene": ("benzene.fch", ["-6", "10", "-9", "3", "-5"], ["1"], "isel=1;method=10;comp=3;core=0"),
    "l19_pm_set_CH3Cl": ("CH3Cl_631+Gxx.fch", ["-10", "0.9,0.85", "-2", "1E-6"], ["3", "1", "5-13"], "isel=3;type=1;orbs=5-13;crit1c=0.9;crit2c=0.85;crit=1E-6"),
    "l19_becke_H2O": ("H2O.fch", ["-6", "3"], ["1"], "isel=1;method=3"),
    "l19_becke_set_CH3Cl": ("CH3Cl_631+Gxx.fch", ["-6", "3", "-9", "1"], ["3", "1", "5-13"], "isel=3;type=1;orbs=5-13;method=3;comp=1"),
    "l19_pm4_set_CH3Cl": ("CH3Cl_631+Gxx.fch", ["-7", "4"], ["3", "1", "5-13"], "isel=3;type=1;orbs=5-13;exp=4"),
    "l19_boys_U_set_ethanol": ("ethanol_triplet.fch", ["-6", "10", "-9", "0"], ["3", "3", "4-12"], "isel=3;type=3;orbs=4-12;method=10;comp=0"),
}
for name, (f, sk, yn, spec) in {"l19_cen_dip_H2O": ("H2O.fch", ["1"], "y", "isel=1;lmocen=2"),
                                 "l19_cen_dip_U_ethanol": ("ethanol_triplet.fch", ["1"], "y", "isel=1;lmocen=2"),
                                 "l19_cen_all_CH3Cl": ("CH3Cl_631+Gxx.fch", ["2"], "n", "isel=2;lmocen=1")}.items():
    case(name, f, ["19", "-8"] + sk + [yn, "q"], ["--orbloc", spec], files=["new.fch", "LMOcen.txt"] + (["LMOdip.txt"] if yn == "y" else []),
         block=[" Localizing", " Exporting localized orbitals", "<blank>|took up wall clock|Calculating intermediate|Progress", " Localizing", "skip_ours"])
    n += 1
for name, (f, ok, sk, spec) in L19.items():
    case(name, f, ["19"] + ok + sk + ["q"], ["--orbloc", spec], files=["new.fch"],
         block=[" Localizing", " Exporting localized orbitals", "<blank>|took up wall clock|Calculating intermediate|Progress", " Localizing", "skip_ours"])
    n += 1
print(n, "19 cases")

# ==== M3 step 2: main function 25 -> 6 / 6a / 6b  HOMA, Bird, HOMAc, HOMER (openmtf geom --homa)
n = 0
SK25 = "|".join(["<blank>", "-1 Return", "0 Start calculation for HOMA", "1 Adjust parameters for HOMA", "2 Start calculation for Bird",
                 "3 Adjust a and b parameters", "4 Adjust reference V parameter", "Input indices of the atoms", "(Input q can",
                 "HOMA / Bird aromaticity index", "Input two element indices", "e.g. 6,7,", "Set the parameter for how many",
                 "Set to which value", "------"])
A25 = {  # name: (file, keys after "25", cli actions)
    "a25_homa_bird_anthracene": ("anthracene.pdb", ["6", "0", "1,2,3,4,5,6", "9,15,14,13,11,10", "3,7,10,9,8,4", "q", "2", "1-6", "3,7,10,9,8,4", "q", "-1"],
                                 "homa:1,2,3,4,5,6/9,15,14,13,11,10/3,7,10,9,8,4;bird:1-6/3,7,10,9,8,4"),
    "a25_params_benzene": ("benzene.fch", ["6", "1", "6,6,1.40,250.0", "6,1,1.09,80", "q", "0", "1-6", "q", "3", "6,6,6.9,1.75", "q", "4", "6", "33.0",
                                          "2", "1,2,3,4,5,6", "q", "4", "3", "40", "-1"],
                           "homapar:6,6,1.40,250.0/6,1,1.09,80;homa:1-6;birdab:6,6,6.9,1.75;birdv:6,33.0;bird:1,2,3,4,5,6;birdv:3,40"),
    "a25_errors_benzene": ("benzene.fch", ["6", "0", "1,2,7", "q", "2", "1,2,3,4", "-1"], "homa:1,2,7;bird:1,2,3,4"),
    "a25_homac_homer_phenanthrene": ("phenanthrene.pdb", ["6a", "1,2,3,4,5,6", "8,9,11,13,14,15", "q", "6b", "3,7,10,9,8,4", "q"],
                                     "homac:1,2,3,4,5,6/8,9,11,13,14,15;homer:3,7,10,9,8,4"),
}
for name, (f, keys, acts) in A25.items():
    start = " Reference bond length" if acts.startswith("homac") else " Current reference"
    case(name, f, ["25"] + keys + ["0", "q"], ["--homa", acts], cmd="geom",
         block=[start, "Delocalization and aromaticity analyses", SK25])
    n += 1
print(n, "25 cases")

# ==== M3 step 3: main function 14 AdNDP (openmtf adndp FILE.out --actions ...)
n = 0
SK14 = "|".join(["<blank>", "-10 Return to main menu", "-2 Various other settings", "-1 Define exhaustive search list", "0 Pick out some candidate",
                 "1 Perform orbitals search", "2 Perform exhaustive search", "3 Set the number of centers", "4 Set occupation threshold",
                 "5 Show information of AdNDP", "6 Delete some AdNDP", "7 Visualize", "8 Visualize", "9 Export some AdNDP", "10 Export some candidate",
                 "11 Save current density", "12 Load saved density", "13 Show residual density", "14 Export AdNDP orbitals", "15 Evaluate and output",
                 "16 Evaluate and output energy", "Input indices of the candidate", "Note: If only inputting one number", "To pick out e.g.",
                 "Input atom indices", "Note: Input \"\"a\"\"", "Note: Input \"a\"", "Input a number", "Input orbital index range", "Note: The density of these",
                 "0 Return", "1 Switch if output detail", "2 Set maximum number of candidate", "3 Output current density matrix",
                 "Exemplificative commands", " : ", "Please input command"])
AD = {  # name: (file, keys after "14", actions)
    "ad_Li5": ("AdNDP/Li5+.out",
               # pick the unique 1.6501 3c candidate: candidates 2-7 are symmetry-equivalent (2Li3Li4Li / 2Li3Li5Li differ by
               # 7e-16), their order is decided by rounding noise in both programs (2026-12-06)
               ["2", "3", "3", "4", "0.5", "2", "0", "1", "5", "13", "11", "1", "1,2,3", "0", "1", "5", "12", "5", "-2", "3", "0", "-10"],
               "search;ncen:3;thres:0.5;search;pick:1;show;resid;save;comb:1,2,3;pick:1;show;load;show;dmnao"),
    "ad_B11": ("AdNDP/B11-.out",
               ["2", "2", "4", "1.85", "2", "0", "1-3,5", "0", "999", "", "5", "6", "2,3", "5", "13", "-10"],
               "search;search;thres:1.85;search;pick:1-3,5;pick:999;show;del:2,3;show;resid"),
    "ad_phenanthrene_list": ("AdNDP/phenanthrene.out",
                             ["-1", "de H", "list", "a 15", "d 1-3", "ae Zz", "x", "3", "2", "2", "0", "3", "-2", "1", "0", "-2", "2", "5", "0",
                              "1", "4,5", "13", "-10"],
                             "list:de H/list/a 15/d 1-3/ae Zz/x;ncen:2;search;pick:3;detail;nprint:5;comb:4,5;resid"),
    # 15 composition and 16 energies (Fock from the .47 file); picks end at boundaries of symmetry-equivalent groups
    "ad_Li5_comp_ene": ("AdNDP/Li5+.out",
                        ["2", "3", "3", "4", "0.5", "2", "0", "1", "15", "1", "9", "0", "16", EX + "/AdNDP/Li5+.47", "16", "-10"],
                        "search;ncen:3;thres:0.5;search;pick:1;comp:1,9;ene:" + EX + "/AdNDP/Li5+.47;ene:"),
    "ad_B11_comp": ("AdNDP/B11-.out",
                    ["2", "2", "4", "1.85", "2", "0", "1,2", "15", "1", "2", "12", "0", "16", "nofock.txt", "-10"],
                    "search;search;thres:1.85;search;pick:1,2;comp:1,2,12;ene:nofock.txt"),
    "ad_phenanthrene_comp_ene": ("AdNDP/phenanthrene.out",
                                 ["3", "2", "2", "0", "24", "15", "1", "24", "0", "16", EX + "/AdNDP/phenanthrene.47", "-10"],
                                 "ncen:2;search;pick:24;comp:1,24;ene:" + EX + "/AdNDP/phenanthrene.47"),
    # 14 AdNDP.mwfn (basis from the .fch beside the .out)
    "ad_Li5_mwfn": ("AdNDP/Li5+.out", ["2", "3", "3", "4", "0.5", "2", "0", "1", "14", "-10"], "search;ncen:3;thres:0.5;search;pick:1;mwfn"),
    "ad_phenanthrene_mwfn": ("AdNDP/phenanthrene.out", ["3", "2", "2", "0", "24", "14", "-10"], "ncen:2;search;pick:24;mwfn"),
    # 9/10 cube files of saved / candidate orbitals (setgrid 1; unique orbitals only)
    "ad_Li5_cube": ("AdNDP/Li5+.out", ["2", "3", "3", "4", "0.5", "2", "0", "1", "9", "1", "1", "-10"],
                    "search;ncen:3;thres:0.5;search;pick:1;cubesaved:1:1"),
    "ad_phenanthrene_cube": ("AdNDP/phenanthrene.out", ["3", "2", "2", "10", "1", "1,24", "0", "24", "9", "1", "1,24", "-10"],
                             "ncen:2;search;cubecandi:1:1,24;pick:24;cubesaved:1:1,24"),
}
for name, (f, keys, acts) in AD.items():
    case(name, f, ["14"] + keys + ["q"], ["--actions", acts], cmd="adndp",
         files=(["DMNAO.txt"] if "dmnao" in acts else []) + (["AdNDP.mwfn"] if "mwfn" in acts else []) +
         [f"{'AdNDPorb' if kk == 'cubesaved' else 'candiorb'}{int(i):04d}.cub" for a in acts.split(";") if a.startswith("cube")
          for kk, _, l in [a.split(":")[:3]] for i in l.split(",")],
         block=[" Number of electrons of this density matrix", MAINMENU, SK14, " Number of electrons of this density matrix", "skip_ours"])
    n += 1
print(n, "14 cases")

# ==== M3 step 4: main function 16 CDA/ECDA (openmtf cda COMPLEX --frags "F1;F2" --actions ...)
n = 0
C16 = EX + "/CDA/"
CD = {  # name: (complex, fragments, keys after the fragment paths, actions)
    "cd_COBH3": ("COBH3/COBH3.fch", ["COBH3/CO.fch", "COBH3/BH3.fch"],
                 ["2", "7", "1,5", "99", "2,99", "3,1", "0", "3", "4", "6", "9", "", "10", "0.01", "0", "-3", "0.01", "0", "-2", "0", "-2"],
                 "comp:7/1,5/99/2,99/3,1;cofo;ovlp;dec:9=/10=0.01;thres:0.01;cda;out;cda;out"),
    "cd_CH3NH2": ("CH3NH2/CH3NH2.fch", ["CH3NH2/CH3.fch", "CH3NH2/NH2.fch"],
                  ["n", "y", "2", "5", "2,3", "0", "6", "5", "", "0", "3", "4"],
                  "flip=n;flip=y;comp:5/2,3;dec:5=;cofo;ovlp"),
    "cd_CH3CH3_UKS": ("CH3CH3/ethane.fch", ["CH3CH3/CH3_1_UKS.fch", "CH3CH3/CH3_2_UKS.fch"],
                      ["n", "y", "2", "9", "0", "-2", "6", "9", "0.0001", "0", "-2"], "flip=n;flip=y;comp:9;out;dec:9=0.0001;out"),
    "cd_CH3CH3_RO": ("CH3CH3/ethane.fch", ["CH3CH3/CH3_1.fch", "CH3CH3/CH3_2.fch"], ["2", "9", "0"], "comp:9"),
    "cd_COBH3_ORCA": ("COBH3_ORCA/COBH3.molden", ["COBH3_ORCA/CO.molden", "COBH3_ORCA/BH3.molden"], ["2", "11", "0"], "comp:11"),
    "cd_Pt_badorder": ("Pt(NH3)2Cl2/Pt(NH3)2Cl2.fch", ["Pt(NH3)2Cl2/Pt.fch", "Pt(NH3)2Cl2/(NH3)2.fch", "Pt(NH3)2Cl2/Cl2.fch"], [""], ""),
    "cd_Pt": ("Pt(NH3)2Cl2/Pt(NH3)2Cl2.fch", ["Pt(NH3)2Cl2/Pt.fch", "Pt(NH3)2Cl2/Cl2.fch", "Pt(NH3)2Cl2/(NH3)2.fch"],
              ["0", "1,2", "0", "1,4", "1", "2,3", "6", "1,3", "5", "", "0", "2", "3,2", "0"],
              "cda:1,2;cda:1,4;full:2,3;dec:1,3:5=;comp:3,2"),
}
for name, (cx, frs, keys, acts) in CD.items():
    files = [f for f, k in (("coFO.txt", "cofo"), ("ovlpint.txt", "ovlp"), ("CDA.txt", "out")) if k in acts]
    case(name, C16 + cx, ["16", str(len(frs))] + [C16 + f for f in frs] + keys + (["q"] if "badorder" in name else ["-1", "q"]),
         ["--frags", ";".join(C16 + f for f in frs), "--actions", acts], cmd="cda", files=files,
         block=[" Citation of generalized CDA", MAINMENU, "e.g. C:\\mol\\CO.fch", " Citation of generalized CDA", "skip_ours"])
    n += 1
print(n, "16 cases")

# ==== M4 step 1: main function 21 -> 1 EDA-FF (openmtf geom FILE --eda-ff "ACTIONS"); data files of the example are
# linked into the case folder and its cpp/ subfolder (both programs read mollist.txt etc. from the current folder)
n = 0
EFF = EX + "/EDA/EDA_FF/"
SK21 = "|".join(["============ Energy decomposition analysis ============", "1 Energy decomposition analysis based on molecular forcefield",
                 "2 Shubin Liu's energy decomposition analysis", "3 sobEDA and sobEDAw", "4 Analysis of atomic contribution to dispersion energy", "0 Return", " (2023))"])
water_chg = ""  # dimer.mol coordinates with the water.txt charges (UFF needs charges from the input file)
for l in open(EFF + "waterdimer/dimer.mol").read().split("\n")[4:10]:
    t = l.split()
    water_chg += f"{t[3]:2s}{float(t[0]):12.6f}{float(t[1]):12.6f}{float(t[2]):12.6f}{(-0.737121 if t[3] == 'O' else 0.368560):15.10f}\n"
EFFC = {  # name: (input, {file: link target or text}, keys after "21","1", actions)
    "eff_water_amber": (EFF + "waterdimer/dimer.mol", {"mollist.txt": EFF + "waterdimer/mollist.txt", "water.txt": EFF + "waterdimer/water.txt"},
                        ["1", "", "2", "2", "1-3", "4-6", "3", "", "4", "-3", "-4", "1", "-2", "2", "1"],
                        "start;frag=1-3/4-6;load=;show;pairs;pqr;start;ele=2;start"),
    "eff_water_uff": ("dimer.chg", {"dimer.chg": water_chg}, ["-1", "1", "4", "2", "2", "1,2,3", "4-6", "4", "1", "-2", "2", "-3", "1"],
                      "vdw=1;show;frag=1,2,3/4-6;show;start;ele=2;pairs;start"),
    "eff_C3GC": (EFF + "C3GC/C3GC.xyz", {"fragdef.txt": "1-13\n14-29\n30-101\n", "mollist.txt": "C.txt 1\nG.txt 1\nC3.txt 1\n",
                                       "C.txt": EFF + "C3GC/C.txt", "G.txt": EFF + "C3GC/G.txt", "C3.txt": EFF + "C3GC/C3.txt"},
                 ["2", "0", "", "3", "", "-4", "-3", "1"], "fragfile=;load=;pqr;pairs;start"),
}
for name, (inp, data, keys, acts) in EFFC.items():
    d = os.path.join(OUT, "cases", name)
    for sub in (d, os.path.join(d, "cpp")):
        os.makedirs(sub, exist_ok=True)
        for fn, v in data.items():
            pth = os.path.join(sub, fn)
            if os.path.lexists(pth):
                os.remove(pth)
            if v.startswith("/"):
                os.symlink(v, pth)
            else:
                open(pth, "w").write(v)
    files = ["interatm.txt"] * ("pairs" in acts) + [f"atmint_{k}.pqr" for k in ("tot", "ele", "rep", "disp", "vdW")] * ("pqr" in acts)
    case(name, inp if inp.startswith("/") else os.path.join(d, inp), ["21", "1"] + keys + ["0", "0", "q"], ["--eda-ff", ";".join(a for a in acts.split(";"))],
         cmd="geom", files=files, block=[" If this analysis is employed in your work", MAINMENU, SK21, " If this analysis is employed in your work", "skip_ours"])
    n += 1
print(n, "21 EDA-FF cases")

# ==== M4 step 1: 21 -> 2 EDA-SBL (openmtf modwfn FCH --eda-sbl GAUSSIAN.out)
n = 0
SBL = EX + "/EDA/EDA_SBL/"
for name, fch, out, extra in (("sbl_staggered", "ethane_staggered.fch", "ethane_staggered.out", []),
                              ("sbl_eclipsed", "ethane_eclipsed.fch", "ethane_eclipsed.out", []),
                              ("sbl_noET", "ethane_eclipsed.fch", "ethane_eclipsed.gjf", [""])):
    case(name, SBL + fch, ["21", "2", SBL + out] + extra + ["0", "q"], ["--eda-sbl", SBL + out],
         block=[" Citation: J. Chem. Phys., 126", MAINMENU, SK21 + "|Progress:|<blank>", " Citation: J. Chem. Phys., 126", "skip_ours"])
    n += 1
print(n, "21 EDA-SBL cases")

# ==== M4 step 2: main function 22 CDFT (openmtf cdft FILE --actions ...); N/N+1/N-1 wavefunctions linked as N.wfn,
# N+1.wfn, N-1.wfn into the case folder and cpp/ (both programs look for them in the current folder)
n = 0
SK22 = "|".join(["Progress:", "Calculation took up", "Unique GTFs", "Initializing LIBRETA", "LIBRETA library has been",
                 "NOTE: The ESP evaluation code", "Calculation of grid data took up", "Note: A set of grid data is presented in memory", "<blank>"])
CDF = {  # name: (input, link states, keys after "22", actions)
    "cdft_phenol": ("phenol.wfn", True,
                    ["2", "3", "1", "5", "6", "-1", "0.5", "7", "8", "0", "10", "y", "9", "1", "5", "6", "7", "8", "0", "-3", "", "", "-1"],
                    "indices;fukui=1/5/6/-1,0.5/7/8;bdd=y;fukuipot=1/5/6/7/8;degen=;wcubic"),
    "cdft_benzene_ow": ("benzene.fch", False, ["5", "4", "0.05", "5", "6", "8", "7", "1", "5", "6", "-1", "2", "7", "8", "0", "-3", "", ""],
                        "owweights;delta=0.05;owweights;owcond;superdeloc;owgrid=1/5/6/-1,2/7/8;degen="),
    "cdft_wfn_ow_error": ("phenol.wfn", False, ["5", "", "8", "", "-2", "2"], "owweights;superdeloc;prog=2"),
    "cdft_ddd_benzene": ("benzene.fch", False, ["11", "2", "", "", "1,2", "1,4", "2,3", "q"], "ddd=2||1,2/1,4/2,3"),
}
for name, (inp, link, keys, acts) in CDF.items():
    d = os.path.join(OUT, "cases", name)
    for sub in (d, os.path.join(d, "cpp")):
        os.makedirs(sub, exist_ok=True)
        for fn, src in (("N.wfn", "phenol.wfn"), ("N+1.wfn", "phenol_N+1.wfn"), ("N-1.wfn", "phenol_N-1.wfn")):
            pth = os.path.join(sub, fn)
            if os.path.lexists(pth):
                os.remove(pth)
            if link:
                os.symlink(os.path.join(EX, src), pth)
    files = (["CDFT.txt"] * ("indices" in acts) + ["f+.cub", "f-.cub", "f0.cub", "DD.cub"] * ("fukui=" in acts) +
             ["BDD.txt", "BDD_sorted.txt"] * ("bdd=y" in acts) + ["f+P.cub", "f-P.cub", "f0P.cub", "DDP.cub"] * ("fukuipot" in acts) +
             ["OW_f+.cub", "OW_f-.cub", "OW_f0.cub", "OW_DD.cub"] * ("owgrid" in acts))
    case(name, inp, ["22"] + keys + ["0", "q"], ["--actions", acts, "--nthreads", "0"], cmd="cdft", files=files,
         block=[" !!! NOTE: If this module is used", MAINMENU, SK22, " !!! NOTE: If this module is used", "skip_ours"])
    n += 1
print(n, "22 CDFT cases")

# ==== M4 step 3: main function 23 ETS-NOCV (openmtf etsnocv COMPLEX --frags "F1;F2" --actions ...)
n = 0
NOC = EX + "/ETS-NOCV/"
NOCV = {  # name: (complex, fragments, keys after the fragment paths, actions)
    "nocv_COBH3": ("COBH3/COBH3.fch", ["COBH3/CO.fch", "COBH3/BH3.fch"],
                   ["-2", "0", "-4", "", "-3", "0.01", "0", "-5", "1", "7", "1", "", "2-3", "", "q", "8", "", "9", "", "10", "", "15", "14", "1", "4", "q"],
                   "genfock;print;export;thres=0.01;print;grid=1;pair=1/2-3;pauli;orbdef;edd;popvar;comp=1,4"),
    "nocv_ethane": ("ethane/ethane.fch", ["ethane/CH3_1.fch", "ethane/CH3_2.fch"], ["n", "y", "-2", "-4", ""], "flip=n;flip=y;genfock;export"),
    "nocv_ethene": ("ethene/ethene.fch", ["ethene/CH2_1.fch", "ethene/CH2_2.fch"], ["n", "y", "-2"], "flip=n;flip=y;genfock"),
    "nocv_C2H2_TS": ("C2H2_trimerization_TS/TS.fch", ["C2H2_trimerization_TS/1.fch", "C2H2_trimerization_TS/2.fch", "C2H2_trimerization_TS/3.fch"],
                     ["-2", "15"], "genfock;popvar"),
    "nocv_COBH3_orb": ("COBH3/COBH3.fch", ["COBH3/CO.fch", "COBH3/BH3.fch"], ["-5", "1", "6", "1", "", "6", "51", "", "-6", "2", "2,49", "q"],
                       "grid=1;orbcube=1;orbcube=51;pairdef=2:2,49"),
    "nocv_CrCH2": ("(CO)5CrCH2/(CO)5CrCH2.fch", ["(CO)5CrCH2/(CO)5Cr.fch", "(CO)5CrCH2/CH2.fch"], ["-2"], "genfock"),
}
for name, (cx, frs, keys, acts) in NOCV.items():
    files = (["NOCV.txt"] * ("export" in acts) + ["NOCVpair.cub"] * ("pair=" in acts) + ["Pauli.cub"] * ("pauli" in acts) +
             ["orb_def.cub"] * ("orbdef" in acts) + ["EDD.cub"] * ("edd" in acts) +
             [f"NOCV_{a.split('=')[1]}.cub" for a in acts.split(";") if a.startswith("orbcube=")])
    case(name, NOC + cx, ["23", str(len(frs))] + [NOC + f for f in frs] + keys + ["-10", "q"],
         ["--frags", ";".join(NOC + f for f in frs), "--actions", acts], cmd="etsnocv", files=files,
         block=[" How many fragments do you want to define for NOCV", MAINMENU, "Progress:|Note: All exponential functions|Unique GTFs|Calculation of grid data took up|<blank>", " How many fragments do you want to define for NOCV", "skip_ours"])
    n += 1
print(n, "23 ETS-NOCV cases")
