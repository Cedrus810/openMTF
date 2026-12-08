"""P6-R M6 cases (formats and third-party workflows). Uses the M1 harness:
  python3 make_cases.py OUT ; ls -d OUT/cases/<prefix>* | xargs -P 16 -I{} bash ../2026-12-05_P6R_M1/run_ref.sh {}
  python3 ../2026-12-05_P6R_M1/run_cpp.py OUT <CLI> [--only ...]"""
import os
import sys

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
BASIS_EXT = (".fch", ".fchk", ".mwfn", ".molden.input")
WFN_EXT = (".wfn", ".wfx") + BASIS_EXT


def case(name, inp, keys, cpp_args, files=(), block=None, cmd="export", expect_error=None):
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


def stem(f):
    return f.replace(".molden.input", "_molden").replace(".", "_")


def files_with(ext):
    return [f for f in sorted(os.listdir(EX)) if f.endswith(ext)]


# ---- step 1: file writers of 100 -> 2 (each writer: the file it writes, compared value by value)
OUT2 = ["0", "q"]  # back from 100 to the main menu, quit
STRUCT = ["benzene.fch", "phenanthrene.pdb", "DNA.pdb", "Urea.cif", "zeolite.cif", "COF_PBC.mol2", "graphene.fch",
          "ethanol_water.mol", "ClF3.chg", "polyyne.pqr", "helicene.xyz"]
n = 0
for f in STRUCT:
    if f.endswith(".chg"):  # ifiletype 4 (.chg only): 1 = pqr, -1 = pdb; a .pqr file is a pdb-type input (1 = pdb)
        case("x1q_" + stem(f), f, ["100", "2", "1", "new.pqr"] + OUT2, ["--format", "pqr", "--out", "new.pqr"], files=["new.pqr"])
        case("x1p_" + stem(f), f, ["100", "2", "-1", "new.pdb"] + OUT2, ["--format", "pdb", "--out", "new.pdb"], files=["new.pdb"])
        n += 2
    else:
        case("x1p_" + stem(f), f, ["100", "2", "1", "new.pdb"] + OUT2, ["--format", "pdb", "--out", "new.pdb"], files=["new.pdb"])
        n += 1
    case("x2_" + stem(f), f, ["100", "2", "2", "new.xyz"] + OUT2, ["--format", "xyz", "--out", "new.xyz"], files=["new.xyz"])
    case("x3_" + stem(f), f, ["100", "2", "3", "new.chg"] + OUT2, ["--format", "chg", "--out", "new.chg"], files=["new.chg"])
    case("x31_" + stem(f), f, ["100", "2", "31", "new.cml"] + OUT2, ["--format", "cml", "--out", "new.cml"], files=["new.cml"])
    n += 3
for f in ["Urea.cif", "zeolite.cif", "COF_PBC.mol2", "COF_12000N2.cif", "indigo_crystal.pdb"]:
    case("x1a_" + stem(f), f, ["100", "2", "1a"] + OUT2, ["--format", "pdb-boundary", "--out", "mol.pdb"], files=["mol.pdb"])
    case("x33_" + stem(f), f, ["100", "2", "33", "new.cif"] + OUT2, ["--format", "cif", "--out", "new.cif"], files=["new.cif"])
    case("x34_" + stem(f), f, ["100", "2", "34", "new.gro"] + OUT2, ["--format", "gro", "--out", "new.gro"], files=["new.gro"])
    case("x27_" + stem(f), f, ["100", "2", "27", "POSCAR"] + OUT2, ["--format", "poscar", "--out", "POSCAR"], files=["POSCAR"])
    n += 4
for f in ["benzene.fch", "graphene.fch"]:  # gro of a system without cell; POSCAR refuses
    case("x34_" + stem(f), f, ["100", "2", "34", "new.gro"] + OUT2, ["--format", "gro", "--out", "new.gro"], files=["new.gro"])
    n += 1
case("x27_err_benzene_fch", "benzene.fch", ["100", "2", "27", ""] + OUT2, ["--format", "poscar", "--out", "POSCAR"],
     expect_error="POSCAR cannot be generated, because the loaded file does not contain cell information")
n += 1
for f in files_with(WFN_EXT):
    case("x4_" + stem(f), f, ["100", "2", "4", "new.wfx"] + OUT2, ["--format", "wfx", "--out", "new.wfx"], files=["new.wfx"])
    n += 1
# files with Cartesian basis functions (the ORCA .mkl refuses them) and with no Fock question for .47 (wfntype 3/4),
# from the first reference run (2026-12-07)
CART = {"benzene.fch", "biphenyl.fch", "butadiene.fch", "CH3Cl_631+Gxx.fch", "CH3Cl.fchk", "CH3CONH2.fch", "cycloheptatriene.fch",
        "ethanol_triplet.fch", "H2O2.fch", "H2O.fch", "H2O_iijj.fch", "Li6.fch", "N-phenylpyrrole.fch", "O2.fch", "oxirane.fchk",
        "phenanthrene.fch"}
NOFOCK = {"HNO2_FOD.molden.input"}
for f in files_with(BASIS_EXT):
    case("x6_" + stem(f), f, ["100", "2", "6", "new.molden"] + OUT2, ["--format", "molden", "--out", "new.molden"], files=["new.molden"])
    case("x9_" + stem(f), f, ["100", "2", "9", "new.mkl", "n"] + OUT2, ["--format", "mkl", "--out", "new.mkl"], files=["new.mkl"])
    if f in CART:
        case("x9o_" + stem(f), f, ["100", "2", "9", "new.mkl", "y", ""] + OUT2, ["--format", "mkl", "--orca", "--out", "new.mkl"],
             expect_error="Some basis functions are Cartesian type")
    else:
        case("x9o_" + stem(f), f, ["100", "2", "9", "new.mkl", "y"] + OUT2, ["--format", "mkl", "--orca", "--out", "new.mkl"], files=["new.mkl"])
    if f in NOFOCK:
        case("x8n_" + stem(f), f, ["100", "2", "8", "new.47"] + OUT2, ["--format", "47", "--out", "new.47"], files=["new.47"])
        n += 4
        continue
    case("x8_" + stem(f), f, ["100", "2", "8", "new.47", "1"] + OUT2, ["--format", "47", "--fock", "gen", "--out", "new.47"], files=["new.47"])
    case("x8n_" + stem(f), f, ["100", "2", "8", "new.47", "0"] + OUT2, ["--format", "47", "--out", "new.47"], files=["new.47"])
    n += 5
print(n, "step-1 file-writer cases")

# ---- step 1: grid-data writers (35 cube, 36 vti, 37 VASP) after main function 5 (rho, low-quality grid)
GRID = ["5", "1", "1", "0", "100", "2"]
for f in ["H2O.fch", "Urea.cif", "graphene.fch"]:
    if f == "Urea.cif":  # structure file: promolecular density (function 1 is not available without a wavefunction)
        continue
    g = ["grid", "--func", "1", "--quality", "low"]
    case("x35_" + stem(f), f, GRID + ["35", "new.cub"] + OUT2, g[1:] + ["--cube", "new.cub"], files=["new.cub"], cmd="grid")
    case("x36_" + stem(f), f, GRID + ["36", "new.vti", "n"] + OUT2, g[1:] + ["--vti", "new.vti"], files=["new.vti"], cmd="grid")
    case("x37_" + stem(f), f, GRID + ["37", ""] + OUT2, g[1:] + ["--vasp", "CHGCAR"], files=["CHGCAR"], cmd="grid")

# ---- bugfix.txt for periodic .47 (written once the original's new.47 exists): the original writes $OVERLAP as zeros
# (Sbas not generated for periodic systems) and a partly unfilled $DIPOLE; openMTF writes the image-sum overlap and the
# dipole integrals of the cell's functions (P6-R ledger, 2026-12-07)
for c in ("x8_graphene_fch", "x8n_graphene_fch"):
    p = os.path.join(OUT, "cases", c, "new.47")
    if not os.path.exists(p):
        continue
    lines, cur = [], None
    for i, l in enumerate(open(p).read().split("\n")):
        s = l.strip()
        if s in ("$OVERLAP", "$DIPOLE"):
            cur = s
            continue
        if s.startswith("$"):
            cur = None
            continue
        if cur:
            lines.append(i + 1)
    open(os.path.join(OUT, "cases", c, "bugfix.txt"), "w").write("new.47:" + ",".join(map(str, lines)) + "\n")

# ---- step 2: fixed-template input generators (100 -> 2 -> 10, 11, 13, 14, 16-21, 26; 1000 -> 13)
def qc(name, f, keys, args, files=(), **kw):
    case(name, f, ["100", "2"] + keys + OUT2, args, files=files, **kw)


TEMPLATE = "%chk=[name].chk\n%nprocshared=4\n#P PBE1PBE/def2SVP opt\n\ntemplate title [name]\n\n0 1\n[geometry]\n\n--Link1--\n%chk=[name].chk\n#P PBE1PBE/def2SVP geom=allcheck guess=read freq\n\n"
GUESS_ASK = {f for f in files_with(BASIS_EXT)}  # CObasa allocated; asked when wfntype <= 2
for f in ["benzene.fch", "ethanol_triplet.fch", "H2O.fch", "acetic_acid.wfn", "phenanthrene.pdb", "Urea.cif", "helicene.xyz",
          "COF_PBC.mol2", "ethanol_water.mol", "HNO2_FOD.molden.input"]:
    ask = ["n"] if f in GUESS_ASK and f != "HNO2_FOD.molden.input" else []
    qc("g10_" + stem(f), f, ["10", "new.gjf"] + ask, ["--format", "gjf", "--out", "new.gjf"], ["new.gjf"])
    if f in ("Urea.cif", "COF_PBC.mol2"):
        continue
    qc("g10z_" + stem(f), f, ["10", "zmat", "new.gjf"] + ask, ["--format", "gjf", "--zmat", "1", "--out", "new.gjf"], ["new.gjf"])
    qc("g10z2_" + stem(f), f, ["10", "zmat2", "new.gjf"] + ask, ["--format", "gjf", "--zmat", "2", "--out", "new.gjf"], ["new.gjf"])
for f in ["H2O.fch", "ethanol_triplet.fch", "O2.fch", "CO.fch"]:
    qc("g10g_" + stem(f), f, ["10", "new.gjf", "y"], ["--format", "gjf", "--guess", "--out", "new.gjf"], ["new.gjf"])
qc("g10c_benzene_fch", "benzene.fch", ["10", "custom", "1 2", "1,3-5,7", "new.gjf", "n"],
   ["--format", "gjf", "--custom", "1;2;1,3-5,7", "--out", "new.gjf"], ["new.gjf"])
qc("g10b_benzene_fch", "benzene.fch", ["10", "Bq", "0 1", "1-6", "new.gjf", "n"],
   ["--format", "gjf", "--bq", "0;1;1-6", "--out", "new.gjf"], ["new.gjf"])
for f in ["benzene.fch", "phenanthrene.pdb"]:
    n_ = "g10t_" + stem(f)
    qc(n_, f, ["10", "new.gjf"] + (["n"] if f.endswith(".fch") else []), ["--format", "gjf", "--template", "../template.gjf", "--out", "new.gjf"], ["new.gjf"])
    open(os.path.join(OUT, "cases", n_, "template.gjf"), "w").write(TEMPLATE)
for f in ["benzene.fch", "ethanol_triplet.fch", "acetic_acid.wfn", "phenanthrene.pdb", "O2.fch"]:
    ask = ["n"] if f.endswith(".fch") else []
    qc("g11_" + stem(f), f, ["11", "new.inp"] + ask, ["--format", "gamess", "--out", "new.inp"], ["new.inp"])
    qc("g13_" + stem(f), f, ["13", "new.nw"], ["--format", "nwchem", "--out", "new.nw"], ["new.nw"])
    qc("g16_" + stem(f), f, ["16"], ["--format", "mrcc", "--out", "MINP"], ["MINP"])
    qc("g17_" + stem(f), f, ["17"], ["--format", "cfour", "--out", "ZMAT"], ["ZMAT"])
    qc("g18_" + stem(f), f, ["18", "new.com"], ["--format", "molpro", "--out", "new.com"], ["new.com"])
    qc("g20_" + stem(f), f, ["20", "new.input"], ["--format", "molcas", "--out", "new.input"], ["new.input"])
    qc("g21_" + stem(f), f, ["21", "new.in"], ["--format", "qchem", "--out", "new.in"], ["new.in"])
    qc("g19_" + stem(f), f, ["19", "new.dal", "new.mol"] + ask, ["--format", "dalton", "--out", "new.dal", "--mol-out", "new.mol"], ["new.dal", "new.mol"])
    qc("g14_" + stem(f), f, ["14", "new.mop", "1"], ["--format", "mopac", "--out", "new.mop"], ["new.mop"])
for f in ["benzene.fch", "ethanol_triplet.fch"]:
    qc("g11g_" + stem(f), f, ["11", "new.inp", "y"], ["--format", "gamess", "--guess", "--out", "new.inp"], ["new.inp"])
qc("g14o_benzene_fch", "benzene.fch", ["14", "new.mop", "-1", "", "-2", "-3", "1,3-5", "4"],
   ["--format", "mopac", "--mopac", "method=4;eps=78.3553;mozyme;frozen=1,3-5", "--out", "new.mop"], ["new.mop"])
qc("g14s_benzene_fch", "benzene.fch", ["14", "new.mop", "-1", "4.9", "0", "1", "2"],
   ["--format", "mopac", "--mopac", "method=2;eps=4.9;task=1", "--out", "new.mop"], ["new.mop"])
qc("g14f_ethanol_triplet_fch", "ethanol_triplet.fch", ["14", "new.mop", "0", "3", "3"],
   ["--format", "mopac", "--mopac", "method=3;task=3", "--out", "new.mop"], ["new.mop"])
for f in ["sulfur_cc-pVTZ.fch", "CO.fch"]:
    for fm in ("1", "2"):
        qc(f"g19g{fm}_" + stem(f), f, ["19", "new.dal", "new.mol", "y", fm], ["--format", "dalton", "--dalton-guess", fm, "--out", "new.dal", "--mol-out", "new.mol"],
           ["new.dal", "new.mol"])
for f in ["Urea.cif", "graphene.fch", "benzene.fch", "zeolite.cif"]:
    qc("g26_" + stem(f), f, ["26", "new.inp"], ["--format", "qe", "--out", "new.inp"], ["new.inp"])
# 1000 -> 13: bndmat.txt written by 9 -> 1 (Mayer) in the same session, then gau.gjf
for f in ["H2O.fch", "benzene.fch", "ethanol_water.mol"]:
    if f.endswith(".mol"):
        continue
    case("g1013_" + stem(f), f, ["9", "1", "y", "0", "1000", "13", "0", "q"],
         ["--format", "bndmat-gjf", "--bndmat", "../bndmat.txt", "--out", "gau.gjf"], files=["gau.gjf"])

# ---- step 3: ORCA (100 -> 2 -> 12, "oi") and PSI4 (15, "pi") input generators
ORCA = {  # name: (file, menu keys after the path, --orca-input)
    "o_sp4": ("benzene.fch", ["4"], "level=4"),
    "o_optfreq_frz": ("benzene.fch", ["0", "4", "-3", "1,3", "5"], "task=4;frozen=1,3;level=5"),
    "o_dif_smd": ("ethanol_triplet.fch", ["-2", "-1", "ethanol", "6b"], "diffuse;smd=ethanol;level=6b"),
    "o_smd_water": ("H2O.fch", ["-1", "", "0", "2", "7c"], "smd;task=2;level=7c"),
    "o_cpcm": ("H2O.fch", ["-1", "c", "Toluene", "0", "3", "2"], "cpcm=Toluene;task=3;level=2"),
    "o_cpcm_custom": ("H2O.fch", ["-1", "c", "c", "80", "1.33", "3"], "cpcm-custom=80,1.33;level=3"),
    "o_cp7": ("PhenolDimer.wfn", ["0", "7", "1-13", "14-26", "4"], "task=7;frag1=1-13;frag2=14-26;level=4"),
    "o_cp-7_6b": ("PhenolDimer.wfn", ["0", "-7", "1-13", "14-26", "6b"], "task=-7;frag1=1-13;frag2=14-26;level=6b"),
    "o_md6a_v4": ("ethanol_water.mol", ["-11", "0", "0", "6a", "1"], "version=0;task=6a;level=1"),
    "o_md": ("benzene.fch", ["0", "6", "1b"], "task=6;level=1b"),
    "o_res_stab": ("O2.fch", ["-10", "16", "3000", "0", "9", "22"], "nprocs=16;maxcore=3000;task=9;level=22"),
    "o_mixbas": ("CH3Cl.fchk", ["-5", "1-2", "def2-QZVP", "Cl", "def2-TZVPD", "q", "5"], "basis=1-2:def2-QZVP|Cl:def2-TZVPD;level=5"),
    "o_efield": ("benzene.fch", ["-4", "1", "0.002,0,0.0015", "0", "20"], "efield=0.002,0,0.0015;level=20"),
    "o_ts_h": ("benzene.fch", ["0", "5", "-3", "H", "1b"], "task=5;frozen=H;level=1b"),
    "o_nmr5": ("benzene.fch", ["0", "8", "5"], "task=8;level=5"),
    "o_freq5_v4": ("benzene.fch", ["-11", "0", "0", "3", "5"], "version=0;task=3;level=5"),
    "o_opt22": ("benzene.fch", ["0", "2", "22"], "task=2;level=22"),
    "o_dif_opt22": ("benzene.fch", ["-2", "0", "4", "22"], "diffuse;task=4;level=22"),
    "o_ccsd": ("phenanthrene.pdb", ["10"], "level=10"),
    "o_dlpno13": ("helicene.xyz", ["13"], "level=13"),
    "o_eom24": ("H2O.fch", ["24"], "level=24"),
}
for nm, (f, keys, arg) in ORCA.items():
    ask = ["n"] if False else []
    qc(nm + "_" + stem(f), f, ["12", "new.inp"] + keys, ["--format", "orca", "--orca-input", arg, "--out", "new.inp"], ["new.inp"])
case("o_shortcut_oi_benzene_fch", "benzene.fch", ["oi", "new.inp", "4", "q"], ["--format", "orca", "--orca-input", "level=4", "--out", "new.inp"],
     files=["new.inp"])
qc("o_err_dif1_benzene_fch", "benzene.fch", ["12", "new.inp", "-2", "1", ""], ["--format", "orca", "--orca-input", "diffuse;level=1", "--out", "new.inp"],
   expect_error="Diffuse functions cannot be added to this level")
qc("o_err_cpsolv_benzene_fch", "benzene.fch", ["12", "new.inp", "-1", "", "0", "7", "1-6", "7-12", "4", ""],
   ["--format", "orca", "--orca-input", "smd;task=7;frag1=1-6;frag2=7-12;level=4", "--out", "new.inp"],
   expect_error="It is meaningless to perform counterpoise calculation")
ORCA_TEMPLATE = "! B3LYP def2-SVP\n%pal nprocs 4 end\n* xyz 0 1\n[geometry]\n*\n"
for f in ["benzene.fch"]:
    n_ = "o_tmpl_" + stem(f)
    qc(n_, f, ["12", "new.inp", "-100", "template.inp"], ["--format", "orca", "--template", "../template.inp", "--out", "new.inp"], ["new.inp"])
    open(os.path.join(OUT, "cases", n_, "template.inp"), "w").write(ORCA_TEMPLATE)
PSI4 = {
    "p_sp2": ("benzene.fch", ["2", "2"], "kind=2;level=2"),
    "p_sp_fch5": ("benzene.fch", ["2", "-1", "5"], "kind=2;fch;level=5"),
    "p_sp_fch1": ("ethanol_triplet.fch", ["2", "-1", "1"], "kind=2;fch;level=1"),
    "p_sp12": ("H2O.fch", ["2", "12"], "kind=2;level=12"),
    "p_sp22": ("H2O.fch", ["2", "22"], "kind=2;level=22"),
    "p_sp20": ("H2O.fch", ["2", "20"], "kind=2;level=20"),
    "p_opt10": ("H2O.fch", ["3", "10"], "kind=3;level=10"),
    "p_opt21": ("ethanol_triplet.fch", ["3", "21"], "kind=3;level=21"),
    "p_opt11": ("H2O.fch", ["3", "11"], "kind=3;level=11"),
    "p_opt9": ("phenanthrene.pdb", ["3", "9"], "kind=3;level=9"),
    "p_opt3": ("benzene.fch", ["3", "3"], "kind=3;level=3"),
    "p_opt4": ("benzene.fch", ["3", "4"], "kind=3;level=4"),
    "p_sapt3": ("PhenolDimer.wfn", ["1", "3", "1-13", "14-26"], "kind=1;level=3;frag1=1-13;frag2=14-26"),
    "p_sapt20": ("PhenolDimer.wfn", ["1", "20", "1-13", "14-26"], "kind=1;level=20;frag1=1-13;frag2=14-26"),
    "p_sapt1": ("PhenolDimer.wfn", ["1", "1", "14-26", "1-13"], "kind=1;level=1;frag1=14-26;frag2=1-13"),
}
for nm, (f, keys, arg) in PSI4.items():
    qc(nm + "_" + stem(f), f, ["15", "new.inp"] + keys, ["--format", "psi4", "--psi4", arg, "--out", "new.inp"], ["new.inp"])
case("p_shortcut_pi_benzene_fch", "benzene.fch", ["pi", "new.inp", "2", "4", "q"], ["--format", "psi4", "--psi4", "kind=2;level=4", "--out", "new.inp"],
     files=["new.inp"])
n_ = "p_tmpl_benzene_fch"
qc(n_, "benzene.fch", ["15", "new.inp", "-1", "template.inp"], ["--format", "psi4", "--template", "../template.inp", "--out", "new.inp"], ["new.inp"])
open(os.path.join(OUT, "cases", n_, "template.inp"), "w").write("memory 2 GB\nmolecule {\n0 1\n[geometry]\n}\nenergy('scf')\n")
qc("p_sp19_H2O_fch", "H2O.fch", ["15", "new.inp", "2", "19"], ["--format", "psi4", "--psi4", "kind=2;level=19", "--out", "new.inp"], ["new.inp"])
# PSI4 19 (ADC(2)): the original leaves the method name and basis unset (garbage in energy('...')); openMTF writes
# adc(2)/cc-pVTZ with frozen core (P6-R ledger, 2026-12-07)
if os.path.isdir(os.path.join(OUT, "cases", "p_sp19_H2O_fch")):
    open(os.path.join(OUT, "cases", "p_sp19_H2O_fch", "bugfix.txt"), "w").write("new.inp:*\n")

# ---- step 3: CP2K input generator (100 -> 2 -> 25 and the main-menu shortcut "cp2k"; cp2kmate.f90 outCP2Kinp).
# Each action is (cpp key=value, the original's menu inputs); the original gets "25", the path, the inputs, "0".
H2O_1D = "/home/kasuga/scratch/openMTF_p0/experiments/2026-12-07_P6R_M5/inputs/H2O_1d.fch"
os.makedirs(os.path.join(OUT, "inputs"), exist_ok=True)
CEFE = os.path.join(OUT, "inputs", "c2k_CeFeLiO.xyz")  # f, d, s, p elements and H for DFT+U
open(CEFE, "w").write("6\nCe Fe Li O H test\nCe 0.0 0.0 0.0\nFe 2.5 0.0 0.0\nLi 0.0 2.5 0.0\nO 0.0 0.0 2.0\nH 0.0 0.0 3.0\nH 1.0 1.0 3.0\n")


def M(kv, *menu):  # main-menu action
    return (kv, [str(x) for x in menu])


def O9(kv, *menu):  # -9 "Other settings" action in its own visit of the submenu
    return (kv, ["-9"] + [str(x) for x in menu] + ["0"])


def meth(n, *extra):
    return M("method=" + ",".join(str(x) for x in (n,) + extra), 1, n, *extra)


def rmeth(n):  # 1 -> 0 (toggle RI-HFX; the method menu is shown again) -> n
    return M(f"rihfx;method={n}", 1, 0, n)


def task(n, *extra):
    return M("task=" + "|".join(str(x) for x in (n,) + extra), -1, n, *extra)


def c2k(name, f, acts, out="new.inp", shortcut=False):
    kv = ";".join(a[0] for a in acts)
    menu = [x for a in acts for x in a[1]]
    nm = "c2k_" + name + "_" + stem(os.path.basename(f))
    args = ["--format", "cp2k", "--cp2k", kv, "--out", out]
    if shortcut:
        case(nm, f, ["cp2k", out] + menu + ["0", "q"], args, files=[out])
    else:
        qc(nm, f, ["25", out] + menu + ["0"], args, [out])
    return nm


B, E, W, U, Z, C, G = "benzene.fch", "ethanol_triplet.fch", "H2O.fch", "Urea.cif", "zeolite.cif", "COF_PBC.mol2", "graphene.fch"
n0 = 0
for f in [B, E, W, U, Z, C, G, H2O_1D, "DNA.pdb", "helicene.xyz", "Li6.fch", "Au_def2TZVP.fch"]:
    c2k("def", f, [])
c2k("shortcut", B, [], shortcut=True)
# methods (1); dispersion (3) where it selects another REFERENCE_FUNCTIONAL branch
for n in [1, -2, -3, 3, 4, 5, 6, -6, 7, -7, 8, -8, 9, -9, 10, -10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 21, 22, 25, 26, 27, 28,
          30, 31, 32, 40, 50, 100]:
    c2k(f"m{n}", B, [meth(n)])
c2k("m60g1", B, [meth(60, 1)])
c2k("m60g2", W, [meth(60, 2)])
c2k("m61g3", W, [meth(61, 3)])
c2k("m80", B, [meth(80, 33.5)])
c2k("m-80", B, [meth(-80, 60)])
c2k("m24", W, [meth(24)])  # unnamed RI entry: method kept, RI basis and HF exchange set
c2k("rihfx7", B, [rmeth(7)])
c2k("rihfx-6", W, [rmeth(-6)])
for n, d in [(4, 1), (12, 2), (13, 3), (15, 1), (3, 2), (16, 1), (18, 2), (14, 1), (-7, 2), (6, 3), (5, 5), (2, 5), (25, 1),
             (26, 2), (27, 1), (28, 2), (7, 1)]:
    c2k(f"m{n}d{d}", B, [meth(n), M(f"disp={d}", 3, d)])
c2k("d0", B, [M("disp=1", 3, 1), M("disp=0", 3, 0)])
# periodic variants of hybrids / RI / GW / RPA / semi-empirical / force field
c2k("m-6", U, [meth(-6)])
c2k("m8", U, [meth(8)])
c2k("m8", Z, [meth(8)])
c2k("m6kp", U, [M("kpoints=2,2,3", 8, "2,2,3"), meth(6)])
c2k("rihfx6", U, [rmeth(6)])
c2k("rihfx6kp", U, [M("kpoints=3,3,2", 8, "3,3,2"), rmeth(6)])
c2k("rihfx-8kp", G, [M("kpoints=4,4,1", 8, "4,4,1"), rmeth(-8)])
c2k("m60kp", U, [M("kpoints=2,2,2", 8, "2,2,2"), meth(60, 1)])
c2k("m22", U, [meth(22)])
c2k("m22", G, [meth(22)])
c2k("m20", H2O_1D, [meth(20)])
for n in [30, 31, 32, 40, 50, 100]:
    c2k(f"m{n}", U, [meth(n)])
c2k("m40", G, [meth(40)])
c2k("m50", G, [M("nrep=2,2,1", -9, 3, "2,2,1", 0), meth(50)])
c2k("m30none", B, [M("pbc=NONE", -7, "NONE"), meth(30)])
c2k("m100none", B, [M("pbc=NONE", -7, "NONE"), meth(100), task(3)])
c2k("m100rep", U, [meth(100), O9("nrep=2,1,3", 3, "2,1,3")])
c2k("m30ot", B, [meth(30), M("outerscf", 5)])
# basis sets (2)
for b in [-1, -2, -3, -4, -5, -6, 1, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 21, 22]:
    c2k(f"b{b}", B, [M(f"basis={b}", 2, b)])
c2k("b20m20", W, [meth(20), M("basis=20", 2, 20)])
c2k("berr", W, [meth(21), M("basis=3", 2, 3, "")])  # RI method with a non-RI basis: error, basis kept
c2k("b12m-6", B, [M("basis=12", 2, 12), meth(-6)])
c2k("b13ot", U, [M("basis=13", 2, 13), M("ot", 4)])
c2k("b4lri", W, [M("basis=4", 2, 4), O9("lrigpw", 20)])
c2k("bm28", W, [meth(28), M("disp=2", 3, 2)])
# tasks (-1) and task-specific options
for n in [2, 3, 4, 5, 6, 7, 8, 9, 10, 13, 14]:
    c2k(f"t{n}", B, [task(n)])
for n in [2, 4, 5, 6, 8, 10, 14]:
    c2k(f"t{n}", U, [task(n)])
c2k("t5", G, [task(5)])
c2k("t5keep", G, [task(5), M("keepcell", 11)])
c2k("t9", W, [task(9)])
c2k("t9b12", W, [M("basis=12", 2, 12), task(9)])
c2k("t10", G, [task(10)])
c2k("t11", "PhenolDimer.wfn", [task(11, "1-13", 0, 1, "14-17,19,21-26", 1, 2, 2)])
c2k("t11b", B, [task(11, "1-6", 0, 1, "7-12", 0, 1, 1)])
c2k("t15", W, [task(15, "1")])
c2k("t15b", B, [task(15, "1,3,5"), M("xassoc", 10), M("gw2x", 11)])
c2k("t15e", E, [task(15, "2"), M("xassoc", 10)])
c2k("t15u", U, [task(15, "2,10")])
c2k("t15then1", W, [task(15, "1"), task(1)])
c2k("t3opt", B, [task(3), M("optimizer=2", 10, 2), M("tight", 13), M("freeze=1,3,5", 9, "1,3,5")])
c2k("t3cg", B, [task(3), M("optimizer=3", 10, 3), M("freeze=optH", 9, "optH"), M("traj=2", -5, 2)])
c2k("t3dna", "DNA.pdb", [task(3), M("ot", 4)])
c2k("t3freezeerr", W, [task(3), M("freeze=2", 9, "1-5", "2")])
c2k("t3freeze14", "helicene.xyz", [task(3), M("freeze=1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,30,31,40", 9,
                                                   "1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,30,31,40")])
c2k("t3freeze24", "helicene.xyz", [task(3), M("freeze=1-12,14-25", 9, "1-12,14-25")])
c2k("t3freeze1", B, [task(3), M("freeze=4", 9, "4")])
c2k("t4cg", U, [task(4), M("optimizer=3", 10, 3), M("cellfix=XY", 11, "XY"), M("pressure=150", 12, 1, 150), M("tight", 13)])
c2k("t4lbfgs", U, [task(4), M("optimizer=2", 10, 2), M("ptens=1,3,250.4|2,2,-30", 12, 2, "1,3,250.4", "2,2,-30", "q")])
c2k("t4traj", Z, [task(4), M("traj=-2", -5, -2)])
c2k("t5raman", B, [task(5), M("raman", 13), M("vibmol", 10)])
c2k("t5kp", U, [task(5), M("kpoints=2,2,2", 8, "2,2,2")])
c2k("t6nvt", B, [task(6), M("thermostat=2", 10, 2), M("noscfinfo", 13), M("mdfreq=5", -6, 5), M("traj=3", -5, 3)])
for th, ba in [(1, 0), (3, 0), (4, 1), (0, 2), (2, 1), (1, 2)]:
    c2k(f"t6th{th}ba{ba}", U, [task(6), M(f"thermostat={th}", 10, th), M(f"barostat={ba}", 12, ba)])
c2k("t7tight", B, [task(7), M("tight", 13), M("freeze=1-2", 9, "1-2")])
c2k("t2tight", B, [task(2), M("tight", 13)])
c2k("t8freeze", B, [task(8), M("freeze=7-12", 9, "7-12")])
c2k("t13", U, [task(13)])
c2k("t14", B, [task(14), M("mdfreq=10", -6, 10)])
# TDDFT (15-21)
c2k("td", B, [M("tddft", 15, "n")])
c2k("tdmolden", B, [M("ot", 4), M("tddft=40", 15, "y", 40), M("nstates=10", 16, 10), M("triplet", 17)])
c2k("tdstda", B, [meth(6), M("tddft", 15, "n"), M("stda", 18), M("soc", 21)])
c2k("tdstda9", B, [meth(-9), M("tddft", 15, "n"), M("stda", 18)])
c2k("tdstda80", B, [meth(80, 40), M("tddft", 15, "n"), M("stda", 18)])
c2k("tdstda10", B, [meth(10), M("tddft", 15, "n"), M("stda", 18)])
c2k("tdstda", U, [M("tddft", 15, "n"), M("stda", 18)])
c2k("tdadmm", B, [meth(-7), M("tddft", 15, "n")])
c2k("tdadmmopt", B, [meth(-6), task(3), M("tddft", 15, "n"), M("stateforce=2", 20, 2)])
c2k("tdforce", W, [task(2), M("tddft", 15, "n"), M("stateforce=3", 20, 3), M("nto", 19)])
c2k("tdoff", W, [M("tddft", 15, "n"), M("tddft", 15)])
c2k("tdopen", E, [M("tddft", 15, "n"), M("triplet", 17)])
c2k("td5", W, [task(5), M("tddft", 15, "n")])
# main-menu options -7 .. -2 and 4-8
for d in ["NONE", "X", "Y", "Z", "XY", "XZ", "YZ", "xz"]:
    c2k(f"pbc{d}", B, [M(f"pbc={d}", -7, d)])
c2k("pbcenter", B, [M("pbc=", -7, "")])
c2k("pbcbad", B, [M("pbc=NONE", -7, "NONE"), M("pbc=abc", -7, "abc")])
c2k("pbcXY", G, [M("pbc=XY", -7, "XY")])
c2k("pbcX", H2O_1D, [M("pbc=X", -7, "X")])
c2k("pbcXYt9", B, [task(9), M("pbc=XY", -7, "XY")])
for q in range(1, 8):
    c2k(f"chg{q}", U, [M(f"charges={q}", -4, q) if q not in (4, 6) else M(f"charges={q}", -4, q, "")])
for q in [4, 6, 7]:
    c2k(f"chg{q}", B, [M(f"charges={q}", -4, q, "")])
for cb in ["1", "2", "3", "4", "5", "7", "-1"]:
    c2k(f"cube{cb}", B, [M(f"cube={cb}", -3, cb)])
c2k("cube6", B, [M("cube=6,-1,5", -3, 6, -1, 5)])
c2k("molden", B, [M("molden", -2)])
c2k("molden", U, [M("molden", -2)])
c2k("moldenkp", U, [M("kpoints=2,2,2", 8, "2,2,2"), M("molden", -2)])
c2k("moldenoff", W, [M("molden", -2), M("molden", -2)])
for mx in range(1, 6):
    c2k(f"mix{mx}", B, [M(f"mixing={mx}", 5, mx)])
c2k("ot", B, [M("ot", 4)])
c2k("otouter", B, [M("ot", 4), M("outerscf", 5)])
c2k("otback", B, [M("ot", 4), M("ot", 4)])
c2k("oterrkp", U, [M("kpoints=2,1,1", 8, "2,1,1"), M("ot", 4, "")])
c2k("oterrsmear", U, [M("smear", 6), M("ot", 4, "")])
c2k("otkp", U, [M("ot", 4), M("kpoints=1,2,2", 8, "1,2,2")])
c2k("smear", B, [M("smear", 6)])
c2k("smearoff", B, [M("smear", 6), M("smear", 6)])
for st in [1, 2, 3, 4]:
    c2k(f"smear{st}", U, [M("smear", 6), M(f"smeartype={st},{300 + 100 * st}", 66, st, 300 + 100 * st)])
c2k("smearopen", E, [M("smear", 6), M("smeartype=2,1000", 66, 2, 1000)])
c2k("smear", Z, [M("smear", 6)])
c2k("sccs1", B, [M("sccs=1", 7, 1)])
c2k("sccs2", U, [M("sccs=2", 7, 2)])
c2k("kp", U, [M("kpoints=4,4,5", 8, "4,4,5")])
c2k("kp", G, [M("kpoints=6,6,1", 8, "6,6,1")])
# -9 other settings
c2k("netchg", B, [O9("netchg=1", 1, 1), O9("multi=2", 2, 2)])
c2k("multi", W, [O9("multi=3", 2, 3)])
c2k("nrep", U, [O9("nrep=2,2,1", 3, "2,2,1")])
c2k("finexc", B, [O9("finexc", 4)])
c2k("cutoff", B, [O9("cutoff=500,60", 5, "500,60")])
c2k("moments", B, [O9("moments", 6)])
c2k("moments", U, [O9("moments", 6)])
c2k("vacNONE", B, [M("pbc=NONE", -7, "NONE"), O9("vacuum=6.5", 7, 6.5)])
c2k("vacNONEa", B, [M("pbc=NONE", -7, "NONE"), O9("psolver=2", 22, 2), O9("vacuum=7", 7, 7)])
for d, vals in [("X", "5.0,6.5"), ("Y", "4.2,7"), ("Z", "3,8"), ("XY", "9"), ("XZ", "10.5"), ("YZ", "11")]:
    c2k(f"vac{d}", B, [M(f"pbc={d}", -7, d), O9("vacuum=" + vals, 7, vals)])
c2k("vacXYZ", B, [O9("vacuum=8", 7)])  # XYZ: option 7 only prints a note (no value is read)
c2k("dftu", CEFE, [O9("dftu", 8)])
c2k("dftu", Z, [O9("dftu", 8)])
c2k("dftu", "Au_def2TZVP.fch", [O9("dftu", 8)])
c2k("dftu", "Li6.fch", [O9("dftu", 8)])
c2k("mag", B, [O9("mag=*C|1.5|7,9|-0.5", 9, "*C", 1.5, "7,9", -0.5, "q")])
c2k("mag2", B, [O9("mag=1,2|2|3|1|C_1 Cfoo|*h|0.5|5-6|1", 9, "1,2", 2, "3", 1, "C_1 Cfoo", "*h", 0.5, "5-6", 1, "q")])
c2k("magerr", B, [O9("mag=1,7|*Fe|2,4|0.75", 9, "1,7", "*Fe", "2,4", 0.75, "q")])
c2k("magq", E, [O9("mag=", 9, "q")])
c2k("magren", W, [O9("mag=O Ow|H Hw", 9, "O Ow", "H Hw", "q")])
c2k("magtd", B, [O9("mag=1|1", 9, "1", 1, "q"), M("tddft", 15, "n"), M("smear", 6)])
c2k("mag", Z, [O9("mag=*Si|0.3", 9, "*Si", 0.3, "q"), M("smear", 6)])
for pl in [0, 2, 3]:
    c2k(f"prt{pl}", B, [O9(f"printlevel={pl}", 10, pl)])
c2k("efield", B, [O9("efield=0.002,0,0.0015", 11, "0.002,0,0.0015")])
c2k("efield", U, [O9("efield=0,0,0.01", 11, "0,0,0.01")])
c2k("efieldnone", U, [M("pbc=NONE", -7, "NONE"), O9("efield=0.003,0.001,0", 11, "0.003,0.001,0")])
c2k("addedmos", B, [M("ot", 4), O9("addedmos=20", 12, 20)])
c2k("addedmos", E, [O9("addedmos=-1", 12, -1)])
c2k("center", B, [O9("center", 13)])
c2k("center", U, [O9("center", 13), O9("center", 13), O9("center", 13)])
c2k("orbene", E, [O9("orbene", 14)])
c2k("sbas", B, [O9("sbas", 15), O9("ksbas", 16)])
c2k("hyperfine", E, [O9("hyperfine", 18)])
c2k("cdft1", B, [O9("cdft=1-6/3/-0.5", 19, 1, "1-6", 3, -0.5)])
c2k("cdft3", E, [O9("cdft=1,2/1/0.25|3-5,8/2/1.5|1,3,5,7,9/4/0", 19, 3, "1,2", 1, 0.25, "3-5,8", 2, 1.5, "1,3,5,7,9", 4, 0)])
c2k("cdft0", B, [O9("cdft=1-6/3/-0.5", 19, 1, "1-6", 3, -0.5), O9("cdft=0", 19, 0)])
c2k("lrigpw", U, [O9("lrigpw", 20)])
c2k("lsscf", B, [M("ot", 4), O9("lsscf", 21)])
c2k("lsscfoff", B, [O9("lsscf", 21), O9("lsscf", 21)])
for ps in [1, 2, 3, 4]:
    c2k(f"ps{ps}", B, [M("pbc=NONE", -7, "NONE"), O9(f"psolver={ps}", 22, ps)])
c2k("ps3t10", B, [task(10), M("pbc=XZ", -7, "XZ"), O9("psolver=3", 22, 3)])
c2k("ps4", Z, [O9("psolver=4", 22, 4)])
c2k("ps2", U, [O9("psolver=2", 22, 2)])
for dc in [1, 2, 3]:
    c2k(f"dip{dc}", U, [O9(f"dipcorr={dc}", 23, dc)])
c2k("pdos", U, [O9("pdos", 24)])
c2k("gcscf", U, [O9("gcscf", 25)])
c2k("gcscf", Z, [O9("gcscf", 25)])
c2k("gcscfoff", U, [O9("gcscf", 25), O9("gcscf", 25)])
c2k("gcscf", G, [O9("gcscf", 25)])  # 2D and isolated: DIST_EDGE of the original uses the loaded cellv3 (bugfix below)
c2k("gcscf", B, [O9("gcscf", 25)])
c2k("struct", U, [O9("structfile", 30)])
c2k("struct", B, [O9("structfile", 30)])
c2k("struct", "helicene.xyz", [O9("structfile", 30)])
c2k("struct", "phenanthrene.pdb", [O9("structfile", 30), meth(100)])
c2k("struct", H2O_1D, [O9("structfile", 30)])
c2k("struct", CEFE, [O9("structfile", 30)])
# convergence-test templates (output name) and several options together
c2k("cutconv", U, [], out="cutconv.inp")
c2k("cutconvp", B, [O9("printlevel=1", 10, 1)], out="cutconv.inp")
c2k("kpconv", U, [], out="kpconv.inp")
c2k("kpconvkp", G, [M("kpoints=3,3,1", 8, "3,3,1")], out="kpconv.inp")
c2k("combo", E, [meth(-6), M("disp=2", 3, 2), task(3), M("charges=3", -4, 3), M("cube=1", -3, 1), M("molden", -2),
                 O9("orbene", 14), O9("pdos", 24), M("freeze=1,4", 9, "1,4")])
c2k("combo", U, [M("basis=3", 2, 3), M("smear", 6), M("mixing=4", 5, 4), M("kpoints=2,2,2", 8, "2,2,2"), task(4),
                 M("charges=7", -4, 7), O9("finexc", 4), O9("hyperfine", 18), O9("sbas", 15)])

# bugfix.txt of the CP2K cases (written once the original's new.inp exists; P6-R ledger, 2026-12-07):
# - PM6 (1 -> 40): cp2kmate.f90:1091 tests isel (main-menu selection) instead of isel2, so PM6 keeps Broyden mixing;
#   openMTF sets direct mixing as intended (MAX_DIIS/EPS_DIIS lines inserted under OT): whole file
# - 2 with an RI method and a non-RI basis (error branch): the basis list loops (1110-1119) use ibas as loop variable,
#   leaving ibas=20 (cc-DZ) instead of the previous basis; openMTF keeps the previous basis
# - -9 -> 30 (coordinate file): c200tmp is reused for the input file's name (1465), so WFN_RESTART_FILE_NAME (1796/1798)
#   and the .tdwfn line (3027) name the input file instead of the project; openMTF uses the project name
# - -9 -> 25 (GCSCF) on 2D/isolated systems: DIST_EDGE (2912) uses the loaded cellv3(3) (init_PBC's unit vector for 2D,
#   zero for isolated) instead of the cell written to &CELL; openMTF uses the written cell
def c2k_bugfix(name, pick):
    d = os.path.join(OUT, "cases", name)
    p = os.path.join(d, "new.inp")
    if not os.path.exists(p):
        return
    if pick == "*":
        open(os.path.join(d, "bugfix.txt"), "w").write("new.inp:*\n")
        return
    ls = [i + 1 for i, l in enumerate(open(p).read().split("\n")) if pick(l)]
    if not ls:
        return
    open(os.path.join(d, "bugfix.txt"), "w").write("new.inp:" + ",".join(map(str, ls)) + "\n")


for nm in os.listdir(os.path.join(OUT, "cases")):
    if not nm.startswith("c2k_"):
        continue
    a = open(os.path.join(OUT, "cases", nm, "cpp_args.txt")).read()
    if "method=40" in a:
        c2k_bugfix(nm, "*")
    elif nm.startswith("c2k_berr_"):
        c2k_bugfix(nm, lambda l: "cc-DZ" in l or "RI_DZ" in l)
    elif "gcscf" in a and ("graphene" in nm or "benzene" in nm):
        c2k_bugfix(nm, lambda l: "DIST_EDGE" in l)
    elif "structfile" in a:
        c2k_bugfix(nm, lambda l: "-RESTART." in l)
