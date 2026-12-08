"""P6-R M6 step 3 cases besides the ORCA/PSI4/CP2K generators (those are in make_cases.py): 22 -> 1 (CDFT state input
files). Same layout and harness as make_cases.py:
  python3 make_cases_s3.py OUT ; ls -d OUT/cases/cdg_* | xargs -P 16 -I{} bash ../2026-12-05_P6R_M1/run_ref.sh {}
  python3 ../2026-12-05_P6R_M1/run_cpp.py OUT <CLI> --only ..."""
import os
import sys

OUT = os.path.abspath(sys.argv[1])


def case(name, inp, keys, cpp_args, files=(), cmd="cdft", extra=None):
    d = os.path.join(OUT, "cases", name)
    os.makedirs(os.path.join(d, "cpp"), exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(keys) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(cpp_args) + "\n")
    open(os.path.join(d, "cmd.txt"), "w").write(cmd + "\n")
    open(os.path.join(d, "files.txt"), "w").write("\n".join(files) + "\n")
    for fn, txt in (extra or {}).items():  # input files the program reads from the current folder (both runs)
        open(os.path.join(d, fn), "w").write(txt)
        open(os.path.join(d, "cpp", fn), "w").write(txt)


END = ["0", "q"]
G3 = ["N.gjf", "N+1.gjf", "N-1.gjf"]
case("cdg_default_phenol_wfn", "phenol.wfn", ["22", "1", "", ""] + END, ["--actions", "gen="], G3)
case("cdg_kw_phenol_wfn", "phenol.wfn", ["22", "1", "PBE0/def2SVP", "0 2", "-1,1", "1 1"] + END, ["--actions", "gen=PBE0/def2SVP|0 2|-1,1|1 1"], G3)
case("cdg_wcubic_phenol_wfn", "phenol.wfn", ["22", "-1", "1", "", ""] + END, ["--actions", "wcubic;gen="], G3 + ["N-2.gjf"])
case("cdg_wcubic_q_phenol_wfn", "phenol.wfn", ["22", "-1", "1", "", "0 1", "-1 2", "1 2", "2 3"] + END,
     ["--actions", "wcubic;gen=|0 1|-1 2|1 2|2 3"], G3 + ["N-2.gjf"])
case("cdg_orca_phenol_wfn", "phenol.wfn", ["22", "-2", "2", "1", "", ""] + END, ["--actions", "prog=2;gen="], ["N.inp", "N+1.inp", "N-1.inp"])
case("cdg_orca_kw_phenol_wfn", "phenol.wfn", ["22", "-2", "2", "1", "PBE0 def2-TZVP", "0 1", "-1 2", "1 2"] + END,
     ["--actions", "prog=2;gen=PBE0 def2-TZVP|0 1|-1 2|1 2"], ["N.inp", "N+1.inp", "N-1.inp"])
BASIS = "C H O 0\n6-31G*\n****\n\n"
case("cdg_genbas_phenol_wfn", "phenol.wfn", ["22", "1", "B3LYP/gen", ""] + END, ["--actions", "gen=B3LYP/gen"], G3, extra={"basis.txt": BASIS})
case("cdg_degen_benzene_fch", "benzene.fch", ["22", "-3", "", "", "1", "", "", "-1 2", ""] + END, ["--actions", "degen;gen=||-1 2|"],
     ["N.gjf", "N+2.gjf", "N-2.gjf", "N+1.gjf"])
case("cdg_degen_both_benzene_fch", "benzene.fch", ["22", "-3", "", "", "1", "", "", "-1 2", "1 2"] + END, ["--actions", "degen;gen=||-1 2|1 2"],
     ["N.gjf", "N+2.gjf", "N-2.gjf", "N+1.gjf", "N-1.gjf"])

# 22 -> 12 -> 1 / 2: spin-polarized dual descriptor, five state<charge>_<multiplicity>.gjf files
def opsh_files(nspin, npa=1, npb=1, nqa=1, nqb=1):
    st = [(0, nspin), (-npa, nspin + npa), (-npb, nspin - npb), (nqa, nspin - nqa), (nqb, nspin + nqb)]
    return [f"state{c}_{m}.gjf" for c, m in st]


case("cdo_default_ethanol_triplet_fch", "ethanol_triplet.fch", ["22", "12", "2", "", "0", "0", "q"], ["--actions", "opsh-gen"], opsh_files(3))
case("cdo_degen_kw_O2_fch", "O2.fch", ["22", "12", "1", "", "", "", "", "2", "PBE0/def2SVP", "0", "0", "q"],
     ["--actions", "opsh-degen;opsh-gen=PBE0/def2SVP"], opsh_files(3, npa=1, nqa=2, npb=2, nqb=2))  # suggested values of the first reference run
case("cdo_degen_set_ethanol_triplet_fch", "ethanol_triplet.fch", ["22", "12", "1", "2", "1", "1", "2", "2", "B3LYP/gen", "0", "0", "q"],
     ["--actions", "opsh-degen=2,1,1,2;opsh-gen=B3LYP/gen"], opsh_files(3, npa=2, nqa=1, npb=1, nqb=2), extra={"basis.txt": BASIS})


# ---- readers of formats new in M6: NBO plot files (.31 + .32-.40) and GAMESS output (.gms); written back with 100 -> 2
def rd(name, inp, pre, fmt, out, extra_keys=(), cpp_main=None):
    keys = pre + ["100", "2", fmt[0], out] + list(extra_keys) + ["0", "q"]
    case(name, inp, keys, ["--format", fmt[1], "--out", out], [out], cmd="export")
    if cpp_main:
        open(os.path.join(OUT, "cases", name, "cpp_main.txt"), "w").write(cpp_main + "\n")


for x in ("37",):
    rd(f"rd31_{x}_wfn", "NH2COH.31", [x], ("5", "wfn"), "new.wfn", cpp_main=f"NH2COH.{x}")
    rd(f"rd31_{x}_wfx", "NH2COH.31", [x], ("4", "wfx"), "new.wfx", cpp_main=f"NH2COH.{x}")
rd("rdgms_fch", "UKS_cc-pVDZ.gms", [], ("7", "fch"), "new.fch")
rd("rdgms_wfn", "UKS_cc-pVDZ.gms", [], ("5", "wfn"), "new.wfn")
rd("rdgms_molden", "UKS_cc-pVDZ.gms", [], ("6", "molden"), "new.molden")


# ---- grid files (.vti, .dx, .grd, CHGCAR): loaded, then written as cube by 100 -> 2 -> 35 (openMTF: gridproc --option 0)
GI = os.path.join(OUT, "inputs")
for nm, f, pre, extra in [("rdg_vti", "H2O.vti", [], []), ("rdg_dx", "H2O.dx", [], []), ("rdg_grd", "H2O.grd", [], []),
                          ("rdg_chgcar_h2o", "H2O_fch/CHGCAR", ["n"], []), ("rdg_chgcar_h2o_rho", "H2O_fch/CHGCAR", ["y"], ["--chg-density"]),
                          ("rdg_chgcar_gra", "graphene_fch/CHGCAR", ["n"], [])]:
    case(nm, os.path.join(GI, f), pre + ["100", "2", "35", "new.cub", "0", "q"], ["--option", "0", "--export", "new.cub"] + extra, ["new.cub"],
         cmd="gridproc")


# ---- text files of other programs (readinfile plain-text branch): written back as .xyz (100 -> 2 -> 2) and .gjf
#      (100 -> 2 -> 10, which also carries the loaded charge and multiplicity)
EXM = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
TXT = {"gau_polar": "DFT_polar_freq.out", "gau_dmnao": "H2CO_DMNAO.out", "gau_irc": "IRC/DA_IRC.out", "gau_bodipy": "excit/BODIPY_S1_opt.out",
       "orcaout_at": "ETS-NOCV/AT/AT.out", "orcaout_tddft": "excit/g_factor/TDDFT_S0geom_ORCA.out", "orcainp_hno2": "HNO2_FOD.inp",
       "cp2k_diamond": "PBC/CP2K_diamond_2x2_DZVP-MOLOPT.inp",
       "qe_urea": os.path.join(OUT, "cases", "g26_Urea_cif", "new.inp"), "qe_zeolite": os.path.join(OUT, "cases", "g26_zeolite_cif", "new.inp"),
       "orcainp_mixbas": os.path.join(OUT, "cases", "o_res_stab_O2_fch", "new.inp"), "orcainp_cp": os.path.join(OUT, "cases", "o_cp7_PhenolDimer_wfn", "new.inp")}
for nm, f in TXT.items():
    p = f if f.startswith("/") else os.path.join(EXM, f)
    case("rdt_" + nm + "_xyz", p, ["100", "2", "2", "new.xyz", "0", "q"], ["--format", "xyz", "--out", "new.xyz"], ["new.xyz"], cmd="export")
    case("rdt_" + nm + "_gjf", p, ["100", "2", "10", "new.gjf", "0", "q"], ["--format", "gjf", "--out", "new.gjf"], ["new.gjf"], cmd="export")


# ---- 100 -> 6 SCF monitor: the table printed before the (GUI) graph
for nm, f in [("polar_static", "DFT_polar_static.out"), ("polar_freq", "DFT_polar_freq.out"), ("dpia", "excit/D-pi-A_get47.out"),
              ("irc", "IRC/DA_IRC.out")]:
    d = os.path.join(OUT, "cases", "scf_" + nm)
    case("scf_" + nm, os.path.join(EXM, f), ["100", "6", "0", "q"], ["--nthreads", "1"], [], cmd="scfmon")
    os.remove(os.path.join(d, "files.txt"))
    open(os.path.join(d, "block.txt"), "w").write(" Step#\n SCF \n<blank>\n Step#\n")


# ---- CP2Kmate 6: CP2K_overlap.txt
for f in ["graphene.fch", "benzene.fch", os.path.join(OUT, "..", "2026-12-07_P6R_M5", "inputs", "H2O_1d.fch")]:
    nm = os.path.basename(f).replace(".", "_")
    case("c2kS_" + nm, f, ["100", "7", "6", "0", "q"], ["--format", "cp2k-overlap", "--out", "CP2K_overlap.txt"], ["CP2K_overlap.txt"], cmd="export")
