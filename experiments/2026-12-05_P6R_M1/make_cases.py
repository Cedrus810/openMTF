"""P6-R M1 step 1-2 cases: structure readers (fileIO.f90 readxyz/readpdb_pqr/readchg/readgro/readgjf/readmop/readPOSCAR/
readmol/readmol2/readcif) checked through the original's exports 26 -> 2 -> -1 (xyz), -2 (pdb), -4 (cif, 3D cells).
usage: make_cases.py OUT_DIR   (writes OUT_DIR/cases/<name>/{main.txt,in.txt} and OUT_DIR/inputs/)"""
import os
import sys

OUT = os.path.abspath(sys.argv[1])
INP = os.path.join(OUT, "inputs")
os.makedirs(INP, exist_ok=True)

# hand-made inputs for formats / branches without examples
SYN = {
    "tv2.xyz": "3\nwater sheet Tv_1:   4.000000   0.000000   0.000000 Tv_2:   1.000000   5.000000   0.000000\n"
               "O 0.0 0.0 0.1\nH 0.75 0.6 0.1\nH -0.75 0.6 0.1\n",
    "lattice.xyz": "2\nLattice=\"3.1 0.0 0.0 0.2 3.3 0.0 0.1 0.3 3.5\" Properties=species:S:1:pos:R:3 charge 0\n"
                   "Na 0.0 0.0 0.0\nCl 1.55 1.65 1.75\n",
    "names.xyz": "5\nodd names spinmulti 2\nOW 0.0 0.0 0.0\nHW 0.95 0.0 0.0\ncl 2.0 0.0 0.0\nC1 0.0 1.5 0.0\nXx 0.0 0.0 1.5\n",
    "tv1.gjf": "#p b3lyp/6-31g* \n\nchain\n\n0 1\nC  0.0 0.0 0.0\nC(Fragment=1) 1.25 0.3 0.0\nH 0 0.0 1.0 0.0\n"
               "6 1.25 -0.7 0.2\nTv 2.5 0.0 0.0\n\n",
    "freeze.gjf": "%chk=x.chk\n#p hf/3-21g\n\ntitle\n\n-1 2\nO -1 0.0 0.0 0.0\nH 0 0.96 0.0 0.0\nX 0.0 1.0 0.0\nBq 0.0 0.0 1.0\n\n",
    "mopac.mop": "PM7 CHARGE=1 DOUBLET\ntitle\n\nC 0.0 1 0.0 1 0.0 1\nH 1.09 1 0.0 1 0.0 1\nN 0.0 1.0 0.5\n\n",
    "Si_POSCAR": "Si cell\n1.05\n0.0 2.7 2.7\n2.7 0.0 2.7\n2.7 2.7 0.0\nSi O\n2 1\nDirect\n0.0 0.0 0.0\n0.25 0.25 0.25\n0.5 0.1 0.9\n",
    "Cart_POSCAR": "cart\n1.0\n5.0 0.0 0.0\n0.0 6.0 0.0\n0.5 0.0 7.0\nC H\n1 2\nSelective dynamics\nCartesian\n"
                   "1.0 1.0 1.0 T T T\n2.0 1.0 1.0 F F F\n1.0 2.0 1.0 T T T\n",
    "box.gro": "test\n5\n    1SOL     OW    1   0.126   1.624   1.679\n    1SOL    HW1    2   0.190   1.661   1.747\n"
               "    2NA      NA    3   0.500   0.500   0.500\n    3CL      CL    4   1.000   1.200   0.800\n"
               "    4LIG     CA    5   1.300   1.400   1.500\n   1.86206   1.86206   1.86206   0.00000   0.00000   0.10000   0.00000   0.20000   0.30000\n",
    "noelem.pdb": "CRYST1   10.000   11.000   12.000  90.00  95.00 120.00 P 1           1\n"
                  "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00  0.00\n"
                  "ATOM      2  CA  ALA A   1       2.000   2.000   3.000  1.00  0.00\n"
                  "HETATM    3 1H5* LIG B   2       2.500   1.000   3.000  1.00  0.00\n"
                  "HETATM    4  CL1 LIG B   2       3.500   1.000   3.000  1.00  0.00\n"
                  "HETATM    5  QQ  LIG B   2       4.500   1.000   3.000  1.00  0.00\n"
                  "HETATM    6  ZN  ZN  C   3       5.500   1.000   3.000  1.00  0.00          ZN\nEND\n",
    "crysin.mol2": "@<TRIPOS>MOLECULE\nbox\n 3 2 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n"
                   "1 C1 0.0 0.0 0.0 C.ar 1 X 0.0\n2 N2 1.3 0.0 0.0 N.am 1 X 0.0\n3 Cl3 0.0 1.7 0.0 Cl 1 X 0.0\n"
                   "@<TRIPOS>BOND\n1 1 2 ar\n2 1 3 1\n@<TRIPOS>CRYSIN\n 8.0 9.0 10.0 80.0 85.0 95.0 1 1\n",
}
for name, text in SYN.items():
    with open(os.path.join(INP, name), "w") as f:
        f.write(text)

CASES = {  # name: (input, 3D cell -> also export cif)
    "xyz_phenol": ("phenol.xyz", False), "xyz_C60": ("C60.xyz", False), "xyz_helicene": ("helicene.xyz", False),
    "xyz_annulene": ("[14]annulene.xyz", False), "xyz_adamantane": ("adamantane.xyz", False),
    "xyz_oxazolidinone": ("oxazolidinone_trimer.xyz", False),
    "pdb_anthracene": ("anthracene.pdb", False), "pdb_indigo": ("indigo_crystal.pdb", True),
    "pdb_urea": ("Urea_crystal.pdb", True), "pdb_DNA": ("DNA.pdb", False), "pdb_GC": ("GC.pdb", False),
    "pdb_C60coronene": ("C60_coronene.pdb", False), "pdb_cyclodextrin": ("alpha-cyclodextrin.pdb", False),
    "pdb_coal": ("coal.pdb", False), "pdb_Ge12Au": ("Ge12Au.pdb", False),
    "pqr_polyyne": ("polyyne.pqr", False), "chg_ClF3": ("ClF3.chg", False),
    "cif_urea": ("Urea.cif", True), "cif_zeolite": ("zeolite.cif", True), "cif_zeolite_mol": ("zeolite-mol.cif", True),
    "cif_COF": ("COF_12000N2.cif", True), "mol2_COF": ("COF_PBC.mol2", True), "mol_ethanol_water": ("ethanol_water.mol", False),
    "gjf_phenol": ("phenol.gjf", False), "gjf_H2O": ("H2O.gjf", False), "gjf_C60": ("C60.gjf", False),
    "gjf_FeCN6": ("Fe(CN)6_3-.gjf", False), "gjf_ferrocene": ("Ferrocene.gjf", False),
    "fch_H2O": ("H2O.fch", False), "wfn_acetic": ("acetic_acid.wfn", False),
    "syn_tv2_xyz": (INP + "/tv2.xyz", False), "syn_lattice_xyz": (INP + "/lattice.xyz", True),
    "syn_names_xyz": (INP + "/names.xyz", False), "syn_tv1_gjf": (INP + "/tv1.gjf", False),
    "syn_freeze_gjf": (INP + "/freeze.gjf", False), "syn_mop": (INP + "/mopac.mop", False),
    "syn_poscar_direct": (INP + "/Si_POSCAR", True), "syn_poscar_cart": (INP + "/Cart_POSCAR", True),
    "syn_gro": (INP + "/box.gro", True), "syn_noelem_pdb": (INP + "/noelem.pdb", True), "syn_crysin_mol2": (INP + "/crysin.mol2", True),
}
for name, (inp, cif) in CASES.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "main.txt"), "w") as f:
        f.write(inp + "\n")
    steps = ["26", "2", "-1", "out.xyz", "-2", "out.pdb"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    with open(os.path.join(d, "in.txt"), "w") as f:
        f.write("\n".join(steps) + "\n")
print(len(CASES), "cases")

# ---- step 3: screen-output cases. cpp_args.txt = openmtf geom arguments; block.txt = first line of the original's
# screen block to compare and the line that ends it (exclusive)
SCREEN = {
    "props_phenol_all": ("phenol.xyz", ["26", "1", "", "q", "0", "q"], ["--props", "all"]),
    "props_C60_all": ("C60.xyz", ["26", "1", "", "q", "0", "q"], ["--props", "all"]),
    "props_ClF3_chg": ("ClF3.chg", ["26", "1", "", "q", "0", "q"], ["--props", "all"]),
    "props_H2O_sub": ("H2O.fch", ["26", "1", "1,2", "q", "0", "q"], ["--props", "1,2"]),
    "props_acetic_sub": ("acetic_acid.wfn", ["26", "1", "1-4,7", "q", "0", "q"], ["--props", "1-4,7"]),
    "props_single": ("phenol.xyz", ["26", "1", "3", "q", "0", "q"], ["--props", "3"]),
    "props_DNA": ("DNA.pdb", ["26", "1", "", "q", "0", "q"], ["--props", "all"]),
    "props_cif_urea": ("Urea.cif", ["26", "1", "", "q", "0", "q"], ["--props", "all"]),
}
BLOCK = {"props": (" Mass of these atoms:", " Input indices of the atoms")}
for name, (inp, steps, args) in SCREEN.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    b = BLOCK[name.split("_")[0]]
    open(os.path.join(d, "block.txt"), "w").write(b[0] + "\n" + b[1] + "\n")
print(len(SCREEN), "screen cases")

# ---- step 3 (continued): 26 -> 3/8/16/17. files.txt: files written by both programs and compared
MENU = "Geometry related analysis"
SCREEN2 = {
    "mpp_phenol_all": ("phenol.xyz", ["26", "3", "a", "y", "mpp.pqr", "0", "q"], ["--mpp", "a:pqr mpp.pqr"], ["mpp.pqr"]),
    "mpp_helicene_heavy": ("helicene.xyz", ["26", "3", "h", "n", "0", "q"], ["--mpp", "h"], []),
    "mpp_annulene_list": ("[14]annulene.xyz", ["26", "3", "1-10", "n", "0", "q"], ["--mpp", "1-10"], []),
    "mpp_urea_cif": ("Urea.cif", ["26", "3", "a", "y", "u.pqr", "0", "q"], ["--mpp", "a:pqr u.pqr"], ["u.pqr"]),
    "size_phenol": ("phenol.xyz", ["26", "8", "2", "0", "0", "q"], ["--size", "--size-pdb"], ["new.pdb"]),
    "size_C60": ("C60.xyz", ["26", "8", "0", "0", "q"], ["--size"], []),
    "size_helicene": ("helicene.xyz", ["26", "8", "2", "0", "0", "q"], ["--size", "--size-pdb"], ["new.pdb"]),
    "ring_phenol": ("phenol.xyz", ["26", "16", "1,2,3,4,5,6", "0", "q"], ["--ring", "1,2,3,4,5,6"], []),
    "ring_C60": ("C60.xyz", ["26", "16", "1,2,3,4,5", "0", "q"], ["--ring", "1,2,3,4,5"], []),
    "ring_annulene": ("[14]annulene.xyz", ["26", "16", "1-14", "0", "q"], ["--ring", "1-14"], []),
    "fragdist_phenol": ("phenol.xyz", ["26", "17", "1-6", "7-13", "0", "q"], ["--fragdist", "1-6;7-13"], []),
    "fragdist_oxazolidinone": ("oxazolidinone_trimer.xyz", ["26", "17", "1-10", "11-20", "0", "q"], ["--fragdist", "1-10;11-20"], []),
}
BLOCK2 = {"mpp": (" Plane equation:", " Do you want to export .pqr"), "size": (" Farthest distance:", " 0 Return"),
          "ring": (" Atoms in triangle", MENU), "fragdist": (" Minimum distance:", MENU)}
for name, (inp, steps, args, files) in SCREEN2.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    b = BLOCK2[name.split("_")[0]]
    open(os.path.join(d, "block.txt"), "w").write(b[0] + "\n" + b[1] + "\n")
    open(os.path.join(d, "files.txt"), "w").write("".join(f + "\n" for f in files))
print(len(SCREEN2), "more screen cases")

# ---- step 3 (continued): 26 -> 4/5/6. block.txt line 1 may be "AFTER:<marker>" (block starts after that line; ours
# from the start of our output); line 3 = original prompt lines to drop from the block, separated by "|"
SCREEN3 = {
    "connect_phenol": ("phenol.xyz", ["26", "4", "", "n", "0", "q"], ["--connect"], []),
    "connect_benzene_file": ("benzene.fch", ["26", "4", "0.05", "y", "0", "q"], ["--connect", "0.05", "--connmat"], ["connmat.txt"]),
    "connect_urea_cif": ("Urea.cif", ["26", "4", "", "n", "0", "q"], ["--connect"], []),
    "avgbond_phenol": ("phenol.xyz", ["26", "5", "C,H", "1.2", "y", "0", "q"], ["--avgbond", "C,H,1.2,cn"], []),
    "avgbond_C60": ("C60.xyz", ["26", "5", "1.5", "y", "0", "q"], ["--avgbond", ",,1.5,cn"], []),
    "avgbond_urea_cif": ("Urea.cif", ["26", "5", "c,o", "1.4", "n", "0", "q"], ["--avgbond", "c,o,1.4"], []),
    "bla_polyyne": ("polyyne.wfn", ["26", "6", "2-15", "2,15", "y", "0", "q"], ["--bla", "2-15;2,15;angles"], ["bondalter.txt"]),
    "bla_benzene_closed": ("benzene.fch", ["26", "6", "1-6", "1,1", "y", "0", "q"], ["--bla", "1-6;1,1;angles"], ["bondalter.txt"]),
    "bla_butadiene": ("butadiene.fch", ["26", "6", "1,4,6,8", "1,8", "n", "0", "q"], ["--bla", "1,4,6,8;1,8"], ["bondalter.txt"]),
    "bla_O2_open": ("O2.fch", ["26", "6", "1,2", "1,2", "n", "0", "q"], ["--bla", "1,2;1,2"], ["bondalter.txt"]),
}
BLOCK3 = {"connect": ("AFTER:If you press ENTER button directly, 0.1 will be used", " If outputting connectivity matrix", ""),
          "avgbond": ("AFTER:Input distance cutoff in Angstrom", MENU, "If also calculate average coordinate number"),
          "bla": ("AFTER:If the path is a closed path", MENU, "Do you also want to calculate variation")}
for name, (inp, steps, args, files) in SCREEN3.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    b = BLOCK3[name.split("_")[0]]
    open(os.path.join(d, "block.txt"), "w").write("\n".join(b) + "\n")
    open(os.path.join(d, "files.txt"), "w").write("".join(f + "\n" for f in files))
print(len(SCREEN3), "more screen cases (26 -> 4/5/6)")

# ---- step 4a: 26 -> 2 geometry operations on structure files (no wavefunction transform), checked by the exported
# .xyz (and .cif for cells). Entries: input, stdin after "26","2", openmtf geom actions, export cif?
open(os.path.join(INP, "order13.txt"), "w").write("13\n12-10\n9\n1-8\n")
open(os.path.join(INP, "order13b.txt"), "w").write("13\n12\n11\n10\n9\n1-8\n")
GEOMOPS = {
    "op01_translate_sub": ("phenol.xyz", ["1", "1-3", "0.5,-1.2,2.0"], ["--translate", "1-3;0.5,-1.2,2.0"], False),
    "op01_translate_all": ("phenol.xyz", ["1", "", "1,2,3"], ["--translate", ";1,2,3"], False),
    "op02_center_mass": ("phenol.xyz", ["2", "2", ""], ["--center", "2;"], False),
    "op02_center_geom_sub": ("phenol.xyz", ["2", "1", "1-6"], ["--center", "1;1-6"], False),
    "op02_center_nuc_sub": ("helicene.xyz", ["2", "3", "7-13"], ["--center", "3;7-13"], False),
    "op03_rot_x": ("phenol.xyz", ["3", "", "1", "37.5"], ["--rotate", ";1;37.5"], False),
    "op03_rot_y": ("phenol.xyz", ["3", "", "2", "-61"], ["--rotate", ";2;-61"], False),
    "op03_rot_z_sub": ("phenol.xyz", ["3", "1-6", "3", "-120"], ["--rotate", "1-6;3;-120"], False),
    "op03_rot_bond": ("helicene.xyz", ["3", "", "4", "123", "1,4"], ["--rotate", ";4;123;1,4"], False),
    "op03_rot_vec": ("phenol.xyz", ["3", "", "5", "45", "-1.05,0.26,8.3"], ["--rotate", ";5;45;-1.05,0.26,8.3"], False),
    "op04_matrix_col": ("phenol.xyz", ["4", "", "0,1,0", "-1,0,0", "0,0,1", "1"], ["--apply-matrix", ";0,1,0,-1,0,0,0,0,1;1"], False),
    "op04_matrix_row_nonorth": ("phenol.xyz", ["4", "2-5", "1.1,0.2,0", "0,0.9,0", "0,0,1", "2"], ["--apply-matrix", "2-5;1.1,0.2,0,0,0.9,0,0,0,1;2"], False),
    "op05_bond_z": ("phenol.xyz", ["5", "1,4", "3"], ["--align", "5;1,4;3"], False),
    "op05_bond_vec": ("helicene.xyz", ["5", "2,7", "4", "2.5,0,-0.2"], ["--align", "5;2,7;4;2.5,0,-0.2"], False),
    "op05_bond_antiparallel": ("phenol.xyz", ["5", "4,1", "1"], ["--align", "5;4,1;1"], False),
    "op06_vec_x": ("phenol.xyz", ["6", "1,1,1", "1"], ["--align", "6;1,1,1;1"], False),
    "op08_longest_all": ("helicene.xyz", ["8", "", "1"], ["--align", "8;;1"], False),
    "op08_longest_sub": ("phenol.xyz", ["8", "1-6", "2"], ["--align", "8;1-6;2"], False),
    "op09_mirror_xy": ("phenol.xyz", ["9", "", "1"], ["--mirror", ";1"], False),
    "op09_mirror_sub": ("phenol.xyz", ["9", "1-3", "2"], ["--mirror", "1-3;2"], False),
    "op10_invert_all": ("phenol.xyz", ["10", ""], ["--invert", ""], False),
    "op10_invert_sub": ("phenol.xyz", ["10", "5,6"], ["--invert", "5,6"], False),
    "op11_plane_xy": ("phenol.xyz", ["11", "1-6", "1"], ["--plane", "1-6;1"], False),
    "op11_plane_xz_helicene": ("helicene.xyz", ["11", "", "3"], ["--plane", ";3"], False),
    "op12_scale_all": ("phenol.xyz", ["12", "", "0", "0.95"], ["--scale", ";0;0.95"], False),
    "op12_scale_y_sub": ("phenol.xyz", ["12", "1-4", "2", "1.3"], ["--scale", "1-4;2;1.3"], False),
    "op12_scale_cell": ("Urea.cif", ["12", "", "1", "1.1", "y"], ["--scale", ";1;1.1;cell"], True),
    "op13_reverse": ("phenol.xyz", ["13", "-1"], ["--reorder", "-1"], False),
    "op13_by_x": ("phenol.xyz", ["13", "1"], ["--reorder", "1"], False),
    "op13_by_z": ("helicene.xyz", ["13", "3"], ["--reorder", "3"], False),
    "op13_bonding": ("oxazolidinone_trimer.xyz", ["13", "4"], ["--reorder", "4"], False),
    "op13_element": ("phenol.xyz", ["13", "5"], ["--reorder", "5"], False),
    "op13_H_last": ("helicene.xyz", ["13", "6"], ["--reorder", "6"], False),
    "op13_exchange": ("phenol.xyz", ["13", "7", "5,8", "1,2", "q"], ["--reorder", "7;5-8,1-2"], False),
    # str2arr expands the descending range 12-10 to nothing: 12 atoms -> the original's error and restore
    "op13_list_file_short": ("phenol.xyz", ["13", "8", INP + "/order13.txt"], ["--reorder", "8;13,9,1-8"], False),
    "op13_list_file": ("phenol.xyz", ["13", "8", INP + "/order13b.txt"], ["--reorder", "8;13,12,11,10,9,1-8"], False),
    "op13_first": ("phenol.xyz", ["13", "9", "7,8,9"], ["--reorder", "9;7,8,9"], False),
    "op15_add": ("phenol.xyz", ["15", "Fe", "1.0,2.0,3.0"], ["--add-atom", "Fe;1.0,2.0,3.0"], False),
    "op16_remove": ("phenol.xyz", ["16", "2,4-6"], ["--remove", "2,4-6"], False),
    "op17_crop": ("phenol.xyz", ["17", "1-5,9"], ["--crop", "1-5,9"], False),
    "opseq_chain": ("phenol.xyz", ["3", "", "1", "30", "1", "", "0.1,0.2,0.3", "8", "", "3", "12", "", "0", "1.05"],
                    ["--rotate", ";1;30", "--translate", ";0.1,0.2,0.3", "--align", "8;;3", "--scale", ";0;1.05"], False),
    "opseq_restore": ("phenol.xyz", ["3", "", "1", "30", "-9"], ["--rotate", ";1;30", "--restore"], False),
}
for name, (inp, ops, args, cif) in GEOMOPS.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
print(len(GEOMOPS), "geometry-operation cases")

# ---- step 4b: whole-system orthogonal operations with a wavefunction (transwfn_orth), checked by main menu 1 at a
# fixed point after the operation (and the exported .xyz). block.txt line 4 = first line of our block.
PT = "0.3,-0.2,0.5"
WFNOPS = {
    "wt_H2O_rotvec": ("H2O.fch", ["3", "", "5", "47", "-1.05,0.26,8.3"], ["--rotate", ";5;47;-1.05,0.26,8.3"]),
    "wt_aVTZ_rotx": ("H2CO_aVTZ.fch", ["3", "", "1", "33"], ["--rotate", ";1;33"]),
    "wt_Au_mirror": ("Au_def2TZVP.fch", ["9", "", "2"], ["--mirror", ";2"]),
    "wt_O2_invert": ("O2.fch", ["10", ""], ["--invert", ""]),
    "wt_benzene_matrix_row": ("benzene.fch", ["4", "", "0,0,1", "1,0,0", "0,1,0", "2"], ["--apply-matrix", ";0,0,1,1,0,0,0,1,0;2"]),
    "wt_benzene_plane": ("benzene.fch", ["11", "1-6", "2"], ["--plane", "1-6;2"]),
    "wt_C6H5Br_bond": ("C6H5Br.mwfn", ["5", "1,7", "3"], ["--align", "5;1,7;3"]),
    "wt_molden_longest": ("HNO2_FOD.molden.input", ["8", "", "1"], ["--align", "8;;1"]),
    "wt_H2O_dipole": ("H2O.fch", ["7", "1"], ["--align", "7;;1"]),
    "wt_acetic_wfn_roty": ("acetic_acid.wfn", ["3", "", "2", "-75"], ["--rotate", ";2;-75"]),
    "wt_uhf_wfn_rotbond": ("H2O_m3ub3lyp.wfn", ["3", "", "4", "100", "1,2"], ["--rotate", ";4;100;1,2"]),
    "wt_subset_note": ("H2O.fch", ["3", "1", "3", "20"], ["--rotate", "1;3;20"]),
}
for name, (inp, ops, args) in WFNOPS.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz", "-10", "0", "1", PT, "1", "q", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args + ["--point-report", PT]) + "\n")
    open(os.path.join(d, "block.txt"), "w").write("AFTER:You inputted coordinate is in which unit?\nCalculate properties at a point\nNote: Unless otherwise specified, all units are in a.u.\n Density of all electrons:\n")
print(len(WFNOPS), "wavefunction-transform cases")

# ---- step 5: periodic operations 19-28 (export xyz, and cif when the result has a 3D cell)
PCOPS = {
    "pc19_urea_221": ("Urea.cif", ["19", "2", "2", "1"], ["--supercell", "2,2,1"], True),
    "pc19_urea_neg": ("Urea.cif", ["19", "-2", "1", "3"], ["--supercell", "-2,1,3"], True),
    "pc19_tv2": (INP + "/tv2.xyz", ["19", "3", "-2"], ["--supercell", "3,-2"], False),
    "pc19_tv1": (INP + "/tv1.gjf", ["19", "-3"], ["--supercell", "-3"], False),
    "pc20_indigo": ("indigo_crystal.pdb", ["20"], ["--whole"], True),
    "pc20_urea_crystal": ("Urea_crystal.pdb", ["20"], ["--whole"], True),
    "pc20_COF_mol2": ("COF_PBC.mol2", ["20"], ["--whole"], True),
    "pc21_urea_all": ("Urea.cif", ["21", "0", "1.1"], ["--scale-cell", "0;1.1"], True),
    "pc21_urea_b": ("Urea.cif", ["21", "2", "0.9"], ["--scale-cell", "2;0.9"], True),
    "pc22_translate_wrap": ("Urea.cif", ["23", "3.0", "-2.0", "7.5", "22"], ["--translate-axes", "3.0,-2.0,7.5", "--wrap"], True),
    "pc23_urea": ("Urea.cif", ["23", "0.6", "0.35", "-0.79"], ["--translate-axes", "0.6,0.35,-0.79"], True),
    "pc23_tv2": (INP + "/tv2.xyz", ["23", "0.5", "-0.3"], ["--translate-axes", "0.5,-0.3"], False),
    "pc24_urea": ("Urea.cif", ["24", "1-4"], ["--center-cell", "1-4"], True),
    "pc24_indigo_all": ("indigo_crystal.pdb", ["24", ""], ["--center-cell", ""], True),
    "pc25_urea": ("Urea.cif", ["25", "1", ""], ["--extract", "1"], False),
    "pc25_indigo_mol": ("indigo_crystal.pdb", ["25", "5", "0"], ["--extract", "5;0"], False),
    "pc26_len_a": ("Urea.cif", ["26", "1", "8.0", "0"], ["--set-cell", "1;8.0"], True),
    "pc26_gamma": ("Urea.cif", ["26", "6", "100", "0"], ["--set-cell", "6;100"], True),
    "pc26_vec2_align": ("Urea.cif", ["26", "8", "0.5,5.6,0.3", "10", "0"], ["--set-cell", "8;0.5,5.6,0.3", "--set-cell", "10"], True),
    "pc26_hidden11": ("zeolite.cif", ["26", "11", "0"], ["--set-cell", "11"], True),
    "pc26_restore": ("Urea.cif", ["26", "1", "8.0", "-1", "0"], ["--set-cell", "1;8.0", "--set-cell", "-1"], True),
    "pc27_urea": ("Urea.cif", ["27"], ["--boundary"], True),
    "pc27_zeolite": ("zeolite.cif", ["27"], ["--boundary"], True),
    "pc28_ab": ("Urea.cif", ["28", "1"], ["--swap-axes", "1"], True),
    "pc28_bc_indigo": ("indigo_crystal.pdb", ["28", "3"], ["--swap-axes", "3"], True),
}
for name, (inp, ops, args, cif) in PCOPS.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
# Urea_crystal.pdb has no CRYST1: both programs report the missing cell (expected-error case)
open(os.path.join(OUT, "cases", "pc20_urea_crystal", "expect_error.txt"), "w").write("cell information must be provided by your input file\n")
print(len(PCOPS), "periodic-operation cases")

# ---- step 5b: 26 -> 2 -> 30 (cell transformation by a matrix)
CT30 = {
    "ct30_urea_int": ("Urea.cif", ["30", "1,1,0", "-1,1,0", "0,0,1", ""], ["--transform-cell", "1,1,0;-1,1,0;0,0,1"], True),
    "ct30_urea_noalign": ("Urea.cif", ["30", "2,0,0", "0,1,0", "0,0,1", "n"], ["--transform-cell", "2,0,0;0,1,0;0,0,1;noalign"], True),
    "ct30_zeolite_int": ("zeolite.cif", ["30", "1,0,1", "0,1,0", "-1,0,1", ""], ["--transform-cell", "1,0,1;0,1,0;-1,0,1"], True),
    "ct30_urea_frac": ("Urea.cif", ["30", "1/2,1/2,0", "-1/2,1/2,0", "0,0,1", ""], ["--transform-cell", "1/2,1/2,0;-1/2,1/2,0;0,0,1"], True),
    "ct30_zeolite_frac_force": ("zeolite.cif", ["30", "1/3,0,0", "", "", "", "y"], ["--transform-cell", "1/3,0,0;;;force"], True),
    "ct30_zeolite_frac_cancel": ("zeolite.cif", ["30", "1/3,0,0", "", "", "", "n"], ["--transform-cell", "1/3,0,0;;"], True),
    "ct30_urea_neg": ("Urea.cif", ["30", "0,1,0", "1,0,0", "0,0,1", "y", ""], ["--transform-cell", "0,1,0;1,0,0;0,0,1;neg"], True),
    "ct30_urea_neg_cancel": ("Urea.cif", ["30", "0,1,0", "1,0,0", "0,0,1", "n"], ["--transform-cell", "0,1,0;1,0,0;0,0,1"], True),
    "ct30_enter_rows": ("Urea.cif", ["30", "", "1,1,0", "", ""], ["--transform-cell", ";1,1,0;"], True),
    "ct30_tv2": (INP + "/tv2.xyz", ["30", "1,1", "-1,1", ""], ["--transform-cell", "1,1;-1,1"], False),
}
for name, (inp, ops, args, cif) in CT30.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    start = " Current 2D cell parameters" if "tv2" in name else " Current 3D cell parameters"
    skip = ("<blank>|New cell vectors are defined by|M11*a|M21*a|M31*a|Note: Integers, decimals|Pressing ENTER directly|"
            "Input M11|Input M21|Input M31|Do you still want|Align transformed cell|Press ENTER")
    open(os.path.join(d, "block.txt"), "w").write(start + "\nGeometry relevant operations\n" + skip + "\n" + start + "\n")
print(len(CT30), "cell-transform cases")

# ---- step 5b: 26 -> 2 -> 29 (orthogonal supercell)
open(os.path.join(INP, "rot_POSCAR"), "w").write("rotated orthogonal\n1.0\n3.0 4.0 0.0\n-4.8 3.6 0.0\n0.0 0.0 6.0\nC O\n1 1\nDirect\n0.1 0.2 0.3\n0.6 0.5 0.4\n")
CT29 = {
    "ct29_urea_aligned": ("Urea.cif", ["29"], ["--orthocell", ""], True),
    "ct29_rot_align": (INP + "/rot_POSCAR", ["29"], ["--orthocell", ""], True),
    "ct29_COF_exact": ("COF_12000N2.cif", ["29"], ["--orthocell", ""], True),
    "ct29_COFmol2_exact": ("COF_PBC.mol2", ["29"], ["--orthocell", ""], True),
    "ct29_Si_exact": (INP + "/Si_POSCAR", ["29"], ["--orthocell", ""], True),
    "ct29_tv2_exact": (INP + "/tv2.xyz", ["29"], ["--orthocell", ""], False),
    "ct29_zeolite_force": ("zeolite.cif", ["29", "2", "2"], ["--orthocell", "select=2;force"], True),
    "ct29_indigo_keep": ("indigo_crystal.pdb", ["29", "4", "1"], ["--orthocell", "select=4"], True),
    "ct29_crysin_cancel": (INP + "/crysin.mol2", ["29", "0"], ["--orthocell", ""], True),
    "ct29_crysin_more": (INP + "/crysin.mol2", ["29", "-1", "48", "3", "2"], ["--orthocell", "24,48;select=3;force"], True),
}
for name, (inp, ops, args, cif) in CT29.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    start = " Current 2D cell parameters" if "tv2" in name else " Current 3D cell parameters"
    skip = ("<blank>|0 Cancel and return|Select the corresponding candidate|Increase maximum cell size multiplier|"
            "Input new maximum cell size|1 Keep exact unstrained|2 Force exact 90|Invalid selection")
    open(os.path.join(d, "block.txt"), "w").write(start + "\nGeometry relevant operations\n" + skip + "\n" + start + "\n")
print(len(CT29), "orthogonal-cell cases")

# ---- step 5b: 26 -> 2 -> 31 (primitive cell)
CT31 = {
    "ct31_COF": ("COF_12000N2.cif", ["31", ""], ["--primcell"], True),
    "ct31_zeolite_prim": ("zeolite.cif", ["31", ""], ["--primcell"], True),
    "ct31_urea_221": ("Urea.cif", ["19", "2", "2", "1", "31", ""], ["--supercell", "2,2,1", "--primcell"], True),
    "ct31_urea_neg_tol": ("Urea.cif", ["19", "-2", "1", "3", "31", "0.05"], ["--supercell", "-2,1,3", "--primcell", "0.05"], True),
    "ct31_Si_super": (INP + "/Si_POSCAR", ["19", "2", "2", "2", "31", ""], ["--supercell", "2,2,2", "--primcell"], True),
    "ct31_tv2_super": (INP + "/tv2.xyz", ["19", "3", "2", "31", ""], ["--supercell", "3,2", "--primcell"], False),
    "ct31_COFmol2": ("COF_PBC.mol2", ["31", ""], ["--primcell"], True),
}
for name, (inp, ops, args, cif) in CT31.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2"] + ops + ["-1", "out.xyz"] + (["-4", "out.cif"] if cif else []) + ["-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("\n".join(args) + "\n")
    start = " Current 2D cell parameters" if "tv2" in name else " Current 3D cell parameters"
    skip = "<blank>|Input Cartesian distance tolerance|If press ENTER button directly, default value"
    open(os.path.join(d, "block.txt"), "w").write(start + "\nGeometry relevant operations\n" + skip + "\n" + start + "\n")
print(len(CT31), "primitive-cell cases")

# ---- step 5c: 26 -> 2 -> 32 (cleave surface slab)
SLAB_IN = {
    "Si_conv_POSCAR": "Si diamond\n1.0\n5.431 0 0\n0 5.431 0\n0 0 5.431\nSi\n8\nDirect\n0 0 0\n0.5 0.5 0\n0.5 0 0.5\n0 0.5 0.5\n"
                      "0.25 0.25 0.25\n0.75 0.75 0.25\n0.75 0.25 0.75\n0.25 0.75 0.75\n",
    "ZnO_POSCAR": "ZnO wurtzite\n1.0\n3.25 0 0\n-1.625 2.81458 0\n0 0 5.207\nZn O\n2 2\nDirect\n0.333333 0.666667 0\n0.666667 0.333333 0.5\n"
                  "0.333333 0.666667 0.382\n0.666667 0.333333 0.882\n",
    "TiO2_POSCAR": "rutile\n1.0\n4.594 0 0\n0 4.594 0\n0 0 2.959\nTi O\n2 4\nDirect\n0 0 0\n0.5 0.5 0.5\n0.305 0.305 0\n0.695 0.695 0\n"
                   "0.805 0.195 0.5\n0.195 0.805 0.5\n",
    "NaCl_POSCAR": "rocksalt\n1.0\n5.64 0 0\n0 5.64 0\n0 0 5.64\nNa Cl\n4 4\nDirect\n0 0 0\n0.5 0.5 0\n0.5 0 0.5\n0 0.5 0.5\n"
                   "0.5 0 0\n0 0.5 0\n0 0 0.5\n0.5 0.5 0.5\n",
}
for fn, text in SLAB_IN.items():
    open(os.path.join(INP, fn), "w").write(text)
CT32 = {  # name: (input, original's keystrokes after "32", --slab spec)
    "ct32_Si_111": (INP + "/Si_conv_POSCAR", ["1 1 1", "0"], "1,1,1"),
    "ct32_Si_100_noprim_ortho": (INP + "/Si_conv_POSCAR", ["1,0,0", "7", "8", "0"], "1,0,0;noprim;ortho"),
    "ct32_Si_110_rep3_vac10_2x2": (INP + "/Si_conv_POSCAR", ["(1 1 0)", "2", "1", "3", "3", "10", "5", "1", "2,2", "0"], "1,1,0;rep=3;vac=10;size=2,2"),
    "ct32_Si_224_reduce": (INP + "/Si_conv_POSCAR", ["2 2 4", "0"], "2,2,4"),
    "ct32_Si_111_vac0": (INP + "/Si_conv_POSCAR", ["1 1 1", "3", "0", "0"], "1,1,1;vac=0"),
    "ct32_Si_111_noprim_rep2": (INP + "/Si_conv_POSCAR", ["1 1 1", "7", "2", "1", "2", "0"], "1,1,1;noprim;rep=2"),
    "ct32_Si_vac0_sub_err": (INP + "/Si_conv_POSCAR", ["1 1 1", "3", "0", "2", "2", "5", "0", "-1"], "1,1,1;vac=0;sub=5"),
    "ct32_ZnO_0001": (INP + "/ZnO_POSCAR", ["0,0,0,1", "0"], "0,0,0,1"),
    "ct32_ZnO_10m10_sub5": (INP + "/ZnO_POSCAR", ["1 0 -1 0", "2", "2", "5", "0"], "1,0,-1,0;sub=5"),
    "ct32_ZnO_0001_ortho_len": (INP + "/ZnO_POSCAR", ["0 0 0 1", "8", "5", "2", "12,15", "0"], "0,0,0,1;ortho;len=12,15"),
    "ct32_TiO2_110_thick_zbot": (INP + "/TiO2_POSCAR", ["1 1 0", "2", "3", "12.5", "6", "2", "3.0", "0"], "1,1,0;thick=12.5;zbot=3.0"),
    "ct32_TiO2_101": (INP + "/TiO2_POSCAR", ["1 0 1", "0"], "1,0,1"),
    "ct32_NaCl_111_cut2": (INP + "/NaCl_POSCAR", ["1 1 1", "4", "2", "0"], "1,1,1;cut=2"),
    "ct32_NaCl_111_shift": (INP + "/NaCl_POSCAR", ["1 1 1", "4", "-1", "1.3", "0"], "1,1,1;shift=1.3"),
    "ct32_NaCl_100_tol_clamp": (INP + "/NaCl_POSCAR", ["1 0 0", "9", "0.5", "3", "3", "6", "2", "5", "0"], "1,0,0;tol=0.5;vac=3;zbot=5"),
    "ct32_urea_001_len": ("Urea.cif", ["0 0 1", "5", "2", "12,15", "0"], "0,0,1;len=12,15"),
    "ct32_urea_211": ("Urea.cif", ["2 1 1", "0"], "2,1,1"),
    "ct32_zeolite_100": ("zeolite.cif", ["1 0 0", "0"], "1,0,0"),
    "ct32_COF_001": ("COF_12000N2.cif", ["0 0 1", "0"], "0,0,1"),
    "ct32_tv2_err": (INP + "/tv2.xyz", ["", ], "1,1,1"),
}
for name, (inp, keys, spec) in CT32.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "2", "32"] + keys + ["-1", "out.xyz", "-4", "out.cif", "-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("--slab\n" + spec + "\n")
    skip = ("<blank>|<dropmid:================ Cleave surface slab>|Input Miller index (h, k, l) relative|(4-index hexagonal Bravais|"
            "-1 Return without modifying|0 Build the surface slab now")
    open(os.path.join(d, "block.txt"), "w").write(" Current 3D cell parameters\nGeometry relevant operations\n" + skip + "\n Current 3D cell parameters\n")
for name, msg in (("ct32_Si_vac0_sub_err", "requires a complete integer number of repeat units"),
                  ("ct32_tv2_err", "requires a 3D periodic crystal structure")):
    open(os.path.join(OUT, "cases", name, "expect_error.txt"), "w").write(msg + "\n")
print(len(CT32), "slab cases")

# ---- step 5d: 26 -> 2 -> 33 (heterostructure)
HT_IN = {
    "graphene_POSCAR": "graphene\n1.0\n2.46 0 0\n-1.23 2.130422 0\n0 0 20\nC\n2\nDirect\n0 0 0.5\n0.333333 0.666667 0.5\n",
    "hBN_POSCAR": "hBN\n1.0\n2.504 0 0\n-1.252 2.168528 0\n0 0 18\nB N\n1 1\nDirect\n0 0 0.5\n0.333333 0.666667 0.5\n",
    "MoS2_POSCAR": "MoS2\n1.0\n3.16 0 0\n-1.58 2.736640 0\n0 0 20\nMo S\n1 2\nDirect\n0.333333 0.666667 0.5\n"
                   "0.666667 0.333333 0.4217\n0.666667 0.333333 0.5783\n",
    "square_POSCAR": "square\n1.0\n3.9 0 0\n0 3.9 0\n0 0 20\nCu O\n1 1\nDirect\n0 0 0.5\n0.5 0.5 0.55\n",
    "slab_a_POSCAR": "vacuum along a\n1.0\n20 0 0\n0 2.46 0\n0 -1.23 2.130422\nC\n2\nDirect\n0.5 0 0\n0.5 0.333333 0.666667\n",
    "water.xyz": "3\nisolated\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n",
}
for fn, text in HT_IN.items():
    open(os.path.join(INP, fn), "w").write(text)
G, H, M, S = (INP + "/" + x for x in ("graphene_POSCAR", "hBN_POSCAR", "MoS2_POSCAR", "square_POSCAR"))
HT = {  # name: (input A, B, keys after the B path, spec after FILE_B, block kind)
    "ht_gr_hbn_sel1": (G, H, ["0", "1"], "select=1", "build"),
    "ht_gr_hbn_avg_sort2_sel2": (G, H, ["3", "3", "1", "1.5", "0", "-2", "2", "2"], "mode=3;strain=1.5;sort=2;select=2", "build"),
    "ht_gr_mos2_twist": (G, M, ["5", "2", "0, 1.0", "2", "200", "0", "1"], "twist=0,1.0;maxatoms=200;select=1", "build"),
    "ht_sq_gr_all": (S, G, ["2", "150", "0", "-5", "-1", "-1"], "maxatoms=150;all", "list"),
    "ht_gr_hbn_inspect": (G, H, ["0", "-3", "2", "-1", "-1"], "inspect=2", "inspect"),
    "ht_hbn_gr_swap_flip_rot_shift": (G, H, ["8", "7", "3", "7", "4", "7", "1", "0.25,0.5", "6", "3.3, 12", "0", "1"],
                                      "swap;flip;rot180;frac=0.25,0.5;inter=3.3;vac=12;select=1", "build"),
    "ht_gr_mos2_cart_zbot_area": (G, M, ["7", "2", "1.0, 0.5", "9", "3", "2", "2.5", "9", "4", "60", "3", "2", "0", "1"],
                                  "cart=1.0,0.5;zbot=2.5;maxarea=60;mode=2;select=1", "build"),
    "ht_gr_hbn_gamma90": (G, H, ["4", "2", "0", "1"], "gamma=90;select=1", "build"),
    "ht_gr_sq_gamma_custom": (G, S, ["4", "4", "70, 110", "1", "5", "2", "100", "0", "1"], "gamma=70,110;strain=5;maxatoms=100;select=1", "build"),
    "ht_gr_mos2_nomatch": (G, M, ["1", "0.01", "2", "20", "0", "-1"], "strain=0.01;maxatoms=20", "nomatch"),
    "ht_axis_a_hint": (INP + "/slab_a_POSCAR", H, ["9", "1", "1", "0", "1"], "axes=1,3;select=1", "build"),
    "ht_tv2_sq_pareto": (INP + "/tv2.xyz", S, ["1", "6", "0", "-2", "4", "1"], "strain=6;sort=4;select=1", "build"),
    "ht_err_b_isolated": (G, INP + "/water.xyz", ["q"], "", "err"),
    "ht_err_1d": (INP + "/tv1.gjf", G, [""], "", "err1d"),
}
for name, (ia, ib, keys, spec, kind) in HT.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(ia + "\n")
    steps = ["26", "2", "33"] + ([] if kind == "err1d" else [ib]) + keys + ["-1", "out.xyz", "-4", "out.cif", "-10", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("--hetero\n" + ib + (";" + spec if spec else "") + "\n")
    prompts = ("-1 Return without modifying geometry|0 Start searching for matching|Because the input file name contains|Input file path of the second periodic|"
               "(any crystal format supported by Multiwfn|Input candidate index (1 to|-1 Return to search settings menu|"
               "-2 Switch sort/view mode|-3 Inspect detailed matrices|-4 Adjust stacking (interlayer|-5 Show all listed candidates")
    if kind == "build":
        blk = (" Part A (current system)\nGeometry relevant operations\n<blank>|<dropmid:================ Build heterostructure>|"
               "<dropmid:match(es)>|" + prompts + "\n Part A (current system)\n")
    elif kind in ("list", "nomatch"):
        blk = (" Searching for matching\n================ Build heterostructure\n<blank>|<dropmid:match(es)>|" + prompts + "\n Searching for matching\n")
    elif kind == "inspect":
        blk = " --- Candidate #\nmatch(es)\n<blank>\n --- Candidate #\n"
    else:
        blk = None
    if blk:
        open(os.path.join(d, "block.txt"), "w").write(blk)
    else:
        for f in ("block.txt",):
            if os.path.exists(os.path.join(d, f)):
                os.remove(os.path.join(d, f))
        msg = "does not contain 2D/3D periodic cell information" if kind == "err" else "requires a 2D or 3D periodic structure"
        open(os.path.join(d, "expect_error.txt"), "w").write(msg + "\n")
print(len(HT), "heterostructure cases")

# ---- step 6: 26 -> 10 (surface distance projection map; distmap.txt via the plane map export -2)
DM = {  # name: (input, original's keystrokes in the distmap menu before "0", --distmap spec)
    "dm_phenol_promol": ("phenol.xyz", ["4", "80", "5", "60"], "nx=80;ny=60"),
    "dm_phenol_default": ("phenol.xyz", [], ""),
    "dm_acetic_rho": ("acetic_acid.wfn", ["1", "2", "0.01", "2", "-4,4", "3", "-3.5,3.5", "4", "50", "5", "40", "6", "0.02", "7", "3", "8", "-3"],
                      "surf=2;iso=0.01;x=-4,4;y=-3.5,3.5;nx=50;ny=40;zstep=0.02;zstart=3;zend=-3"),
    "dm_c60_vdw": ("C60.xyz", ["1", "3", "0.8", "4", "50", "5", "50"], "surf=3;scale=0.8;nx=50;ny=50"),
    "dm_urea_cif_vdw": ("Urea.cif", ["1", "3", "1.0", "4", "40", "5", "30", "6", "0.1"], "surf=3;scale=1.0;nx=40;ny=30;zstep=0.1"),
    "dm_phenol_atom_start": ("phenol.xyz", ["1", "1", "0.02", "7", "a 7", "8", "-2.5", "4", "45", "5", "45"],
                             "iso=0.02;zstart=a7;zend=-2.5;nx=45;ny=45"),
}
for name, (inp, keys, spec) in DM.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    steps = ["26", "10"] + keys + ["0", "-2", "-1", "-1", "0", "q"]
    open(os.path.join(d, "in.txt"), "w").write("\n".join(steps) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("--distmap\n" + spec + "\n")
    open(os.path.join(d, "files.txt"), "w").write("distmap.txt\n")
    skip = ("<blank>|<dropmid:Surface distance projection map>|-1 Return|0 Start calculation|9 Set number of contour lines|Progress:")
    open(os.path.join(d, "block.txt"), "w").write("  ====================== Surface distance projection map\n Calculation took up wall clock\n" + skip +
                                                  "\n  ====================== Surface distance projection map\n")
print(len(DM), "distance-map cases")

# ---- step 7: 26 -> 13 (Monte Carlo molecular volume; volume judged by [p6_mc_volume], 4 sigma)
s1 = open("/home/ruigengji/openMTF/refdata/settings.ini").read().replace("MCvolmethod= 2", "MCvolmethod= 1")
open(os.path.join(INP, "settings_mcvol1.ini"), "w").write(s1)
MC = {  # name: (input, method, keystrokes, --mcvol spec)
    "mc_phenol_m1_i10": ("phenol.xyz", 1, ["10", "0"], "1;10"),
    "mc_c60_m1_i12": ("C60.xyz", 1, ["12", "0"], "1;12"),
    "mc_phenol_m2": ("phenol.wfn", 2, ["9,0.001,1.7", "0,0,0"], "2;9;0.001;1.7"),
    "mc_h2o_m2": ("H2O.fch", 2, ["10,0.002,2.0", "0,0,0"], "2;10;0.002;2.0"),
    "mc_err_m2_xyz": ("phenol.xyz", 2, [""], "2;9;0.001;1.7"),
}
for name, (inp, meth, keys, spec) in MC.items():
    d = os.path.join(OUT, "cases", name)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "main.txt"), "w").write(inp + "\n")
    open(os.path.join(d, "in.txt"), "w").write("\n".join(["26", "13"] + keys + ["0", "q"]) + "\n")
    open(os.path.join(d, "cpp_args.txt"), "w").write("--mcvol\n" + spec + "\n")
    if meth == 1:
        open(os.path.join(d, "settings.txt"), "w").write(os.path.join(INP, "settings_mcvol1.ini") + "\n")
    if name.startswith("mc_err"):
        open(os.path.join(d, "expect_error.txt"), "w").write("your input file must contain wavefunction information\n")
    else:
        open(os.path.join(d, "block.txt"), "w").write(" Number of points used:\nPlease input i\n<blank>|Please wait\n Number of points used:\n")
print(len(MC), "Monte Carlo volume cases")
