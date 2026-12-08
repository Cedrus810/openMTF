"""P6-R M5 inputs (periodic wavefunctions), written to OUT/inputs:
  graphene.wfn / graphene.molden / graphene.mwfn: written by the original Multiwfn from examples/graphene.fch
      (6 -> 0; 100 -> 2 -> 6; 100 -> 2 -> 32 -> 0), see gen/ (run_ref.sh) -- copied, not produced here;
  benzene_box.wfn: examples/benzene.wfn + a non-orthogonal 3D [Cell] (Angstrom);
  H2O_1d.fch: examples/H2O.fch + one translation vector (Bohr).
Usage: python3 make_inputs.py OUT"""
import os
import sys

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
INP = os.path.join(OUT, "inputs")
os.makedirs(INP, exist_ok=True)

t = open(os.path.join(EX, "benzene.wfn")).read().rstrip("\n")
open(os.path.join(INP, "benzene_box.wfn"), "w").write(t + "\n[Cell]\n   7.500000    0.000000    0.000000\n   0.400000    8.000000    0.000000\n  -0.300000    0.500000    6.500000\n")

L = open(os.path.join(EX, "H2O.fch")).read().split("\n")
out = []
for l in L:
    if l.startswith("Force Field") and not any(x.startswith("Translation vectors") for x in out):
        out.append("Translation vectors                        R   N=           3")
        out.append("  6.00000000E+00  1.00000000E+00  5.00000000E-01")
    if l.startswith("Number of translation vectors"):
        l = "Number of translation vectors              I                1"
    out.append(l)
open(os.path.join(INP, "H2O_1d.fch"), "w").write("\n".join(out))
print("inputs written to", INP)
