"""8 -> 8 (Hirshfeld orbital composition) of periodic wavefunctions: the original's screen ("Orbital: N" blocks, atom
contributions f11.3 %, ODI f8.2) vs openmtf orbcomp --method 8 --json, each value within one unit of the last printed
digit. Usage: python3 cmp_orbcomp.py OUT CLI   (reference runs in OUT/probe/oc8_*, made by make_cases.py and run with
  run_ref.sh; inputs 8, 8, orbital indices..., 0, -10, q)."""
import json
import os
import re
import subprocess
import sys

OUT, CLI = sys.argv[1], sys.argv[2]
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
nv = nbad = 0
for name in sorted(os.listdir(os.path.join(OUT, "probe"))):
    if not name.startswith("oc8_"):
        continue
    d = os.path.join(OUT, "probe", name)
    main = open(os.path.join(d, "main.txt")).read().strip()
    inp = main if main.startswith("/") else os.path.join(EX, main)
    text = open(os.path.join(d, "ref.out"), errors="replace").read()
    for m in re.finditer(r"^ Orbital:\s+(\d+)\s+Energy.*\n Contributions after normalization:\n((?: Atom.*\n)+)\n Orbital delocalization index:\s+(\S+)",
                         text, re.M):
        orb = int(m.group(1))
        ref_atoms = [float(x) for x in re.findall(r":\s+(\S+) %", m.group(2))]
        got = json.loads(subprocess.run([CLI, "orbcomp", inp, "--method", "8", "--orbitals", str(orb), "--json"],
                                        capture_output=True, text=True, check=True).stdout)["orbitals"][0]
        for i, r in enumerate(ref_atoms):
            nv += 1
            if abs(got["atom_total"][i] - r) > 0.001 + 1e-12:
                nbad += 1
                print(f"FAIL {name} orbital {orb} atom {i + 1}: {got['atom_total'][i]:.6f} vs {r}")
        nv += 1
        if abs(got["delocalization_index"] - float(m.group(3))) > 0.01 + 1e-12:
            nbad += 1
            print(f"FAIL {name} orbital {orb} ODI: {got['delocalization_index']:.6f} vs {m.group(3)}")
print(f"orbcomp 8 periodic: {nv} values, {nbad} failures")
