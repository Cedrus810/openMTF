# P1 acceptance item 3: CLI and Python end-to-end on one .wfn and one .fch (P0 reference points).
import sys; sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import json, subprocess, sys, tomllib
import numpy as np
import openmtf
cli, R = sys.argv[1], sys.argv[2]
for name in ["acetic_acid.wfn", "CO.fch"]:
    case = tomllib.load(open(f"{R}/refdata/cases/points/{name}.toml", "rb"))
    wf = f"{R}/{case['wavefunction']}"
    pts = [[float(x) for x in l.split(",")] for l in case["stdin"].splitlines() if l.count(",") == 2]
    orbs = case["orbitals"]; npts = len(pts) // len(orbs); pts = pts[:npts]
    np.savetxt(f"/home/kasuga/scratch/openMTF_p1/e2e/{name}.pts", pts, fmt="%.17g")
    print(f"== {name}: CLI info")
    print(subprocess.run([cli, "info", wf], capture_output=True, text=True).stdout.split("\n    1")[0])
    D = json.loads(subprocess.run([cli, "point", wf, "--points-file", f"/home/kasuga/scratch/openMTF_p1/e2e/{name}.pts",
                                   "--orbitals", ",".join(map(str, orbs)), "--json"], capture_output=True, text=True).stdout)
    w = openmtf.load(wf)
    print(f"python: format={w.format} kind={w.kind} ({w.kind_name}) natoms={w.natoms} nbasis={w.nbasis} nprims={w.nprims} nmo={w.nmo} n_alpha={w.n_alpha} n_beta={w.n_beta}")
    P = w.density(np.array(pts), deriv=2)
    O = w.orbitals(np.array(pts), orbs)
    same = (np.array_equal(P["rho"], np.array(D["rho"])) and np.array_equal(P["grad"], np.array(D["grad"]))
            and np.array_equal(P["hess"].reshape(-1, 9), np.array(D["hess"]))
            and all(np.array_equal(O[:, k], np.array(D["orbitals"][str(o)])) for k, o in enumerate(orbs)))
    print(f"python vs CLI on {len(pts)} points x (rho, grad, hess, {len(orbs)} orbitals): bitwise identical = {same}")
    ref = json.load(open(f"{R}/refdata/runs/points/{name}/nt1/values.json"))
    rho_ref = [r for lab, r in ref["scalar"] if lab == "Density of all electrons"]
    for p in (0, npts // 2, npts - 1):
        print(f"  pt{p+1}: python rho={P['rho'][p]:.10E}  Multiwfn={rho_ref[p]}")
    if w.nbasis:
        S = w.overlap(); C = w.basis_coef
        occ = [i for i, o in enumerate(w.occ) if o > 0]
        M = C[occ] @ S @ C[occ].T
        print(f"  python overlap: max |C S C^T - I| over occupied orbitals = {np.abs(M - np.eye(len(occ))).max():.2e}")
