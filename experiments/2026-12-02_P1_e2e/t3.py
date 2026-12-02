# T3: same wavefunction in .fch and .wfn (both written by Gaussian). Compare openMTF's fch->GTF expansion with
# Gaussian's own .wfn GTF list, and rho at the P0 reference points.
import sys; sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import json, subprocess, tomllib
import numpy as np
import openmtf
cli, R = sys.argv[1], sys.argv[2]
ex = f"{R}/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
def sig_round(x, n):
    x = np.asarray(x, float); out = np.zeros_like(x); nz = x != 0
    e = np.floor(np.log10(np.abs(x[nz]))); out[nz] = np.round(x[nz] / 10**(e - n + 1)) * 10**(e - n + 1)
    return out
for mol in ["benzene", "phenanthrene"]:
    F = json.loads(subprocess.run([cli, "info", f"{ex}/{mol}.fch", "--json", "--with-coef"], capture_output=True, text=True).stdout)
    W = json.loads(subprocess.run([cli, "info", f"{ex}/{mol}.wfn", "--json", "--with-coef"], capture_output=True, text=True).stdout)
    print(f"== {mol}: fch nprims={F['nprims']} nmo={F['nmo']} | wfn nprims={W['nprims']} nmo={W['nmo']}")
    same_list = [g[:2] for g in F["gtf"]] == [g[:2] for g in W["gtf"]]
    print(f"  GTF centre/type lists identical: {same_list}")
    if same_list:
        ef, ew = np.array([g[2] for g in F["gtf"]]), np.array([g[2] for g in W["gtf"]])
        print(f"  exponents: max rel |fch - wfn| = {np.max(np.abs(ef - ew) / ew):.2e}  (wfn E14.7: 7 significant digits)")
        print(f"  exponents: fch rounded to 7 digits (wfn E14.7) == wfn: {np.array_equal(sig_round(ef, 7), ew)}")
        nocc = int(round(W['nelec'] / 2))
        Cf, Cw = np.array(F["gtf_coef"])[:nocc], np.array(W["gtf_coef"])[:nocc]
        # orbital phase is arbitrary: align sign per orbital
        sgn = np.sign(np.sum(Cf * Cw, axis=1))[:, None]
        d = np.abs(Cf * sgn - Cw); scale = np.abs(Cw).max(axis=1, keepdims=True)
        print(f"  occupied-orbital GTF coefficients: max |fch - wfn| / max|c| per orbital = {np.max(d / scale):.2e}  (wfn prints 9 significant digits)")
    case = tomllib.load(open(f"{R}/refdata/cases/points/{mol}.fch.toml", "rb"))
    pts = np.array([[float(x) for x in l.split(",")] for l in case["stdin"].splitlines() if l.count(",") == 2])
    pts = pts[: len(pts) // len(case["orbitals"])]
    rf = openmtf.load(f"{ex}/{mol}.fch").density(pts, deriv=0)["rho"]
    rw = openmtf.load(f"{ex}/{mol}.wfn").density(pts, deriv=0)["rho"]
    rel = np.abs(rf - rw) / np.abs(rf)
    print(f"  rho at {len(pts)} P0 points: max rel |fch - wfn| = {rel.max():.2e} (at point {rel.argmax()+1}, rho = {rf[rel.argmax()]:.3e}); median {np.median(rel):.2e}")
