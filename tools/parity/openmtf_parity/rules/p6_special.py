"""Special P6 rules ported from the archived runner."""
import json
import math
import os
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

from .p6_files import NUM, TOK, cmp_text, fch_sections, fnum, unit


def orbcorres_ties(ref_block, mine, cd):
    """[report_only.p6_orbcorres_ties] (user 2026-12-05): in the 200 -> 6 rows "i:  j(pp.pp%) ..." an orbital index of
    the five largest contributions may differ when both programs print 0.00% for that entry and both indices have
    overlap 0.000000 with orbital i in our convmat.txt (|c| < 5e-7: symmetry-zero noise, ordered arbitrarily by the
    exchange sort). Such indices are replaced by the original's in `mine`. Returns (mine, n_reported)."""
    cm = {}
    for l in open(os.path.join(cd, "convmat.txt")):
        t = l.split()
        cm[(int(t[0]), int(t[1]))] = float(t[2])
    row = re.compile(r"^[ *]\s*(\d+):  ")
    ent = re.compile(r"\s*(\d+)\(\s*([0-9.]+)%\)")
    out, n = [], 0
    for r, g in zip(ref_block, mine + [""] * (len(ref_block) - len(mine))):
        mr, mg = row.match(r), row.match(g)
        if not (mr and mg and mr.group(1) == mg.group(1)):
            out.append(g)
            continue
        i = int(mr.group(1))
        er, eg = ent.findall(r[mr.end():]), ent.findall(g[mg.end():])
        if len(er) != len(eg):
            out.append(g)
            continue
        fixed = []
        for (jr, pr), (jg, pg) in zip(er, eg):
            if jr != jg and pr == pg == "0.00" and cm.get((i, int(jr)), 1.0) == 0.0 and cm.get((i, int(jg)), 1.0) == 0.0:
                n += 1
                jg = jr
            fixed.append(f"{int(jg):5d}({float(pg):6.2f}%)")
        out.append(g[:mg.end()] + "".join(fixed))
    return out + mine[len(ref_block):], n

def adndp_ties(ref_block, mine):
    """[report_only.p6_adndp_ties] (user 2026-12-06): in the AdNDP candidate lists " #   i Occ: x.xxxx Atom: ..." adjacent
    rows with the same printed occupation form a tie group (symmetry-equivalent candidates whose occupations differ by
    rounding noise, e.g. 7e-16 for Li5+, ordered arbitrarily by the exchange sort). If our rows of the group print the same
    occupation and the same set of atom combinations, the original's rows are used in `mine`. Returns (mine, n_reported)."""
    row = re.compile(r"^ #\s*(\d+) Occ:\s*([0-9.]+) Atom:(.*)$")
    out, n, i = list(mine), 0, 0
    while i < len(ref_block):
        m = row.match(ref_block[i])
        if not m:
            i += 1
            continue
        j = i + 1
        while j < len(ref_block) and (mj := row.match(ref_block[j])) and mj.group(2) == m.group(2):
            j += 1
        if j - i > 1 and j <= len(out):
            g = [row.match(x) for x in out[i:j]]
            if all(g) and all(x.group(2) == m.group(2) for x in g) and \
                    [x.group(1) for x in g] == [row.match(x).group(1) for x in ref_block[i:j]] and \
                    sorted(x.group(3).split() for x in g) == sorted(row.match(x).group(3).split() for x in ref_block[i:j]):
                n += sum(a != b for a, b in zip(out[i:j], ref_block[i:j]))
                out[i:j] = ref_block[i:j]
        i = j
    return out, n

def naive_eri_pi(mine):
    """1000 -> 88/89: the original's naive_eri (libreta_hybrid/naiveeri.f90) declares PI with a single-precision literal,
    so its ERIs are (PI_single/PI)**2.5 = 1 + 6.9569e-8 times too large (fixed here). Our printed values are rescaled by
    that factor before the comparison; returns (mine, n_rescaled)."""
    fac = (3.1415927410125732 / math.pi) ** 2.5
    out, n = [], 0
    for l in mine:
        m = re.match(r"^( Two-electron integral is)\s*(\S+)( a\.u\.)$", l)
        if m:
            v = float(fnum(m.group(2))) * fac
            mant, ex = f"{v:.8E}".split("E")
            l = m.group(1) + f"{mant}E{int(ex):+03d}".rjust(16) + m.group(3)
            n += 1
        out.append(l)
    return out, n

def mc_volume_check(b, ref_block, mine, name):
    """[p6_mc_volume]: the Monte Carlo volume lines pass within 4 sigma (binomial); other differences stay."""
    flt = re.compile(r"[-+]?\d+\.\d+")
    box = float(next(l for l in ref_block if "Box size:" in l).split()[2])
    npt = int(next(l for l in ref_block if "Number of points used:" in l).split(":")[1].split(",")[0])
    ok_lines = set()
    for i, (r, g) in enumerate(zip(ref_block, mine)):
        if "Molecular volume:" not in r or "Molecular volume:" not in g:
            continue
        x, y = [float(t) for t in flt.findall(r)[:3]], [float(t) for t in flt.findall(g)[:3]]
        p = x[0] / box
        sig = box * math.sqrt(max(p * (1 - p), 0) / npt)
        ok = len(x) == 3 and len(y) == 3 and all(abs(u - v) <= 4 * sig * (v / x[0]) + 1e-3 for u, v in zip(y, x))
        print(f"    [p6_mc_volume] {name}: ours {y[0]:.3f} ref {x[0]:.3f} sigma {sig:.3f} ({(y[0] - x[0]) / sig:+.2f} sigma) {'ok' if ok else 'FAIL'}")
        if ok:
            ok_lines.add(f"line {i + 1}:")
    return [d for d in b if not any(d.startswith(t) for t in ok_lines)]

def plane_flip(ref, ours):
    """[report_only.p6_mpp_plane_normal_sign]: our block equals the original's with the plane normal reversed:
    A/B/C/D and every deviation change sign, the maximal positive/negative lines swap, MPP and SDP unchanged."""
    def neg(line):
        return TOK.sub(lambda m: (m.group(0)[1:] if m.group(0).startswith("-") else "-" + m.group(0))
                       if NUM.match(m.group(0)) and "." in m.group(0) else m.group(0), line)
    exp = []
    for l in ref:
        if l.startswith(" Plane equation") or l.startswith(" Deviation of atom"):
            exp.append(neg(l))
        else:
            exp.append(l)
    ip = next((i for i, l in enumerate(exp) if l.startswith(" Maximal positive")), None)
    ineg = next((i for i, l in enumerate(exp) if l.startswith(" Maximal negative")), None)
    if ip is None or ineg is None:
        return None
    pos, negl = ref[ip], ref[ineg]
    exp[ip] = " Maximal positive" + neg(negl)[len(" Maximal negative"):]
    exp[ineg] = " Maximal negative" + neg(pos)[len(" Maximal positive"):]
    k, b = cmp_text("\n".join(exp), "\n".join(ours))
    return f"{k} values agree after reversing the normal" if not b else None

def plane_parallel_flip(d, inp, cli, cpp_dir=None):
    """[report_only.p6_plane_parallel_normal_sign]: 26 -> 2 -> 11 with the fitted normal reversed. The original's
    printed normal must be the negative of ours; then the rotation is recomputed (rotmat_vec1_vec2, numpy) with the
    original's normal direction and must reproduce the original's exported coordinates."""
    import json

    import numpy as np
    pat = re.compile(r"X, Y and Z of the unit normal vector is(.*)$")
    def normal(text):
        for l in text.split("\n"):
            m = pat.search(l)
            if m:
                return [Decimal(x) for x in m.group(1).split()]
    nr = normal(open(os.path.join(d, "ref.out"), errors="replace").read())
    no = normal(open(os.path.join(cpp_dir or os.path.join(d, "cpp"), "out.txt")).read())
    if not nr or not no or any(abs(a + b) > unit(str(b)) for a, b in zip(no, nr)):
        return None
    args = open(os.path.join(d, "cpp_args.txt")).read().split("\n")
    sel, plane = args[args.index("--plane") + 1].split(";")
    atoms = json.loads(subprocess.run([cli, "geom", inp, "--json-legacy"], capture_output=True, text=True, check=True).stdout)["atoms"]
    X = np.array([a["xyz_bohr"] for a in atoms])
    idx = list(range(len(atoms)))
    if sel:
        idx = []
        for part in sel.split(","):
            a, _, b = part.partition("-")
            idx += list(range(int(a) - 1, int(b or a)))
    P = X[idx]
    c = P.mean(0)
    U, sv, _ = np.linalg.svd((P - c).T)
    n = U[:, int(np.argmin(sv))]
    if np.dot(n, [float(x) for x in nr]) < 0:
        n = -n
    e = np.zeros(3)
    e[{"1": 2, "2": 0, "3": 1}[plane]] = 1
    dot = n @ e
    if abs(dot) < 0.99:
        v = np.cross(n, e); h = (1 - dot) / (1 - dot * dot); x, y, z = v
        R = np.array([[dot + h*x*x, h*x*y - z, h*x*z + y], [h*x*y + z, dot + h*y*y, h*y*z - x], [h*x*z - y, h*y*z + x, dot + h*z*z]])
    else:
        ix = int(np.argmin(np.abs(n))); ex = np.zeros(3); ex[ix] = 1
        u = ex - n; w = ex - e
        R = np.eye(3) - 2*np.outer(u, u)/(u@u) - 2*np.outer(w, w)/(w@w) + 4*(u@w)/(u@u)/(w@w)*np.outer(w, u)
    Y = (R @ X.T).T * 0.529177210903
    ref = [l.split() for l in open(os.path.join(d, "out.xyz")).read().split("\n")[2:2 + len(atoms)]]
    for k, r in enumerate(ref):
        for j in range(3):
            if abs(Decimal(repr(float(Y[k, j]))) - Decimal(r[1 + j])) > unit(r[1 + j]):
                return None
    return f"normal reversed; {3 * len(atoms)} coordinates recomputed with the original's normal agree"

def rotate_normal_flip(ref, got):
    """[report_only.p6_mpp_plane_normal_sign] extended to rotate.txt (user 2026-12-09): returns (failures, reported lines)."""
    k, b = cmp_text(ref, got)
    rl, gl = ref.split("\n"), got.split("\n")
    bad_lines = sorted({int(re.match(r"line (\d+):", x).group(1)) for x in b if re.match(r"line \d+:", x)})
    keep, rep = [x for x in b if not re.match(r"line \d+:", x)], 0
    for ln in bad_lines:
        r, g = rl[ln - 1].split(), gl[ln - 1].split()
        ok = len(r) == len(g) == 6
        if ok:
            for c in range(6):
                rv, gv = float(r[c]), float(g[c])
                if c in (2, 4):
                    gv = -gv
                ok &= abs(rv - gv) <= float(unit(r[c])) * (1 + 1e-9)
        if ok:
            rep += 1
        else:
            keep += [x for x in b if x.startswith(f"line {ln}:")]
    return k, keep, rep

def displacement_check(xyz_text, base, spec):
    """[p6_random_displacement] (user 2026-12-09): statistical check of a new.xyz written by 26 -> 2 -> 18.
    base: [(name, x, y, z)] in Angstrom; spec: (atoms (1-based list, empty = all), type, sigma, n). Returns problems."""
    atoms, itype, sigma, ngeo = spec
    sel = set(atoms or range(1, len(base) + 1))
    comps = {1: (0,), 2: (1,), 3: (2,), 4: (0, 1), 5: (1, 2), 6: (0, 2), 7: (0, 1, 2)}[itype]
    lines = xyz_text.split("\n")
    probs, samples, pos, frames = [], [], 0, 0
    while pos < len(lines) and lines[pos].strip():
        nat = int(lines[pos])
        if nat != len(base):
            return [f"frame {frames + 1}: {nat} atoms"]
        for i in range(nat):
            t = lines[pos + 2 + i].split()
            if t[0] != base[i][0]:
                probs.append(f"frame {frames + 1} atom {i + 1}: element {t[0]}")
            for c in range(3):
                dlt = float(t[1 + c]) - base[i][1 + c]
                if (i + 1) in sel and c in comps:
                    samples.append(dlt)
                elif abs(dlt) > 1e-8 * 1.0000001:
                    probs.append(f"frame {frames + 1} atom {i + 1}: unselected coordinate moved by {dlt:.3e}")
        pos += nat + 2
        frames += 1
    if frames != ngeo:
        probs.append(f"{frames} geometries instead of {ngeo}")
    n = len(samples)
    if n:
        mean = sum(samples) / n
        sd = math.sqrt(sum((x - mean) ** 2 for x in samples) / (n - 1)) if n > 1 else 0.0
        if abs(mean) > 5 * sigma / math.sqrt(n):
            probs.append(f"mean displacement {mean:.4e} beyond 5 sigma/sqrt(n) ({5 * sigma / math.sqrt(n):.4e}, n={n})")
        if n > 1 and abs(sd / sigma - 1) > 5 / math.sqrt(2 * n):
            probs.append(f"std {sd:.4e} vs sigma {sigma} beyond 5/sqrt(2n) ({5 / math.sqrt(2 * n):.4f}, n={n})")
    return probs

def str2list(t):
    out = []
    for part in t.split(","):
        if not part.strip():
            continue
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


def point_report_compare(ref, ours, tol):
    from .. import numbers
    from ..rules.basic import within_units
    from ..suites.p2 import pr_tokens
    rt, ot = pr_tokens(ref), pr_tokens(ours)
    if len(rt) != len(ot):
        return 0, [f"{len(ot)} numbers vs {len(rt)}"]
    rho = next((abs(numbers.value(t)) for t, cat, _ in ot if cat == "rho"), 0.0)
    scales = {cat: max([rho] + [abs(numbers.value(t)) for t, c, _ in ot
                                if c == cat and t.upper() != "NAN"]) for cat in ("grad", "hessian")}
    eigen_ok = set()
    for start in range(0, len(rt) - 8):
        if rt[start][1] != "eigenvector" or (start > 0 and rt[start - 1][1] == "eigenvector"):
            continue
        if any(rt[start + q][1] != "eigenvector" for q in range(9)):
            continue
        ls = start - 3
        if ls < 0 or any(rt[ls + q][1] != "eigenvalue" for q in range(3)):
            continue
        rlam = [numbers.value(rt[ls + q][0]) for q in range(3)]
        olam = [numbers.value(ot[ls + q][0]) for q in range(3)]
        if any(abs(olam[q] - rlam[q]) > numbers.unit(rt[ls + q][0]) for q in range(3)):
            continue
        rv = [numbers.value(rt[start + q][0]) for q in range(9)]
        ov = [numbers.value(ot[start + q][0]) for q in range(9)]
        orth = max(abs(sum(ov[3 * i + a] * ov[3 * i + b] for i in range(3)) - (a == b))
                   for a in range(3) for b in range(3))
        if orth > tol["eigenvector_orthogonality_abs"]:
            continue
        rec = lambda v, lam: [[sum(v[3 * i + k] * lam[k] * v[3 * j + k] for k in range(3))
                              for j in range(3)] for i in range(3)]
        rr, oo = rec(rv, rlam), rec(ov, olam)
        scale = max(abs(x) for row in rr for x in row)
        if max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3)) <= max(
                tol["eigenvector_reconstruction_floor"], tol["eigenvector_reconstruction_rel"] * scale):
            eigen_ok.update(range(start, start + 9))
    bad = []
    for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot)):
        if j in eigen_ok:
            continue
        if a.upper() == "NAN" or b.upper() == "NAN":
            if a.upper() != b.upper():
                bad.append(f"{label}: {b} vs {a}")
            continue
        rv, unit = numbers.parse(a)
        ov = numbers.value(b)
        diff = abs(ov - rv)
        if within_units(diff, unit, tol["scalar_printed_units"] if cat == "scalar" else 1, 1e-6):
            continue
        if cat == "stress" and diff <= tol["stress_abs_tol"]:
            continue
        if cat in scales and diff <= 1e-14 * scales[cat]:
            continue
        bad.append(f"{label} [{cat}]: {b} vs {a}")
    return len(rt), bad


def biortho_rule(diffs, ref, got, case_dir, cd):
    """[report_only.p6_biortho_orbitals] for 100 -> 12 biortho.fch. Differences in the Alpha/Beta MO coefficient
    sections (and in the orbital energy sections when energies were evaluated) are only reported; orbitals that the
    biorthogonalization does not touch must still match per value. Self-consistency check of our orbitals with our
    overlap matrix S (cpp/S_orig.mwfn, written by --write-mwfn ...;2 before --biortho): Ca^T S Ca = I, Cb^T S Cb = I;
    in every stage alpha_i . S . beta_j = sigma_i for i == j (paired) and 0 otherwise; every orbital lies in the span of
    the original's orbitals of the same stage with the same singular value (the null-space beta columns of a
    non-square stage form one group). Allowed deviation of each quantity = its first-order error bound from the
    printed rounding (1PE16.8: relative 5e-9 per coefficient and per S element); no other threshold.
    Returns (rest of diffs, n_reported, list of failures, summary text)."""
    import numpy as np
    args = open(os.path.join(case_dir, "cpp_args.txt")).read().split("\n")
    spec = args[args.index("--biortho") + 1].split(";")
    rng, ene = int(spec[0]), int(spec[1])
    R, G = fch_sections(ref), fch_sections(got)
    names = ["Alpha MO coefficients", "Beta MO coefficients"] + (["Alpha Orbital Energies", "Beta Orbital Energies"] if ene > 0 else [])
    lines = set()
    for nm in names:
        lines |= set(range(R[nm][0], R[nm][1] + 1))
    rest, nrep = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): \S+ vs \S+$", x)
        if m and int(m.group(1)) in lines:
            nrep += 1
        else:
            rest.append(x)
    nb, na_e, nb_e = R["Number of basis functions"], R["Number of alpha electrons"], R["Number of beta electrons"]
    fail = []
    # S from our .mwfn (lower triangle, 1PE16.8)
    ml = open(os.path.join(cd, "S_orig.mwfn")).read().split("\n")
    i0 = next(i for i, l in enumerate(ml) if l.startswith("$Overlap matrix"))
    v = []
    for l in ml[i0 + 1:]:
        if not l.strip():
            break
        v += [float(fnum(t)) for t in l.split()]
    S = np.zeros((nb, nb))
    k = 0
    for i in range(nb):
        for j in range(i + 1):
            S[i, j] = S[j, i] = v[k]
            k += 1
    eps = 5e-9
    aS = np.abs(S)

    def coef(sec, nm):
        t = sec[nm][2]
        return np.array([float(fnum(x)) for x in t]).reshape(-1, nb).T, t  # columns = orbitals

    (Ca, ta), (Cb, tb) = coef(G, "Alpha MO coefficients"), coef(G, "Beta MO coefficients")
    (Ra, ra), (Rb, rb) = coef(R, "Alpha MO coefficients"), coef(R, "Beta MO coefficients")
    nmo = Ca.shape[1]

    def ovl(X, Y):  # X^T S Y and its rounding bound
        return X.T @ S @ Y, 3 * eps * (np.abs(X).T @ aS @ np.abs(Y))

    worst = {}

    def note(key, dev, bnd):  # subspace check: deviation within its rounding bound
        r = float(np.max(dev / bnd)) if dev.size else 0.0
        worst[key] = f"{max(r, float(worst.get(key, '0')) if key in worst else 0.0):.2g}"
        if r > 1:
            fail.append(f"{key}: deviation {float(np.max(dev)):.2e} exceeds its rounding bound (ratio {r:.2f})")

    def note_vs_ref(key, dev_g, bnd_g, dev_r):
        # orthonormality / stage diagonality: the input orbitals themselves are orthonormal only to ~1e-7 (Gaussian's
        # ethanol_triplet.fch) and carry noise-level coefficients (O2.fch), so our largest deviation may not exceed the
        # original's largest deviation of the same quantity (same S) plus our largest rounding bound
        g, r, bd = float(dev_g.max()) if dev_g.size else 0.0, float(dev_r.max()) if dev_r.size else 0.0, float(bnd_g.max()) if bnd_g.size else 0.0
        worst[key] = f"{g:.2e} (orig {r:.2e})"
        if g > r + bd:
            fail.append(f"{key}: max deviation {g:.2e} > original's {r:.2e} + rounding bound {bd:.2e}")

    for C, Rr, key in ((Ca, Ra, "alpha orthonormal"), (Cb, Rb, "beta orthonormal")):
        O, B = ovl(C, C)
        Orr = Rr.T @ S @ Rr
        note_vs_ref(key, np.abs(O - np.eye(nmo)), B, np.abs(Orr - np.eye(Rr.shape[1])))
    # stages (0-based half-open): (alpha range, beta range)
    stages = [((0, nb_e), (0, nb_e))]
    if na_e != nb_e:
        stages.append(((nb_e, na_e), (nb_e, nmo)))
    if rng == 2:
        stages.append(((na_e, nmo), (na_e, nmo)))

    def sigmas(sec, txt):
        if ene == 0:
            v = np.array([float(fnum(x)) for x in sec["Alpha Orbital Energies"][2]])
            return v, eps * np.abs(v)
        v, vb = np.zeros(nmo), np.zeros(nmo)  # from biortho.txt (F7.4)
        for l in open(txt).read().split("\n"):
            m = re.match(r"\s*Orb:\s*(\d+)\s+S=\s*(\S+)", l)
            if m:
                v[int(m.group(1)) - 1] = float(m.group(2))
                vb[int(m.group(1)) - 1] = 0.5e-4
        return v, vb

    sig, sig_b = sigmas(G, os.path.join(cd, "biortho.txt"))
    sig_r, sig_rb = sigmas(R, os.path.join(case_dir, "biortho.txt"))
    last = {}  # (spin, orbital) -> index of the last stage that contains it
    for s, ((a0, a1), (b0, b1)) in enumerate(stages):
        O, B = ovl(Ca[:, a0:a1], Cb[:, b0:b1])
        Orr = Ra[:, a0:a1].T @ S @ Rb[:, b0:b1]
        T, Tr = np.zeros_like(O), np.zeros_like(O)
        for i in range(a0, a1):
            if b0 <= i < b1:
                T[i - a0, i - b0], Tr[i - a0, i - b0] = sig[i], sig_r[i]
                B[i - a0, i - b0] += sig_b[i] + sig_rb[i]
        note_vs_ref(f"stage {s + 1} alpha-beta overlap = diag(sigma)", np.abs(O - T), B, np.abs(Orr - Tr))
        for i in range(a0, a1):
            last[("a", i)] = s
        for j in range(b0, b1):
            last[("b", j)] = s
    # subspace: span of our orbital vs the original's orbitals of the same stage and singular-value group
    for spin, C, Rr in (("a", Ca, Ra), ("b", Cb, Rb)):
        for s, ((a0, a1), (b0, b1)) in enumerate(stages):
            lo, hi = (a0, a1) if spin == "a" else (b0, b1)
            idx = [i for i in range(lo, hi) if last[(spin, i)] == s]
            if not idx:
                continue
            paired = set(range(max(a0, b0), min(a1, b1)))
            Os, Bs = ovl(Ca[:, a0:a1], Cb[:, b0:b1])  # our sigma per orbital (accurate to the rounding bound)
            Or, Br = ovl(Ra[:, a0:a1], Rb[:, b0:b1])
            so = {i: (Os[i - a0, i - b0], Bs[i - a0, i - b0]) for i in paired}
            sr = {i: (Or[i - a0, i - b0], Br[i - a0, i - b0]) for i in paired}
            for k in idx:
                if k in paired:
                    grp = [j for j in idx if j in paired and abs(sr[j][0] - so[k][0]) <= sr[j][1] + so[k][1]]
                else:
                    grp = [j for j in idx if j not in paired]
                X = Rr[:, grp]
                m, Bm = ovl(X, C[:, [k]])
                Gm, BG = ovl(X, X)
                nk, Bn = ovl(C[:, [k]], C[:, [k]])
                y = np.linalg.solve(Gm, m)
                p = float((m.T @ y).item())
                bnd = float((2 * np.abs(y).T @ Bm + np.abs(y).T @ BG @ np.abs(y) + Bn).item())
                note(f"stage {s + 1} {spin} subspace", np.array([abs(nk.item() - p)]), np.array([bnd]))
    # orbitals outside every stage (range 1: virtuals) must match per value
    nun = 0
    for spin, tg, tr in (("a", ta, ra), ("b", tb, rb)):
        for i in range(nmo):
            if (spin, i) in last:
                continue
            for a, b in zip(tg[i * nb:(i + 1) * nb], tr[i * nb:(i + 1) * nb]):
                nun += 1
                if abs(Decimal(fnum(a)) - Decimal(fnum(b))) > unit(b):
                    fail.append(f"untouched {spin} orbital {i + 1}: {a} vs {b}")
    summ = f"{nrep} coefficient/energy values differ (report only); {nun} untouched-orbital coefficients compared; " + \
        "self-check (max deviation; subspace: deviation/bound): " + ", ".join(f"{k} {v}" for k, v in worst.items())
    return rest, nrep, fail, summ

def mwfn_orbitals(text):
    """.mwfn orbitals: list of (type, occ, occ token, coefficient tokens) and the set of coefficient line numbers"""
    L = text.split("\n")
    orbs, lines, i = [], set(), 0
    while i < len(L):
        if L[i].startswith("Index="):
            typ = int(L[i + 1].split("=")[1])
            occ_t = L[i + 3].split("=")[1].strip()
            i += 5
            assert L[i].startswith("$Coeff")
            i += 1
            toks = []
            while i < len(L) and L[i].strip() and NUM.match(L[i].split()[0]):
                toks += L[i].split()
                lines.add(i + 1)
                i += 1
            orbs.append((typ, float(occ_t), occ_t, toks))
            continue
        i += 1
    return orbs, lines

def nos_rule(diffs, ref, got, case_dir, cd, inp):
    """200 -> 16 new.mwfn (natural orbitals of the .fch density): coefficients are not unique (sign of every NO,
    rotations inside (near-)degenerate occupation groups), so the $Coeff lines are only reported; self-check: for every
    spin block, C^T S C = I and C^T S P S C = diag(occupations) with P from the input .fch (total, spin, alpha or beta
    as the NO type requires) and our S (cpp/S_orig.mwfn). Our largest deviation of each quantity may not exceed the
    original's (same S and P) plus our first-order rounding bound (coefficients and S 1PE16.8, P of the .fch:
    relative 5e-9 each; occupations F.8: 5e-9). Returns (rest, n_reported, failures, summary)."""
    import numpy as np
    args = open(os.path.join(case_dir, "cpp_args.txt")).read().split("\n")
    notype = int(args[args.index("--fch-no") + 1].split(";")[1])
    og, lg = mwfn_orbitals(got)
    orr, lr = mwfn_orbitals(ref)
    rest, nrep = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): \S+ vs \S+$", x)
        if m and int(m.group(1)) in lr:
            nrep += 1
        else:
            rest.append(x)
    F = fch_sections(open(inp).read())
    nb = F["Number of basis functions"]

    def tri(nm):
        v = [float(fnum(t)) for t in F[nm][2]]
        P, k = np.zeros((nb, nb)), 0
        for i in range(nb):
            for j in range(i + 1):
                P[i, j] = P[j, i] = v[k]
                k += 1
        return P

    Pt = tri("Total SCF Density")
    Ps = tri("Spin SCF Density") if notype > 1 else None
    ml = open(os.path.join(cd, "S_orig.mwfn")).read().split("\n")
    i0 = next(i for i, l in enumerate(ml) if l.startswith("$Overlap matrix"))
    v = []
    for l in ml[i0 + 1:]:
        if not l.strip():
            break
        v += [float(fnum(t)) for t in l.split()]
    S, k = np.zeros((nb, nb)), 0
    for i in range(nb):
        for j in range(i + 1):
            S[i, j] = S[j, i] = v[k]
            k += 1
    eps = 5e-9
    blocks = [(1 if notype == 2 else 0, Pt if notype == 1 else (Ps if notype == 3 else (Pt + Ps) / 2))]
    if notype == 2:
        blocks.append((2, (Pt - Ps) / 2))
    fail, summ = [], []
    for typ, P in blocks:
        def mats(orbs):
            sel = [o for o in orbs if o[0] == typ or notype != 2]  # (the original keeps Type= 1 after UHF -> NOs)
            C = np.array([[float(fnum(t)) for t in o[3]] for o in sel]).T
            return C, np.array([o[1] for o in sel])
        Cg, ng = mats(og)
        Cr, nr = mats(orr)
        aC, aS, aP = np.abs(Cg), np.abs(S), np.abs(P)
        for key, dg, bd, dr in (
                ("orthonormal", np.abs(Cg.T @ S @ Cg - np.eye(Cg.shape[1])), 3 * eps * (aC.T @ aS @ aC), np.abs(Cr.T @ S @ Cr - np.eye(Cr.shape[1]))),
                ("C^T S P S C = diag(occ)", np.abs(Cg.T @ S @ P @ S @ Cg - np.diag(ng)), 5 * eps * (aC.T @ aS @ aP @ aS @ aC) + 5e-9 * np.eye(Cg.shape[1]),
                 np.abs(Cr.T @ S @ P @ S @ Cr - np.diag(nr)))):
            g, r, b = float(dg.max()), float(dr.max()), float(bd.max())
            summ.append(f"type {typ} {key} {g:.2e} (orig {r:.2e})")
            if g > r + b:
                fail.append(f"type {typ} {key}: max deviation {g:.2e} > original's {r:.2e} + rounding bound {b:.2e}")
    return rest, nrep, fail, f"{nrep} NO coefficients differ (report only); self-check (max deviation): " + ", ".join(summ)

def orbloc_check(case_dir, cd, inp, cli):
    """[report_only.p6_lmo_nonunique] (user 2026-12-05) for main function 19: LMOs are not unique at (near-)symmetric
    ties, so when ours differ from the original's the iteration log, new.fch coefficients/energies, composition table and
    LMO energies are only reported, provided that (1) the final P/F of every batch differs from the original's by <= crit,
    (2) for every batch the LMOs span the original's space (|1 - singular values of C_ours^T S C_ref| within the two
    orthonormality deviations plus the rounding bound), (3) our LMOs are orthonormal to within the original's deviation
    plus the rounding bound. Returns (ok, summary, failures)."""
    import numpy as np
    args = open(os.path.join(case_dir, "cpp_args.txt")).read().split("\n")
    spec = dict(x.split("=", 1) for x in args[args.index("--orbloc") + 1].split(";") if "=" in x)
    crit = float(spec.get("crit", "1e-4"))
    fail = []

    def finals(txt):  # [final P/F, unoccupied batch?] per batch
        out = []
        for l in txt.split("\n"):
            if l.startswith(" Localizing ") and l.endswith("..."):
                out.append([None, "unoccupied" in l])
            m = re.match(r"^ Cycle:\s*\d+\s+[PF]:\s*(\S+)", l)
            if m and out:
                out[-1][0] = float(m.group(1))
        return out
    fr, fg = finals(open(os.path.join(case_dir, "ref.out"), errors="replace").read()), finals(open(os.path.join(cd, "out.txt")).read())
    dmax, dvir = 0.0, 0.0
    if len(fr) != len(fg):
        fail.append(f"number of localized batches {len(fg)} vs {len(fr)}")
    for (a, vir), (b, _) in zip(fg, fr):
        if a is None or b is None:
            if a != b:
                fail.append("a batch has no iteration in one of the programs")
            continue
        if vir:  # user 2026-12-05: unoccupied batches have several local maxima; their final P/F is only reported
            dvir = max(dvir, abs(a - b))
            continue
        dmax = max(dmax, abs(a - b))
        if abs(a - b) > crit:
            fail.append(f"final P/F {a} vs {b} differs by more than crit {crit}")
    subprocess.run([cli, "modwfn", inp, "--write-mwfn", "S_orig.mwfn;2"], capture_output=True, cwd=cd)
    ml = open(os.path.join(cd, "S_orig.mwfn")).read().split("\n")
    i0 = next(i for i, l in enumerate(ml) if l.startswith("$Overlap matrix"))
    v = []
    for l in ml[i0 + 1:]:
        if not l.strip():
            break
        v += [float(fnum(t)) for t in l.split()]
    R, G = fch_sections(open(os.path.join(case_dir, "new.fch")).read()), fch_sections(open(os.path.join(cd, "new.fch")).read())
    nb = R["Number of basis functions"]
    S, k = np.zeros((nb, nb)), 0
    for i in range(nb):
        for j in range(i + 1):
            S[i, j] = S[j, i] = v[k]
            k += 1
    eps = 5e-9
    na, nbe = R["Number of alpha electrons"], R["Number of beta electrons"]
    isel = int(spec.get("isel", "1"))
    core = 0
    if spec.get("core", "1") == "0" and isel != 3:
        for z in R["Atomic numbers"][2]:
            z = int(z)
            core += 2 if 2 < z <= 10 else 10 if 10 < z <= 18 else 18 if 18 < z <= 36 else 36 if 36 < z <= 54 else 54 if 54 < z <= 86 else 86 if z > 86 else 0
    worst = []
    for nm, ne in (("Alpha MO coefficients", na), ("Beta MO coefficients", nbe)):
        if nm not in R:
            continue
        Cr = np.array([float(fnum(x)) for x in R[nm][2]]).reshape(-1, nb).T
        Cg = np.array([float(fnum(x)) for x in G[nm][2]]).reshape(-1, nb).T
        if isel == 3:
            orbs = []
            for t in spec["orbs"].split(","):
                a, _, b = t.partition("-")
                orbs += list(range(int(a), int(b or a) + 1))
            batches = [[o - 1 for o in orbs]]
        else:
            batches = [list(range(core // 2, ne))] + ([list(range(ne, Cr.shape[1]))] if isel == 2 else [])
        for bt in batches:
            if not bt:
                continue
            A, B = Cg[:, bt], Cr[:, bt]
            bg = 3 * eps * float((np.abs(A).T @ np.abs(S) @ np.abs(A)).max())
            og = float(np.abs(A.T @ S @ A - np.eye(len(bt))).max())
            orr = float(np.abs(B.T @ S @ B - np.eye(len(bt))).max())
            sv = np.linalg.svd(A.T @ S @ B, compute_uv=False)
            dsv = float(np.abs(sv - 1).max())
            worst.append(f"{nm[:5]} {bt[0] + 1}-{bt[-1] + 1}: orthonormal {og:.1e} (orig {orr:.1e}), span {dsv:.1e}")
            if og > orr + bg:
                fail.append(f"{nm[:5]} batch {bt[0] + 1}-{bt[-1] + 1}: orthonormality {og:.2e} > original's {orr:.2e} + bound {bg:.2e}")
            if dsv > og + orr + bg:
                fail.append(f"{nm[:5]} batch {bt[0] + 1}-{bt[-1] + 1}: span differs (|1-sv| {dsv:.2e})")
    return not fail, f"final P/F max diff {dmax:.1e} (crit {crit}; unoccupied batches, report only: {dvir:.1e}); " + "; ".join(worst), fail


SCALE13 = 0.161620459673995

def grid_spec(args):
    """the `openmtf grid` options -> spec of the Python grid binding"""
    def opt(k):
        return args[args.index(k) + 1] if k in args else None
    vec = lambda t: [float(x) for x in t.split(",")]
    spec = {}
    if opt("--quality"):
        spec["quality"] = opt("--quality")
    else:
        if opt("--origin"):
            spec["origin"] = vec(opt("--origin"))
        if opt("--lengths"):
            spec["lengths"] = vec(opt("--lengths"))
        if opt("--spacing"):
            v = vec(opt("--spacing"))
            spec["spacing"] = v[0] if len(v) == 1 else v
        if opt("--n"):
            spec["n"] = [int(x) for x in opt("--n").split(",")]
    return spec

def grid_scale_bounds(inp, args, ijk):
    """[p2_functions] bound of function 13 (RDG) at grid points (i,j,k): 0.1616 * 1e-14 * s / rho^(4/3), s = max(rho,
    max |grad component|), rho and grad from openMTF at the same points (after the grid call, as in the grid)"""
    sys.path.insert(0, _pythonpath())
    import numpy as np
    import openmtf
    w = openmtf.load(inp)
    g = w.grid(1, grid_spec(args))
    o, V = g["origin"], g["vectors"]
    pts = np.array([[o[c] + V[0][c] * i + V[1][c] * j + V[2][c] * k for c in range(3)] for (i, j, k) in ijk])
    r = w.density(pts, deriv=1)
    out = []
    for q in range(len(ijk)):
        rho = float(r["rho"][q])
        s = max(rho, max(abs(float(x)) for x in r["grad"][q]))
        out.append(SCALE13 * 1e-14 * s / rho ** (4.0 / 3.0))
    return out

def cube_index(text, line_no, col):
    """(i,j,k) of the value at 1-based line `line_no`, token `col` (0-based) of a Multiwfn cube"""
    L = text.split("\n")
    nat = abs(int(L[2].split()[0]))
    nz = int(L[5].split()[0])
    ny = int(L[4].split()[0])
    per = (nz + 5) // 6
    r = line_no - 1 - (6 + nat)
    ij, sub = divmod(r, per)
    i, j = divmod(ij, ny)
    return (i, j, sub * 6 + col)

def grid_cube_rule(b, ref, got, inp, args):
    """[p2_functions] for cubes of function 13: differences within the noise bound pass"""
    if "--func" not in args or args[args.index("--func") + 1] != "13" or not b:
        return b, 0
    rl, gl = ref.split("\n"), got.split("\n")
    cand = []
    for x in b:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if not m:
            continue
        ln = int(m.group(1))
        col = gl[ln - 1].split().index(m.group(2)) if m.group(2) in gl[ln - 1].split() else None
        if col is not None:
            cand.append((x, ln, col, float(m.group(2)), float(m.group(3))))
    if not cand:
        return b, 0
    bounds = grid_scale_bounds(inp, args, [cube_index(ref, ln, col) for (_, ln, col, _, _) in cand])
    ok = {x for (x, _, _, a, r), bd in zip(cand, bounds) if abs(a - r) <= bd}
    return [x for x in b if x not in ok], 0

def weak_rdg_rule(b, f, ref, got, inp, args):
    """[p2_functions] for the RDG (function 13) of main function 20 -> 1 (openmtf weak --option 1): output.txt column 5
    and func2.cub; the grid of --grid-quality q is the `grid --quality q` grid (setgrid 1-3)"""
    opt = args[args.index("--option") + 1] if "--option" in args else None
    if opt not in ("1", "2") or not b or f not in ("output.txt", "func2.cub"):
        return b
    gl = got.split("\n")
    q = {"1": "low", "2": "medium", "3": "high"}[args[args.index("--grid-quality") + 1] if "--grid-quality" in args else "1"]
    g = None
    cand = []
    for x in b:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if not m:
            continue
        ln = int(m.group(1))
        toks = gl[ln - 1].split()
        if f == "output.txt":
            if len(toks) != 5 or toks[4] != m.group(2):
                continue
            cand.append((x, ("lin", ln - 1), float(m.group(2)), float(m.group(3))))
        else:
            if m.group(2) not in toks:
                continue
            cand.append((x, ("cub", cube_index(ref, ln, toks.index(m.group(2)))), float(m.group(2)), float(m.group(3))))
    if not cand:
        return b
    sys.path.insert(0, _pythonpath())
    import openmtf
    gs = openmtf.load(inp).grid(1, {"quality": q})
    nx, ny = gs["nx"], gs["ny"]
    ijk = []
    for (_, (kind, v), _, _) in cand:
        if kind == "lin":
            ijk.append((v % nx, (v // nx) % ny, v // (nx * ny)))
        else:
            ijk.append(v)
    if opt == "1":
        bounds = grid_scale_bounds(inp, ["--quality", q], ijk)
    else:  # function 14 (user 2026-12-07): same bound with the promolecular rho and gradient
        bounds = promol_rdg_bounds(inp, q, ijk)
    ok = {x for (x, _, a, r), bd in zip(cand, bounds) if bd is not None and abs(a - r) <= bd}
    return [x for x in b if x not in ok]

def promol_rdg_bounds(inp, q, ijk):
    """[p2_functions] bound for function 14: 0.1616 * 1e-14 * s / rho^(4/3), s = max(rho, max |grad component|) of the
    promolecular density. rho = |function 16| (sign(lambda2)rho_promol); |grad| from function 14 itself. When |grad| < rho,
    s = rho exactly; otherwise the max component is not available from these functions and the bound is not applied."""
    sys.path.insert(0, _pythonpath())
    import numpy as np
    import openmtf
    w = openmtf.load(inp)
    g = w.grid(1, {"quality": q})
    o, V = g["origin"], g["vectors"]
    pts = np.array([[o[c] + V[0][c] * i + V[1][c] * j + V[2][c] * k for c in range(3)] for (i, j, k) in ijk])
    rho = [abs(float(x)) for x in w.func(16, pts)]
    rdg = [float(x) for x in w.func(14, pts)]
    out = []
    for r, v in zip(rho, rdg):
        gn = v * r ** (4.0 / 3.0) / SCALE13 if r < 0.1 else None  # RDGprodens returns 100 at rho >= 0.1
        out.append(SCALE13 * 1e-14 * r / r ** (4.0 / 3.0) if gn is not None and gn < r else None)
    return out

def grid_extreme_tie(inp, args, pos_ref, pos_ours, rel=1e-12):
    """our values at the grid points nearest to both printed positions (after the grid call, as in the grid)"""
    sys.path.insert(0, _pythonpath())
    import numpy as np
    import openmtf
    w = openmtf.load(inp)
    fn = int(args[args.index("--func") + 1])
    g = w.grid(1, grid_spec(args))
    o, V = g["origin"], g["vectors"]
    def near(p):
        return min(((sum((o[c] + V[0][c] * i + V[1][c] * j + V[2][c] * k - p[c]) ** 2 for c in range(3)), (i, j, k))
                    for i in range(g["nx"]) for j in range(g["ny"]) for k in range(g["nz"])))[1]
    ijk = [near(pos_ref), near(pos_ours)]
    pts = np.array([[o[c] + V[0][c] * i + V[1][c] * j + V[2][c] * k for c in range(3)] for (i, j, k) in ijk])
    v = [float(x) for x in w.func(fn, pts)]
    d = abs(v[0] - v[1]) / max(abs(v[0]), abs(v[1]), 1e-300)
    return d <= rel, f"values at {ijk[0]} / {ijk[1]}: {v[0]!r} / {v[1]!r} (relative {d:.1e})"


def grid_bound_ok(inp, args, position, ours, ref):
    import openmtf
    w = openmtf.load(inp)
    fn = int(args[args.index("--func") + 1])
    grid = w.grid(1, grid_spec(args))
    origin, vectors = grid["origin"], grid["vectors"]
    best = min(((sum((origin[c] + vectors[0][c] * i + vectors[1][c] * j + vectors[2][c] * k - position[c]) ** 2
                     for c in range(3)), (i, j, k))
                for i in range(grid["nx"]) for j in range(grid["ny"]) for k in range(grid["nz"])))[1]
    bound = grid_scale_bounds(inp, args, [best])[0]
    return abs(ours - ref) <= bound


CLI_PATH = [None]


def _pythonpath():
    configured = os.environ.get("OPENMTF_PYTHONPATH")
    if configured:
        return configured
    if CLI_PATH[0]:
        return str(Path(CLI_PATH[0]).resolve().parents[2] / "python")
    return str(Path(__file__).resolve().parents[3] / "build/python")


def _actions(args):
    return args[args.index("--actions") + 1] if "--actions" in args else ""

def moment_noise(b, mine, inp, args):
    """[report_only.p6_zero_sum_noise] moment extension (user 2026-12-08): 200 -> 11 first/second moments and the
    system quadrupole; |ours - ref| <= 1e-12 x S (sum of absolute terms of that component on the same Becke grid)."""
    sys.path.insert(0, _pythonpath())
    import numpy as np
    import openmtf
    items = [x for x in _actions(args).split(";") if x.startswith("moment=")][0][len("moment="):].split("|")
    func, orb, cen, absval = 1, 0, np.zeros(3), False
    for it in items:
        if it.split(":")[0] in ("1", "2", "5"):
            break
        if it == "-1":
            absval = not absval
        elif it.startswith("3:"):
            v = it.split(":")
            func, orb = int(v[1]), (int(v[2]) if len(v) > 2 else 0)
        elif it.startswith("4:"):
            cen = np.array([float(x) for x in it[2:].split(",")]) / 0.529177210903
    w = openmtf.load(inp)
    g = openmtf.becke_grid(w)
    p = np.asarray(g["points"])
    kw = {"orbital": orb} if func in (4, 44) else ({"esp_code": "old"} if func == 12 else {})
    t = np.asarray(w.func(func, p, **kw)) * np.asarray(g["w_grid"]) * np.asarray(g["w_becke"])
    if absval:
        t = np.abs(t)
    x = p - cen
    s1 = np.abs(x * t[:, None]).sum(0)
    s2 = np.abs(x[:, :, None] * x[:, None, :] * t[:, None, None]).sum(0)
    j = json.loads(subprocess.run([CLI_PATH[0], "geom", inp, "--json-legacy"], capture_output=True, text=True, check=True).stdout)
    xa = np.array([a["xyz_bohr"] for a in j["atoms"]]) - cen
    za = np.array([a["charge"] for a in j["atoms"]])
    snuc = np.abs(xa[:, :, None] * xa[:, None, :] * za[:, None, None]).sum(0)
    keep, rep = [], 0
    for d in b:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", d)
        if not m:
            keep.append(d)
            continue
        ln = int(m.group(1)) - 1
        line = mine[ln]
        head = next((mine[i] for i in range(ln - 1, -1, -1) if mine[i].strip().startswith("The ")), "")
        nums = [tk for tk in TOK.findall(line) if NUM.match(tk)]
        if m.group(2) not in nums:
            keep.append(d)
            continue
        k = nums.index(m.group(2))
        lab = line.split("=")[0].strip()
        if "first moment" in head:
            sc = s1[k]
        elif "second moment" in head and len(lab) == 2:
            sc = s2["XYZ".index(lab[0]), k]
        elif "of the system" in head and len(lab) == 2:
            sc = s2["XYZ".index(lab[0]), k] + snuc["XYZ".index(lab[0]), k]
        else:
            keep.append(d)
            continue
        if abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-12 * sc:
            rep += 1
        else:
            keep.append(d)
    return keep, rep

def fukui_points_rule(ref, got, inp, args):
    """[report_only.p6_fukui_shannon_points] (user 2026-12-08): 100 -> 4a point files. Returns (n values, failures,
    n reported lines)."""
    sys.path.insert(0, _pythonpath())
    import numpy as np
    import openmtf
    k, b = cmp_text(ref, got)
    rl, gl = ref.split("\n"), got.split("\n")
    lines = sorted({int(re.match(r"line (\d+):", x).group(1)) for x in b if re.match(r"line \d+: \S+ vs \S+$", x)})
    other = [x for x in b if not re.match(r"line \d+: \S+ vs \S+$", x)]
    if not lines:
        return k, other, 0
    f2 = [x for x in _actions(args).split(";") if x.startswith("fukui-shannon=")][0][len("fukui-shannon="):]
    w1, w2 = openmtf.load(inp), openmtf.load(f2)
    p = np.array([[float(t) for t in rl[i - 1].split()[1:4]] for i in lines])
    rho = np.maximum(np.asarray(w1.func(1, p)), np.asarray(w2.func(1, p)))
    keep, rep = list(other), 0

    def u(tk):
        return float(unit(tk))
    for i, r in zip(lines, rho):
        rt, gt = rl[i - 1].split(), gl[i - 1].split()
        ok = len(rt) == len(gt) == 8
        if ok:
            for c in (0, 1, 2, 3, 6):  # index, coordinates, single-centre weight: 1 printed unit
                ok &= abs(float(fnum(gt[c])) - float(fnum(rt[c]))) <= u(rt[c]) * (1 + 1e-9)
            d6 = abs(float(gt[5]) - float(rt[5]))
            d8 = abs(float(gt[7]) - float(rt[7]))
            ok &= d6 <= max(u(rt[5]), 1e-14 * r)
            ok &= d8 <= max(u(rt[7]), 1e-15)
            rd, wb, acc = abs(float(rt[5])), abs(float(rt[7])), abs(float(rt[4]))
            if ok and rd > 0 and wb > 0:
                e6, e8 = (d6 + u(rt[5])) / rd, (d8 + u(rt[7])) / wb  # upper bounds of the true relative differences
                lim = acc * (e6 * (1 + 1 / abs(math.log(rd))) + e8) + u(rt[4])
                ok &= abs(float(gt[4]) - float(rt[4])) <= lim
        if ok:
            rep += 1
        else:
            keep += [x for x in b if x.startswith(f"line {i}:")]
    return k, keep, rep

def lm_fit_quality(ref_txt, our_txt):
    """[report_only.p6_lm_fit_quality] (user 2026-12-09): 300 -> 2. True when both final fits (screen) have the same number
    of functions, fitted densities on r = 0-10 A within 1e-3 relative, RMSE and integral within 2 %."""
    def final(t):
        q = t.find("Quality check")
        t = t[:q] if q >= 0 else t
        i = t.rfind("Fitted parameters (a.u.)")
        j = t.find("RMSE of fitting error", i)
        rows = re.findall(r"^ (STO|GTF)\s*\d+:\s+(\S+)\s+(\S+)$", t[i:j if j > 0 else len(t)], re.M)
        rm = re.search(r"RMSE of fitting error at all points:\s+(\S+)", t[i:])
        it = re.findall(r"Integral of fitted density calculated using 100 points:\s+(\S+)", t)
        return rows, (float(rm.group(1)) if rm else None), (float(it[-1]) if it else None)
    r1, m1, i1 = final(ref_txt)
    r2, m2, i2 = final(our_txt)
    if not r1 or len(r1) != len(r2) or m1 is None or m2 is None or i1 is None or i2 is None:
        return False
    sto = r1[0][0] == "STO"
    def dens(rows, r):
        return sum(float(c) * math.exp(-float(e) * (r if sto else r * r)) for _, c, e in rows)
    for k in range(0, 1001):
        r = 0.01 * k / 0.529177210903
        a, b = dens(r1, r), dens(r2, r)
        if abs(a - b) > 1e-3 * abs(a):
            return False
    return abs(m1 - m2) <= 0.02 * abs(m1) and abs(i1 - i2) <= 0.02 * abs(i1)
