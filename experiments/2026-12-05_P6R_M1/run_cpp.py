"""Run `openmtf geom` for every P6-R M1 case and compare the exported files with the original's.
Files: byte-identical, or every number within one unit of the reference's last printed digit; other tokens equal.
usage: run_cpp.py RUN_DIR CLI [--only NAME ...]"""
import json
import math
import os
import re
import subprocess
import sys
from decimal import Decimal

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
TOK = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[eEdD][-+]?\d+|[-+]\d{3}(?!\d))?|[-+]?\d+|[^\s\d.+-]+|\S")
NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+|[-+]\d{3})?$")


MATRIX_HEADERS = ("Total SCF Density", "Spin SCF Density", "$Total density matrix", "$Alpha density matrix",
                  "$Beta density matrix", "$Overlap matrix",
                  # user 2026-12-05: also orbital coefficients obtained by matrix transformations (200 -> 21 etc.)
                  "Alpha MO coefficients", "Beta MO coefficients")


def wfn_coef_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding] for .wfn MO coefficients (user 2026-12-05): the matrix is all MO coefficients
    of the file; drop differences <= 1e-12 x its largest |element|. Returns (rest, n_dropped)."""
    lines = ref.split("\n")
    coef, mx, inmo = set(), 0.0, False
    for i, l in enumerate(lines):
        if l.startswith("MO "):
            inmo = True
            continue
        if l.startswith("END DATA"):
            inmo = False
        if inmo:
            coef.add(i + 1)
            for t in TOK.findall(l):
                if NUM.match(t):
                    mx = max(mx, abs(float(fnum(t))))
    rest, n = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if m and int(m.group(1)) in coef and abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-12 * mx:
            n += 1
            continue
        rest.append(x)
    return rest, n


def matrix_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding]: drop numeric differences inside the density/overlap matrix sections of a
    .fch/.mwfn whose size is <= 1e-12 x the largest |element| of that matrix (reference). Returns (rest, n_dropped)."""
    lines = ref.split("\n")
    sec_of, sec_max, cur = {}, {}, None
    for i, l in enumerate(lines):
        if any(l.startswith(h) for h in MATRIX_HEADERS):
            cur = i
            sec_max[cur] = 0.0
            continue
        if cur is not None and (not l.strip() or l[:1].isalpha() or l[:1] in "$#"):
            cur = None
        if cur is not None:
            sec_of[i + 1] = cur
            for t in TOK.findall(l):
                if NUM.match(t):
                    sec_max[cur] = max(sec_max[cur], abs(float(fnum(t))))
    rest, n = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if m and int(m.group(1)) in sec_of:
            lim = 1e-12 * sec_max[sec_of[int(m.group(1))]]
            if abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= lim:
                n += 1
                continue
        rest.append(x)
    return rest, n


def nbo47_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding] (extended to .47 by the user 2026-12-07) on the integral/density/Fock
    matrices of a .47 file ($OVERLAP, $DENSITY, $FOCK, $DIPOLE; each a lower triangle of NBAS, split per matrix):
    drop differences <= 1e-12 x the largest |element| of that matrix (reference). Returns (rest, n_dropped)."""
    lines = ref.split("\n")
    nbas = int(re.search(r"NBAS=(\d+)", ref).group(1))
    ntri = nbas * (nbas + 1) // 2
    line_mat, mat_max, cur, cnt, base = {}, {}, None, 0, 0
    for i, l in enumerate(lines):
        s = l.strip()
        if s in ("$OVERLAP", "$DENSITY", "$FOCK", "$DIPOLE"):
            cur, cnt, base = s, 0, len(mat_max) + 1000
            continue
        if s == "$END" or s.startswith("$"):
            cur = None
            continue
        if cur is None:
            continue
        key = (cur, base, cnt // ntri)  # values of one record never span two matrices
        line_mat[i + 1] = key
        for t in TOK.findall(l):
            if NUM.match(t):
                mat_max[key] = max(mat_max.get(key, 0.0), abs(float(fnum(t))))
                cnt += 1
    rest, n = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if m and int(m.group(1)) in line_mat and abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-12 * mat_max[line_mat[int(m.group(1))]]:
            n += 1
            continue
        rest.append(x)
    return rest, n


def coeff_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding] for orbital coefficients from matrix transformations in a .mwfn: drop differences in
    the $Coeff sections whose size is <= 1e-12 x the largest |coefficient| of the file (reference). Returns (rest, n)."""
    lines = ref.split("\n")
    inside, cmax, cur = set(), 0.0, False
    for i, l in enumerate(lines):
        if l.startswith("$Coeff"):
            cur = True
            continue
        if cur and (not l.strip() or l[:1].isalpha() or l[:1] in "$#"):
            cur = False
        if cur:
            inside.add(i + 1)
            for t in TOK.findall(l):
                if NUM.match(t):
                    cmax = max(cmax, abs(float(fnum(t))))
    rest, n = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if m and int(m.group(1)) in inside and abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-12 * cmax:
            n += 1
            continue
        rest.append(x)
    return rest, n


def fch_sections(text):
    """.fch array sections: name -> (first line number (1-based), last line number, list of number tokens);
    scalar 'I' fields: name -> int"""
    L = text.split("\n")
    sec, i = {}, 0
    while i < len(L):
        m = re.match(r"(.{40})   ([IR])   N=\s*(\d+)", L[i])
        if m:
            n, toks, i0 = int(m.group(3)), [], i + 1
            i += 1
            while len(toks) < n:
                toks += L[i].split()
                i += 1
            sec[m.group(1).strip()] = (i0 + 1, i, toks)
            continue
        m = re.match(r"(.{40})   I\s+(-?\d+)\s*$", L[i])
        if m:
            sec[m.group(1).strip()] = int(m.group(2))
        i += 1
    return sec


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


MATPRINT_FILES = ("Pmat.txt", "intmat.txt", "Fock.txt", "ovlpmat.txt", "CP2K_overlap.txt")  # CP2K_overlap.txt: the same showmatgau of Sbas as intmat.txt type 1; NOT a confirmed criterion -- suspended as a known issue (user 2026-12-08), see P6 plan


def tri_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding] for lower-triangle files (100 -> 17 Fock.txt: alpha, then beta for open
    shells). The values are split into one or two triangular matrices; each has its own largest |element|."""
    lines = ref.split("\n")
    vals = []  # (line number, value)
    for i, l in enumerate(lines):
        for t in TOK.findall(l):
            if NUM.match(t):
                vals.append((i + 1, abs(float(fnum(t)))))
    n = len(vals)
    import math
    nb = int((math.isqrt(8 * n + 1) - 1) // 2)
    parts = [vals] if nb * (nb + 1) // 2 == n else [vals[: n // 2], vals[n // 2:]]
    lim = {}
    for p in parts:
        m = max(v for _, v in p)
        for ln, _ in p:
            lim[ln] = max(lim.get(ln, 0.0), 1e-12 * m)
    rest, k = [], 0
    for x in diffs:
        mm = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if mm and int(mm.group(1)) in lim and abs(float(fnum(mm.group(2))) - float(fnum(mm.group(3)))) <= lim[int(mm.group(1))]:
            k += 1
            continue
        rest.append(x)
    return rest, k


def matprint_rounding(diffs, ref):
    """[report_only.p6_matrix_rounding] for showmatgau printouts: a matrix starts at a '****' label line, its rows
    start with an integer index in columns 1-6. Differences <= 1e-12 x the matrix's largest |element| are dropped."""
    lines = ref.split("\n")
    sec_of, sec_max, cur = {}, {}, None
    for i, l in enumerate(lines):
        if "****" in l:
            cur = i
            sec_max[cur] = 0.0
            continue
        if cur is not None and l[:6].strip().isdigit() and len(l) > 6:
            sec_of[i + 1] = cur
            for t in TOK.findall(l[6:]):
                if NUM.match(t):
                    sec_max[cur] = max(sec_max[cur], abs(float(fnum(t))))
    rest, n = [], 0
    for x in diffs:
        m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
        if m and int(m.group(1)) in sec_of:
            if abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-12 * sec_max[sec_of[int(m.group(1))]]:
                n += 1
                continue
        rest.append(x)
    return rest, n


def fnum(tok):
    """Fortran number text -> Decimal-readable (D exponent; E dropped for 3-digit exponents: 1.2345-101)"""
    t = tok.replace("D", "E").replace("d", "e")
    m = re.match(r"^([-+]?(?:\d+\.\d*|\.\d+))([-+]\d{3})$", t)
    return m.group(1) + "E" + m.group(2) if m else t


def unit(tok):
    """one unit of the last printed digit, including the exponent of E/D formats"""
    m = re.match(r"^[-+]?\d*\.(\d*)(?:[eEdD]([-+]?\d+)|([-+]\d{3}))?$", tok)
    if not m:
        return Decimal(1)
    ex = m.group(2) or m.group(3)
    return Decimal(1).scaleb(-len(m.group(1)) + (int(ex) if ex else 0))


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


def cmp_text(ref, got):
    """(number of values, list of differences)"""
    rl, gl = ref.split("\n"), got.split("\n")
    nval, diffs = 0, []
    if len(rl) != len(gl):
        diffs.append(f"line count {len(gl)} vs {len(rl)}")
    for i, (r, g) in enumerate(zip(rl, gl)):
        rt, gt = TOK.findall(r), TOK.findall(g)
        if len(rt) != len(gt):
            diffs.append(f"line {i + 1}: ours |{g}| ref |{r}|")
            continue
        for a, b in zip(gt, rt):
            if NUM.match(b) and NUM.match(a):
                nval += 1
                if abs(Decimal(fnum(a)) - Decimal(fnum(b))) > unit(b):
                    diffs.append(f"line {i + 1}: {a} vs {b}")
            elif a != b:
                diffs.append(f"line {i + 1}: ours |{g}| ref |{r}|")
                break
    return nval, diffs


def zero_sum_noise(diffs, case_dir, inp):
    """[report_only.p6_zero_sum_noise] (refdata/tolerances.toml): dipole-from-charges components that are zero up to
    summation noise. Scale: sum_i |x_i q_i| of that component, from the atoms in the JSON of `openmtf geom`."""
    import json
    keep, rep = [], []
    scale = None
    for x in diffs:
        m = re.match(r"line \d+: (\S+) vs (\S+)$", x)
        if not m or "Dipole" not in open(os.path.join(case_dir, "cpp", "out.txt")).read():
            keep.append(x)
            continue
        if scale is None:
            args = open(os.path.join(case_dir, "cpp_args.txt")).read().split("\n")[:-1]
            at_sel = args[args.index("--props") + 1] if "--props" in args else "all"
            j = json.loads(subprocess.run([CLI_PATH[0], "geom", inp, "--json"], capture_output=True, text=True, check=True).stdout)
            atoms = j["atoms"]
            if at_sel != "all":
                idx = []
                for part in at_sel.split(","):
                    a, _, b = part.partition("-")
                    idx += list(range(int(a), int(b or a) + 1))
                atoms = [atoms[i - 1] for i in idx]
            scale = [sum(abs(a["xyz_bohr"][k] * a["charge"]) for a in atoms) for k in range(3)]
        o, r = float(m.group(1)), float(m.group(2))
        lim = 1e-12 * max(scale)
        if abs(o) <= lim and abs(r) <= lim:
            rep.append(f"{o:.5e} vs {r:.5e} (limit {lim:.3e})")
        else:
            keep.append(x)
    return keep, rep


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


def plane_parallel_flip(d, inp, cli):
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
    no = normal(open(os.path.join(d, "cpp", "out.txt")).read())
    if not nr or not no or any(abs(a + b) > unit(str(b)) for a, b in zip(no, nr)):
        return None
    args = open(os.path.join(d, "cpp_args.txt")).read().split("\n")
    sel, plane = args[args.index("--plane") + 1].split(";")
    atoms = json.loads(subprocess.run([cli, "geom", inp, "--json"], capture_output=True, text=True, check=True).stdout)["atoms"]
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


def point_report_compare(ref, ours):
    """Main menu 1 output with the confirmed P2 rules (refdata/tolerances.toml [point_report] and
    [derivative_components]; tools/parity/p2_point_report_parity.py): eigenvectors by reconstruction
    V diag(lambda) V^T (column signs and rotations in degenerate subspaces allowed), stress tensor abs 2e-17,
    gradient/Hessian components 1e-14 x scale, scalars 2 printed units, others 1 unit. The function-specific scale
    bound of P2 (needs the untransformed input) is not applied here."""
    import math
    sys.path.insert(0, "/home/ruigengji/openMTF/tools/parity")
    from p2_point_report_parity import parse_num, tokens
    rt, ot = tokens(ref), tokens(ours)
    if len(rt) != len(ot):
        return 0, [f"{len(ot)} numbers vs {len(rt)}"]
    rho = next((abs(parse_num(t)[0]) for t, cat, _ in ot if cat == "rho"), 0.0)
    scales = {cat: max([rho] + [abs(parse_num(t)[0]) for t, c, _ in ot if c == cat and t.upper() != "NAN"]) for cat in ("grad", "hessian")}
    eigen_ok = set()
    for start in range(0, len(rt) - 8):
        if rt[start][1] != "eigenvector" or (start > 0 and rt[start - 1][1] == "eigenvector"):
            continue
        if any(rt[start + q][1] != "eigenvector" for q in range(9)):
            continue
        ls = start - 3
        if ls < 0 or any(rt[ls + q][1] != "eigenvalue" for q in range(3)):
            continue
        rlam = [parse_num(rt[ls + q][0])[0] for q in range(3)]
        olam = [parse_num(ot[ls + q][0])[0] for q in range(3)]
        if any(abs(olam[q] - rlam[q]) > parse_num(rt[ls + q][0])[1] for q in range(3)):
            continue
        rv = [parse_num(rt[start + q][0])[0] for q in range(9)]
        ov = [parse_num(ot[start + q][0])[0] for q in range(9)]
        orth = max(abs(sum(ov[3*i+a] * ov[3*i+b] for i in range(3)) - (a == b)) for a in range(3) for b in range(3))
        if orth > 1e-8:
            continue
        rec = lambda v, lam: [[sum(v[3*i+k] * lam[k] * v[3*j+k] for k in range(3)) for j in range(3)] for i in range(3)]
        rr, oo = rec(rv, rlam), rec(ov, olam)
        sc = max(abs(x) for row in rr for x in row)
        if max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3)) <= max(1e-12, 3e-10 * sc):
            eigen_ok.update(range(start, start + 9))
    bad = []
    for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot)):
        if j in eigen_ok:
            continue
        if a.upper() == "NAN" or b.upper() == "NAN":
            if not (a.upper() == b.upper() == "NAN"):
                bad.append(f"{label}: {b} vs {a}")
            continue
        rv, u = parse_num(a)
        ov, _ = parse_num(b)
        d = abs(ov - rv)
        ok = d <= u * (2 if cat == "scalar" else 1) * (1 + 1e-6)
        if not ok and cat == "stress":
            ok = d <= 2e-17
        if not ok and cat in scales:
            ok = d <= 1e-14 * scales[cat]
        if not ok:
            bad.append(f"{label} [{cat}]: {b} vs {a}")
    return len(rt), bad



# ---- grid cases (main function 5, `openmtf grid`)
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
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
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
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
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


def igm_roundoff():
    import tomllib
    with open("/home/ruigengji/openMTF/refdata/tolerances.toml", "rb") as fh:
        return tomllib.load(fh)["report_only"]["igm_dg_inter"]


def igm_dg_inter_rule(f, ref, got):
    """[report_only.igm_dg_inter] (as experiments/2026-12-04_P4R_M2/run_cpp.py compare_output): output.txt first value
    column of each 4-token line and the dg_inter.cub data; both |values| <= near_zero_max and |diff| <= abs_tol -> report"""
    R = igm_roundoff()
    k, b = cmp_text(ref, got)
    if not b:
        return k, b, 0
    r, g = ref.split(), got.split()
    if len(r) != len(g):
        return k, b, 0
    start = 0
    if f.endswith(".cub"):
        L = ref.split("\n")
        start = sum(len(x.split()) for x in L[:6 + abs(int(L[2].split()[0]))])
    fails, rep = [], 0
    for i, (a, c) in enumerate(zip(r, g)):
        if a == c:
            continue
        try:
            x, y = float(a.replace("D", "E")), float(c.replace("D", "E"))
        except ValueError:
            fails.append(f"{a} vs {c}")
            continue
        if NUM.match(a) and NUM.match(c) and abs(Decimal(fnum(c)) - Decimal(fnum(a))) <= unit(a):
            continue
        if ((f == "output.txt" and i % 4 == 0) or (f != "output.txt" and i >= start)) and abs(x) <= R["near_zero_max"] and \
                abs(y) <= R["near_zero_max"] and abs(x - y) <= R["abs_tol"]:
            rep += 1
            continue
        fails.append(f"{a} vs {c}")
    return k, fails, rep


def promol_rdg_bounds(inp, q, ijk):
    """[p2_functions] bound for function 14: 0.1616 * 1e-14 * s / rho^(4/3), s = max(rho, max |grad component|) of the
    promolecular density. rho = |function 16| (sign(lambda2)rho_promol); |grad| from function 14 itself. When |grad| < rho,
    s = rho exactly; otherwise the max component is not available from these functions and the bound is not applied."""
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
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
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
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

CLI_PATH = [None]



def _actions(args):
    return args[args.index("--actions") + 1] if "--actions" in args else ""


def moment_noise(b, mine, inp, args):
    """[report_only.p6_zero_sum_noise] moment extension (user 2026-12-08): 200 -> 11 first/second moments and the
    system quadrupole; |ours - ref| <= 1e-12 x S (sum of absolute terms of that component on the same Becke grid)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(CLI_PATH[0]))), "python"))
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
    j = json.loads(subprocess.run([CLI_PATH[0], "geom", inp, "--json"], capture_output=True, text=True, check=True).stdout)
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
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(CLI_PATH[0]))), "python"))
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


def main(run, cli, only):
    CLI_PATH[0] = cli
    tot = nbad = nrep = 0
    rep_before = 0  # per-case reported count on the PASS/FAIL line (2026-12-09, to trace run-to-run changes)
    tie_cache, tie_reported = {}, set()
    for name in sorted(os.listdir(os.path.join(run, "cases"))):
        if only and name not in only:
            continue
        d = os.path.join(run, "cases", name)
        main_file = open(os.path.join(d, "main.txt")).read().strip()
        inp = main_file if main_file.startswith("/") else os.path.join(EX, main_file)
        if os.path.exists(os.path.join(d, "cpp_main.txt")):  # openMTF loads another file of the same data (e.g. x.37 for x.31 + "37")
            cm = open(os.path.join(d, "cpp_main.txt")).read().strip()
            inp = cm if cm.startswith("/") else os.path.join(EX, cm)
        refs = sorted(f for f in os.listdir(d) if f.startswith("out."))
        cd = os.path.join(d, "cpp")
        os.makedirs(cd, exist_ok=True)
        sub = open(os.path.join(d, "cmd.txt")).read().strip() if os.path.exists(os.path.join(d, "cmd.txt")) else "geom"
        args = [cli, sub, inp]
        if os.path.exists(os.path.join(d, "cpp_args.txt")):
            args += open(os.path.join(d, "cpp_args.txt")).read().split("\n")[:-1]
        if os.environ.get("PARITY_NTHREADS") and sub == "modwfn" and "--nthreads" not in args:  # thread-count probe
            args += ["--nthreads", os.environ["PARITY_NTHREADS"]]
        screen = os.path.exists(os.path.join(d, "block.txt"))
        for f in refs:
            args += ["--export-" + f.split(".")[1], f]
        p = subprocess.run(args, cwd=cd, capture_output=True, text=True, errors="replace")  # the original prints a few non-UTF-8 bytes
        open(os.path.join(cd, "out.txt"), "w").write(p.stdout + p.stderr)
        ee = os.path.join(d, "expect_error.txt")
        if os.path.exists(ee):  # both programs must report this error
            msg = open(ee).read().strip()
            ok = p.returncode != 0 and msg in p.stderr and msg in open(os.path.join(d, "ref.out"), errors="replace").read()
            nbad += not ok
            print(f"{'PASS' if ok else 'FAIL'} {name}: expected error " + ("reported by both" if ok else f"rc={p.returncode} {p.stderr.strip()}"))
            continue
        if p.returncode != 0:
            nbad += 1
            print(f"FAIL {name}: rc={p.returncode} {p.stderr.strip()}")
            continue
        nv, bad = 0, []
        if os.path.exists(os.path.join(d, "files.txt")):
            refs = refs + open(os.path.join(d, "files.txt")).read().split()
        lmo_ok = None  # main function 19 self-check (computed once per case)
        lmo_differs = False
        # illcond.txt (same syntax as bugfix.txt): differences of an ill-conditioned problem recorded as known by the user
        # (2026-12-09, 200 -> 13 fit by 15 occupied orbital densities); reported under [known_ill_conditioned]
        illcond_case = os.path.exists(os.path.join(d, "illcond.txt"))
        fixed = {}  # bugfix.txt: "FILE:L1,L2,..." lines that differ because openMTF fixes a bug of the original;
        # "FILE:@SECTION" = every line of that .fch array section (resolved in the original's file)
        for fixfile in ("bugfix.txt", "illcond.txt"):
            if not os.path.exists(os.path.join(d, fixfile)):
                continue
            for l in open(os.path.join(d, fixfile)).read().split("\n"):
                if not l.strip():
                    continue
                fn, ls = l.split(":", 1)
                if ls == "*":  # "FILE:*": the original's whole file is affected by a fixed bug (reported, not compared)
                    fixed[fn] = "ALL"
                elif ls.startswith("@"):
                    sec = fch_sections(open(os.path.join(d, fn)).read())[ls[1:]]
                    fixed.setdefault(fn, set()).update(range(sec[0], sec[1] + 1))
                elif ls.startswith("~"):  # "FILE:~PREFIX": every line of the original's file starting with PREFIX
                    fixed.setdefault(fn, set()).update(i + 1 for i, x in enumerate(open(os.path.join(d, fn)).read().split("\n")) if x.startswith(ls[1:]))
                else:
                    fixed.setdefault(fn, set()).update(int(x) for x in ls.split(","))

        def drop_fixed(f, b):
            nonlocal nrep
            if f not in fixed:
                return b
            if fixed[f] == "ALL":
                if b:
                    nrep += len(b)
                    if illcond_case:
                        print(f"    report [known_ill_conditioned] {name}: {f}: whole file ({len(b)} differences)")
                    else:
                        print(f"    report [bugfix] {name}: {f}: whole file affected by a bug of the original ({len(b)} differences)")
                return []
            nb0 = len(b)
            b = [x for x in b if not (re.match(r"line (\d+):", x) and int(re.match(r"line (\d+):", x).group(1)) in fixed[f])]
            if nb0 > len(b):
                nrep += nb0 - len(b)
                if illcond_case:
                    print(f"    report [known_ill_conditioned] {name}: {f}: {nb0 - len(b)} values")
                else:
                    print(f"    report [bugfix] {name}: {f}: {nb0 - len(b)} values differ on lines fixed by openMTF")
            return b
        for f in refs:
            fo, fr = f.split("=") if "=" in f else (f, f)  # "ours=ref": our file vs a differently named file of the original
            ref, got = open(os.path.join(d, fr)).read(), open(os.path.join(cd, fo)).read()
            f = fo
            # outmolden writes the wall-clock date and time in its title line: not compared
            ref, got = [re.sub(r"(?m)^Generated by Multiwfn  Date: .*$", "Generated by Multiwfn  Date: (time)", x) for x in (ref, got)]
            if f == "new.mwfn" and os.path.exists(os.path.join(d, "cpp_args.txt")) and "--fch-no" in open(os.path.join(d, "cpp_args.txt")).read():
                k, b = cmp_text(ref, got)  # 200 -> 16 natural orbitals
                b = drop_fixed(f, b)
                b, rep, bf, summ = nos_rule(b, ref, got, d, cd, inp)
                nv += k
                nrep += rep
                print(f"    report [p6_no_orbitals] {name}: {summ}")
                bad += [f"{f}: {x}" for x in (bf + b)[:6]] + ([f"{f}: ... {len(bf) + len(b)} failures"] if len(bf) + len(b) > 6 else [])
                continue
            if f == "new.fch" and "--orbloc" in open(os.path.join(d, "cpp_args.txt")).read() and ref != got:
                k, b = cmp_text(ref, got)
                nv += k
                if lmo_ok is None:
                    lmo_ok = orbloc_check(d, cd, inp, cli)
                    print(f"    report [p6_lmo_nonunique] {name}: self-check {'passed' if lmo_ok[0] else 'FAILED'}: {lmo_ok[1]}")
                    bad += [f"lmo: {x}" for x in lmo_ok[2]]
                Rs = fch_sections(ref)
                lines = set()
                for nm in ("Alpha MO coefficients", "Beta MO coefficients", "Alpha Orbital Energies", "Beta Orbital Energies"):
                    if nm in Rs:
                        lines |= set(range(Rs[nm][0], Rs[nm][1] + 1))
                rest = []
                for x in b:
                    m = re.match(r"line (\d+):", x)
                    if m and int(m.group(1)) in lines:
                        nrep += 1
                        lmo_differs = True
                    else:
                        rest.append(x)
                b, rep = matrix_rounding(rest, ref)
                nrep += rep
                bad += [f"{f}: {x}" for x in b[:6]]
                continue
            if f in ("LMOcen.txt", "LMOdip.txt") and lmo_differs and lmo_ok and lmo_ok[0]:  # [p6_lmo_nonunique]
                k, b = cmp_text(ref, got)
                nv += k
                if b:
                    nrep += len(b)
                    print(f"    report [p6_lmo_nonunique] {name}: {f}: {len(b)} differences (other but equivalent LMOs)")
                continue
            if f == "biortho.fch":  # [report_only.p6_biortho_orbitals]
                k, b = cmp_text(ref, got)
                b, rep, bf, summ = biortho_rule(b, ref, got, d, cd)
                nrep += rep
                print(f"    report [p6_biortho_orbitals] {name}: {summ}")
                bad += [f"{f}: {x}" for x in bf[:6]] + ([f"{f}: ... {len(bf)} self-check failures"] if len(bf) > 6 else [])
                b, rep = matrix_rounding(b, ref)
                nv += k
                nrep += rep
                if rep:
                    print(f"    report [p6_matrix_rounding] {name}: {f}: {rep} matrix elements within 1e-12 x matrix max")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if f in ("integrate.txt", "neg_rhodiff.txt", "zero_rhodiff.txt") and ref != got:  # [p6_fukui_shannon_points]
                k, b, rep = fukui_points_rule(ref, got, inp, args)
                nv += k
                nrep += rep
                if rep:
                    print(f"    report [p6_fukui_shannon_points] {name}: {f}: {rep} lines within the rounding of rho1 - rho2 and the Becke weight")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if args[1] == "other" and "fitatm=" in _actions(args) and ref != got and (f in ("fitdens.txt", "fitparm.txt") or re.match(r"\d{3}_\w+\.txt$", f)):
                if lm_fit_quality(open(os.path.join(d, "ref.out"), errors="replace").read(), p.stdout):
                    k, b = cmp_text(ref, got)
                    nv += k
                    nrep += len(b)
                    if b:
                        print(f"    report [p6_lm_fit_quality] {name}: {f}: {len(b)} differences (fit quality within the criterion)")
                    continue
            if f == "rotate.txt" and ref != got:  # plane-normal sign (user 2026-12-09)
                k, b, rep = rotate_normal_flip(ref, got)
                nv += k
                nrep += rep
                if rep:
                    print(f"    report [p6_mpp_plane_normal_sign] {name}: rotate.txt: {rep} frames with the ring normal reversed")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if f == "new.xyz" and os.path.exists(os.path.join(d, "displace.txt")):  # [p6_random_displacement]
                sp = open(os.path.join(d, "displace.txt")).read().split(";")
                spec = (str2list(sp[0]), int(sp[1]), float(sp[2]), int(sp[3]))
                j = json.loads(subprocess.run([CLI_PATH[0], "geom", inp, "--json"], capture_output=True, text=True, check=True).stdout)
                names = [ln.split()[0] for ln in ref.split("\n")[2:2 + len(j["atoms"])]]  # element names of the original's first frame
                base = [(names[i], *(x * 0.529177210903 for x in at["xyz_bohr"])) for i, at in enumerate(j["atoms"])]
                pr = displacement_check(ref, base, spec)
                po = displacement_check(got, base, spec)
                nv += len(base) * 3 * spec[3]
                if pr:
                    print(f"    note [p6_random_displacement] {name}: the original's new.xyz: " + "; ".join(pr[:3]))
                bad += [f"{f}: ours: {x}" for x in po[:6]]
                nrep += 1
                print(f"    report [p6_random_displacement] {name}: new.xyz checked statistically (original: {'ok' if not pr else 'see note'}, ours: {'ok' if not po else 'FAIL'})")
                continue
            if f == "intpt.txt" and ref != got:  # [becke_weight] (user 2026-12-03): column 6 within max(1 unit, 1e-15)
                k, b = cmp_text(ref, got)
                rl, gl = ref.split("\n"), got.split("\n")
                keep = []
                for x in b:
                    m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
                    if m:
                        ln = int(m.group(1)) - 1
                        rt, gt = rl[ln].split(), gl[ln].split()
                        if len(rt) == 6 and gt[5] == m.group(2) and rt[5] == m.group(3) and \
                                abs(float(m.group(2)) - float(m.group(3))) <= 1e-15:
                            continue
                    keep.append(x)
                nv += k
                bad += [f"{f}: {x}" for x in keep[:6]] + ([f"{f}: ... {len(keep)} differences"] if len(keep) > 6 else [])
                continue
            if f.endswith(".47") and ref != got:  # [p6_matrix_rounding] on the .47 matrices (user 2026-12-07)
                k, b = cmp_text(ref, got)
                b = drop_fixed(f, b)
                b, rep = nbo47_rounding(b, ref)
                nv += k
                nrep += rep
                if rep:
                    print(f"    report [p6_matrix_rounding] {name}: {f}: {rep} matrix elements within 1e-12 x matrix max")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if (f.endswith((".fch", ".mwfn")) or f in MATPRINT_FILES) and ref != got:  # [p6_matrix_rounding]
                k, b = cmp_text(ref, got)
                b = drop_fixed(f, b)
                b, rep = matrix_rounding(b, ref) if f.endswith((".fch", ".mwfn")) else (
                    tri_rounding(b, ref) if f == "Fock.txt" else matprint_rounding(b, ref))
                if f == "AdNDP.mwfn":  # 14: coefficients = AONAO x AdNDP vectors (matrix transform); matrix = all $Coeff values
                    b, rep2 = coeff_rounding(b, ref)
                    rep += rep2
                nv += k
                nrep += rep
                if rep:
                    print(f"    report [p6_matrix_rounding] {name}: {f}: {rep} matrix elements within 1e-12 x matrix max")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if args[1] == "igm" and f in ("output.txt", "dg_inter.cub") and name in igm_roundoff()["cases"] and ref != got:
                k, b, rep = igm_dg_inter_rule(f, ref, got)  # [report_only.igm_dg_inter]
                nv += k
                if rep:
                    nrep += rep
                    print(f"    report [igm_dg_inter] {name}: {f}: {rep} near-zero dg_inter values")
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if args[1] == "weak" and f in ("output.txt", "func2.cub") and ref != got:  # [p2_functions] noise of RDG
                k, b = cmp_text(ref, got)
                b = weak_rdg_rule(b, f, ref, got, inp, args)
                nv += k
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if args[1] == "grid" and f.endswith(".cub") and ref != got:  # [p2_functions] noise of function 13
                k, b = cmp_text(ref, got)
                b, _ = grid_cube_rule(b, ref, got, inp, args)
                nv += k
                bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
                continue
            if f.startswith("NOCV_") and f.endswith(".cub") and ref != got:  # [report_only.p6_nocv_orbital_sign] (user 2026-12-07)
                rl, gl = ref.split("\n"), got.split("\n")
                nat = abs(int(rl[2].split()[0]))
                hdr_ok = len(rl) == len(gl) and cmp_text("\n".join(rl[:6 + nat]), "\n".join(gl[:6 + nat]))[1] == []
                rt = [t for l in rl[6 + nat:] for t in l.split()]
                gt = [t for l in gl[6 + nat:] for t in l.split()]
                same = flip = len(rt) == len(gt)
                for a, b in zip(rt, gt):
                    u = unit(a) * Decimal("1.0000001")
                    da, db = Decimal(fnum(a)), Decimal(fnum(b))
                    same = same and abs(da - db) <= u
                    flip = flip and abs(da + db) <= u
                nv += len(rt)
                if hdr_ok and (same or flip):
                    nrep += 1
                    print(f"    report [p6_nocv_orbital_sign] {name}: {f}: {len(rt)} values, " + ("same within 1 unit" if same else "opposite overall sign"))
                else:
                    bad.append(f"{f}: neither equal nor of opposite overall sign (header ok: {hdr_ok})")
                continue
            if f == "distmap.txt":  # 26 -> 10: the original writes X/Y from 0 (plane origin unset); ours from the range start
                rr = [l.split() for l in ref.split("\n") if l.strip()]
                gg = [l.split() for l in got.split("\n") if l.strip()]
                offs = {(round(float(g[0]) - float(r[0]), 5), round(float(g[1]) - float(r[1]), 5)) for r, g in zip(rr, gg)}
                if len(rr) != len(gg) or len(offs) != 1:
                    bad.append(f"{f}: X/Y columns are not a constant offset of the original's ({len(offs)} offsets)")
                else:
                    nrep += 1
                    print(f"    report [p6_distmap_origin_fix] {name}: X/Y offset by {offs.pop()} Angstrom (original writes from 0)")
                k, b = cmp_text("\n".join(r[2] for r in rr), "\n".join(g[2] for g in gg))
                nv += k
                bad += [f"{f}: {x}" for x in b[:6]]
                continue
            if ref == got:
                nv += cmp_text(ref, got)[0]
                continue
            k, b = cmp_text(ref, got)
            nv += k
            b = drop_fixed(f, b)
            if f.endswith(".wfn") and b:
                b, rep = wfn_coef_rounding(b, ref)
                nrep += rep
                if rep:
                    print(f"    report [p6_matrix_rounding] {name}: {f}: {rep} MO coefficients within 1e-12 x matrix max")
            bad += [f"{f}: {x}" for x in b[:6]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 6 else [])
        if screen:  # compare the original's screen block with ours
            bl = open(os.path.join(d, "block.txt")).read().split("\n")
            start, end = bl[:2]
            skip = [x for x in (bl[2].split("|") if len(bl) > 2 else []) if x]
            ref_lines = open(os.path.join(d, "ref.out"), errors="replace").read().split("\n")
            after = start.startswith("AFTER:")
            if after:
                m = start[len("AFTER:"):]
                i0 = next((i + 1 for i, l in enumerate(ref_lines) if m in l), None)
            else:
                i0 = next((i for i, l in enumerate(ref_lines) if l.startswith(start)), None)
            if i0 is None:
                bad.append("screen: block start not found in ref.out")
            else:
                i1 = next(i for i in range(i0 + 1, len(ref_lines)) if end in ref_lines[i])
                drop_blank = "<blank>" in skip
                seg = ref_lines[i0:i1]
                for x in [x for x in skip if x.startswith("<dropmid:")]:  # keep only the last of repeated menu displays
                    mk = x[len("<dropmid:"):-1]
                    hits = [i for i, l in enumerate(seg) if mk in l]
                    if len(hits) > 1:
                        seg = seg[:hits[0]] + seg[hits[-1]:]
                skip = [x for x in skip if x != "<blank>" and not x.startswith("<dropmid:")]
                ref_block = [l for l in seg if not any(x in l for x in skip) and not (drop_blank and not l.strip())]
                ref_lines = ref_lines[:i0] + ref_block
                i1 = i0 + len(ref_block)
                ours = p.stdout.split("\n")
                our_start = bl[3] if len(bl) > 3 and bl[3] else None
                if our_start:
                    j0 = next((i for i, l in enumerate(ours) if l.startswith(our_start)), None)
                else:
                    j0 = 0 if after else next((i for i, l in enumerate(ours) if l.startswith(start)), None)
                if j0 is None:
                    bad.append("screen: block start not found in our output")
                else:
                    if drop_blank:
                        ours = ours[:j0] + [l for l in ours[j0:] if l.strip()]
                    if len(bl) > 4 and bl[4] == "skip_ours":  # apply the same skip patterns to our lines
                        ours = ours[:j0] + [l for l in ours[j0:] if not any(x in l for x in skip)]
                    mine = ours[j0:j0 + i1 - i0]
                    mine += [""] * (i1 - i0 - len(mine))  # trailing blank lines of the original's block
                    if "--gtf-eri" in args or "--orb-eri" in args:
                        mine, rep = naive_eri_pi(mine)
                        nrep += rep
                        print(f"    report [bugfix] {name}: {rep} ERI values rescaled by the original's single-precision PI factor")
                    if "--orb-corres" in " ".join(args):
                        mine, rep = orbcorres_ties(ref_lines[i0:i1], mine, cd)
                        if rep:
                            nrep += rep
                            print(f"    report [p6_orbcorres_ties] {name}: {rep} indices of 0.00% entries ordered differently (overlap 0.000000)")
                    if args[1] == "adndp":
                        mine, rep = adndp_ties(ref_lines[i0:i1], mine)
                        if rep:
                            nrep += rep
                            print(f"    report [p6_adndp_ties] {name}: {rep} candidate rows of tie groups (same printed occupation) ordered differently")
                    if our_start and our_start.startswith(" Density of all electrons"):
                        k, b = point_report_compare("\n".join(ref_lines[i0:i1]), "\n".join(mine))
                    else:
                        k, b = cmp_text("\n".join(ref_lines[i0:i1]), "\n".join(mine))
                    if b and start.startswith(" Plane equation"):
                        flip = plane_flip(ref_lines[i0:i1], mine)
                        if flip:
                            nrep += 1
                            print(f"    report [p6_mpp_plane_normal_sign] {name}: {flip}")
                            b = []
                    if b and "--orbloc" in args:  # [p6_lmo_nonunique]
                        if lmo_ok is None:
                            lmo_ok = orbloc_check(d, cd, inp, cli)
                            print(f"    report [p6_lmo_nonunique] {name}: self-check {'passed' if lmo_ok[0] else 'FAILED'}: {lmo_ok[1]}")
                            bad += [f"lmo: {x}" for x in lmo_ok[2]]
                        nrep += len(b)
                        print(f"    report [p6_lmo_nonunique] {name}: {len(b)} screen differences (iterations / compositions / energies of other but equivalent LMOs)")
                        b = []
                    if b and "--hf-energy" in args:  # [p6_hf_energy_noise]: 1e-13 x largest |energy component| of the block
                        blk = ref_lines[i0:i1]
                        emax = max([abs(float(fnum(t))) for l in blk if "(E_" in l and "Hartree" in l for t in TOK.findall(l) if NUM.match(t)] or [0])
                        keep = []
                        for x in b:
                            m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
                            if m and "(E_" in blk[int(m.group(1)) - 1] and abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) <= 1e-13 * emax:
                                nrep += 1
                                print(f"    report [p6_hf_energy_noise] {name}: {blk[int(m.group(1)) - 1].split(':')[0].strip()}: {m.group(2)} vs {m.group(3)}")
                                continue
                            keep.append(x)
                        b = keep
                    if b and ("--gtf-eri" in args or "--orb-eri" in args):  # [bugfix]: naive_eri's single-precision Rys constants
                        keep = []
                        for x in b:
                            m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
                            if m and "Two-electron integral is" in ref_lines[i0 + int(m.group(1)) - 1]:
                                g_, r_ = float(fnum(m.group(2))), float(fnum(m.group(3)))
                                nrep += 1
                                print(f"    report [bugfix] {name}: ERI {m.group(2)} vs {m.group(3)} (relative {abs(g_ - r_) / max(abs(r_), 1e-300):.1e}; "
                                      "original's single-precision Rys constants)")
                                continue
                            keep.append(x)
                        b = keep
                    if b and start.startswith(" Coordinate of origin"):  # grid statistics
                        blk = ref_lines[i0:i1]
                        keep = []
                        for x in b:
                            m = re.match(r"line (\d+): (\S+) vs (\S+)$", x)
                            if m and int(m.group(1)) >= 2 and "Summing up" in blk[int(m.group(1)) - 2]:
                                # [list_directed] (user 2026-12-03): rel 1e-10
                                if abs(Decimal(fnum(m.group(2))) - Decimal(fnum(m.group(3)))) <= max(unit(m.group(3)), Decimal("1e-10") * abs(Decimal(fnum(m.group(3))))):
                                    continue
                            ext_line = blk[int(m.group(1)) - 1] if m else ""
                            if m and ("The minimum is" in ext_line or "The maximum is" in ext_line):
                                # [report_only.p6_grid_extreme_ties] (user 2026-12-07): same printed value, tied positions
                                rt, gt = TOK.findall(ext_line), TOK.findall(mine[int(m.group(1)) - 1])
                                rv = [t for t in rt if NUM.match(t)]
                                gv_ = [t for t in gt if NUM.match(t)]
                                if len(rv) == 4 and len(gv_) == 4 and rv[0] == gv_[0] and rv[1:] != gv_[1:]:
                                    key = (name, int(m.group(1)))
                                    if key not in tie_cache:
                                        tie_cache[key] = grid_extreme_tie(inp, args, [float(t) for t in rv[1:]], [float(t) for t in gv_[1:]])
                                    ok_, why_ = tie_cache[key]
                                    if ok_:
                                        if key not in tie_reported:
                                            tie_reported.add(key)
                                            nrep += 1
                                            print(f"    report [p6_grid_extreme_ties] {name}: {ext_line.strip()[:15]} position differs; {why_}")
                                        continue
                            if m and "The minimum is" in blk[int(m.group(1)) - 1] and "--func" in args and args[args.index("--func") + 1] == "13":
                                # [p2_functions]: RDG minimum value (noise); located at the same point by both
                                rt, gt = TOK.findall(blk[int(m.group(1)) - 1]), TOK.findall(mine[int(m.group(1)) - 1])
                                if rt[-4:] == gt[-4:]:
                                    vals = [t for t in rt if NUM.match(t)]
                                    pos = [float(t) for t in vals[1:4]]
                                    gx = re.findall(r"[-+]?\d+\.\d+", open(os.path.join(cd, [f for f in refs if f.endswith(".cub")][0])).read().split("\n")[2])
                                    keep_it = True
                                    try:
                                        import numpy as np
                                        sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
                                        import openmtf
                                        w_ = openmtf.load(inp)
                                        g_ = w_.grid(1, grid_spec(args))
                                        o_, V_ = g_["origin"], g_["vectors"]
                                        best = min(((sum((o_[c] + V_[0][c] * i + V_[1][c] * j + V_[2][c] * k - pos[c]) ** 2 for c in range(3)), (i, j, k))
                                                    for i in range(g_["nx"]) for j in range(g_["ny"]) for k in range(g_["nz"])))[1]
                                        bd = grid_scale_bounds(inp, args, [best])[0]
                                        keep_it = abs(float(fnum(m.group(2))) - float(fnum(m.group(3)))) > bd
                                    except Exception as e:  # noqa: BLE001
                                        print(f"    [p2_functions] {name}: check failed: {e}")
                                    if not keep_it:
                                        continue
                            keep.append(x)
                        b = keep
                    if b and any("Molecular volume:" in l for l in ref_lines[i0:i1]):  # [p6_mc_volume]: 4 sigma
                        b = mc_volume_check(b, ref_lines[i0:i1], mine, name)
                    nv += k
                    if args[1] == "other" and "moment=" in _actions(args) and b:
                        b, rep = moment_noise(b, mine, inp, args)
                        nrep += rep
                        if rep:
                            print(f"    report [p6_zero_sum_noise] {name}: {rep} moment components within 1e-12 x sum of absolute terms")
                    if args[1] == "other" and "fitatm=" in _actions(args) and b and \
                            lm_fit_quality(open(os.path.join(d, "ref.out"), errors="replace").read(), p.stdout):
                        keep = []
                        for x in b:
                            m = re.match(r"line (\d+):", x)
                            ln = mine[int(m.group(1)) - 1] if m and int(m.group(1)) <= len(mine) else ""
                            rl = ref_lines[i0 + int(m.group(1)) - 1] if m and i0 + int(m.group(1)) - 1 < i1 else ""
                            # quality check 1 / 7 print the fitted density: covered by the same criterion; the actual density
                            # (text before "Diff:") must still agree exactly
                            post_fit = (re.match(r"^ #\s*\d+\s+r:", ln) and "Diff:" in ln and "Diff:" in rl
                                        and ln.split("Diff:")[0] == rl.split("Diff:")[0]) or \
                                       (ln.startswith(" Fitted density is") and rl.startswith(" Fitted density is"))
                            if post_fit or re.match(r"^ (STO|GTF)\s*\d+:", ln) or any(t in ln for t in ("Delete redundant function", "Integral of fitted density",
                                                                                                 "Fitted coefficients are scaled", "RMSE of fitting", "Pearson correlation")):
                                nrep += 1
                                continue
                            keep.append(x)
                        if len(keep) < len(b):
                            print(f"    report [p6_lm_fit_quality] {name}: {len(b) - len(keep)} screen values (fit quality within the criterion)")
                        b = keep
                    b = drop_fixed("screen", b)  # bugfix.txt "screen:L1,L2": block lines (1-based) affected by a fixed bug
                    b, rep = zero_sum_noise(b, d, inp)
                    nrep += len(rep)
                    bad += [f"screen: {x}" for x in b[:8]]
                    if rep:
                        print(f"    report [p6_zero_sum_noise] {name}: " + "; ".join(rep))
        if bad and name.startswith("op11"):
            why = plane_parallel_flip(d, inp, cli)
            if why:
                print(f"    report [p6_plane_parallel_normal_sign] {name}: {why}")
                nrep += 1
                bad = []
        tot += nv
        nbad += bool(bad)
        print(f"{'PASS' if not bad else 'FAIL'} {name}: {nv} values" + (f", reported {nrep - rep_before}" if nrep > rep_before else "")
              + "".join("\n    " + x for x in bad))
        rep_before = nrep
    print(f"TOTAL values {tot}, failed cases {nbad}, reported {nrep}")


if __name__ == "__main__":
    a = sys.argv[1:]
    only = a[a.index("--only") + 1:] if "--only" in a else []
    main(a[0], a[1], only)
