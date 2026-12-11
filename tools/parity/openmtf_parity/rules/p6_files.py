"""P6 file comparison and matrix-rounding rules ported from the archived runner."""
import math
import re
from decimal import Decimal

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

MATPRINT_FILES = ("Pmat.txt", "intmat.txt", "Fock.txt", "ovlpmat.txt", "CP2K_overlap.txt")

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
