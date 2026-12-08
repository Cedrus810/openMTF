"""Diagnose .47 differences per section: max |ours - ref| / max|matrix element| for each matrix (OVERLAP, DENSITY,
FOCK, DIPOLE: lower triangles of NBAS; LCAOMO: all coefficients), and the values outside these sections.
usage: python3 diff47.py CASE_DIR [CASE_DIR ...]"""
import re
import sys

NUM = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+")


def parse(text):
    nbas = int(re.search(r"NBAS=(\d+)", text).group(1))
    ntri = nbas * (nbas + 1) // 2
    secs, cur, vals = {}, None, []
    other = []
    for l in text.split("\n"):
        s = l.strip()
        if s in ("$OVERLAP", "$DENSITY", "$FOCK", "$DIPOLE", "$LCAOMO"):
            cur, vals = s, []
            continue
        if s == "$END" and cur:
            secs[cur] = vals
            cur = None
            continue
        if cur:
            vals += [float(x) for x in NUM.findall(l)]
        else:
            other += NUM.findall(l)
    return nbas, ntri, secs, other


for d in sys.argv[1:]:
    r = parse(open(d + "/new.47").read())
    g = parse(open(d + "/cpp/new.47").read())
    out = []
    for k, rv in r[2].items():
        gv = g[2].get(k, [])
        if len(gv) != len(rv):
            out.append(f"{k}: count {len(gv)} vs {len(rv)}")
            continue
        size = r[1] if k != "$LCAOMO" else len(rv)
        for m in range(0, len(rv), size):
            a, b = rv[m:m + size], gv[m:m + size]
            mx = max(abs(x) for x in a) or 1
            dm = max(abs(x - y) for x, y in zip(a, b))
            out.append(f"{k}[{m // size}] {dm / mx:.1e}")
    oth = sum(1 for x, y in zip(r[3], g[3]) if x != y) + abs(len(r[3]) - len(g[3]))
    print(d.split("/")[-1], " ".join(out), "| header/basis tokens differing:", oth)
