"""For showmatgau printouts (Cmat/Pmat/intmat.txt): every value differing by more than one printed unit, as
|diff| / max|value| of its matrix (matrices start at a '****' label line). usage: matprint_stats.py FILE CASE_DIR..."""
import re
import sys

NUMRE = re.compile(r"[-+]?\d*\.\d+(?:[eEdD][-+]?\d+|[-+]\d{3})?")


def fl(t):
    m = re.match(r"^([-+]?\d*\.\d+)([-+]\d{3})$", t)
    return float(m.group(1) + "E" + m.group(2)) if m else float(t.replace("D", "E"))


def unit(t):
    m = re.match(r"^[-+]?\d*\.(\d+)(?:[eEdD]([-+]?\d+)|([-+]\d{3}))?$", t)
    ex = m.group(2) or m.group(3)
    return 10.0 ** ((int(ex) if ex else 0) - len(m.group(1)))


def mats(path):
    out, cur = [], None
    for l in open(path).read().split("\n"):
        if "****" in l:
            cur = []
            out.append(cur)
            continue
        if cur is not None and l[:6].strip().isdigit():
            cur.append(NUMRE.findall(l[6:]))
    return out


fname = sys.argv[1]
worst = 0
for d in sys.argv[2:]:
    r, g = mats(d + "/" + fname), mats(d + "/cpp/" + fname)
    nbad = 0
    for mr, mg in zip(r, g):
        vmax = max((abs(fl(t)) for row in mr for t in row), default=0)
        for rr, gg in zip(mr, mg):
            for a, b in zip(rr, gg):
                if abs(fl(a) - fl(b)) > unit(a) * 1.0000001:
                    nbad += 1
                    worst = max(worst, abs(fl(a) - fl(b)) / vmax)
    if nbad:
        print(f"{d.split('/')[-1]:34s} {nbad:5d} values")
print("worst |diff|/matrix max:", f"{worst:.2e}")
