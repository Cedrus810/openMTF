"""Per-section statistics of value differences between two .mwfn files (ref, ours): count beyond one unit of the
last printed digit, max |diff|, and max |diff| / max |value in section|. usage: mwfn_diff_stats.py CASE_DIR..."""
import re
import sys

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+|[-+]\d{3})?$")


def sections(path):
    sec, out = "head", {}
    for line in open(path).read().split("\n"):
        if line.startswith("$") or line.startswith("#"):
            sec = line.split(",")[0]
            if sec == "$Coeff":
                sec = "orbital coefficients"
            continue
        if line.startswith(("Index=", "Type=", "Energy=", "Occ=", "Sym=")):
            sec2 = "orbital header"
        else:
            sec2 = sec
        out.setdefault(sec2, []).extend(t for t in line.replace("=", " ").split() if NUM.match(t))
    return out


def fl(tok):
    m = re.match(r"^([-+]?(?:\d+\.\d*|\.\d+))([-+]\d{3})$", tok)
    return float(m.group(1) + "E" + m.group(2)) if m else float(tok.replace("D", "E"))


def unit(tok):
    m = re.match(r"^[-+]?(\d*)\.(\d*)(?:[eEdD]([-+]?\d+)|([-+]\d{3}))?$", tok)
    if not m:
        return 1.0
    ex = m.group(3) or m.group(4)
    return 10.0 ** ((int(ex) if ex else 0) - len(m.group(2)))


for d in sys.argv[1:]:
    r, g = sections(d + "/new.mwfn"), sections(d + "/cpp/new.mwfn")
    for k in r:
        a, b = r[k], g.get(k, [])
        if len(a) != len(b):
            print(f"{d.split('/')[-1]} {k}: count {len(b)} vs {len(a)}")
            continue
        bad = [(fl(x), fl(y)) for x, y in zip(a, b) if abs(fl(x) - fl(y)) > unit(x) * 1.0000001]
        if bad:
            vmax = max(abs(fl(x)) for x in a)
            dmax = max(abs(x - y) for x, y in bad)
            print(f"{d.split('/')[-1]:32s} {k:28s} n={len(bad):6d} of {len(a):7d} max|diff|={dmax:.2e} max|val|={vmax:.2e} ratio={dmax / vmax:.1e}")
