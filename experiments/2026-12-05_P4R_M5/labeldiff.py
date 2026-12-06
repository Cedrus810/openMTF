"""Grid-label comparison of basinana.txt (openMTF cpp/ vs reference) after mapping real attractors by position
(mirror images allowed: x -> -x etc. are NOT applied; attractors are matched to the nearest reference attractor
with the same value). usage: labeldiff.py CASE..."""
import sys, os
def load(p):
    L = open(p).read().split("\n")
    nr = int(L[2].split()[1]); na = int(L[1].split()[1])
    i = 4 + na + 1
    real = [tuple(float(x) for x in L[i + k].split()) for k in range(nr)]
    j = L.index(" #Correspondence between every grid and basin index (gridbas)") + 1
    k = L.index(" #If grid is interbasin (interbasgrid)")
    lab = [int(x) for l in L[j:k] for x in l.split()]
    return real, lab
for c in sys.argv[1:]:
    ro, lo = load(os.path.join("cases", c, "cpp", "basinana.txt"))
    rr, lr = load(os.path.join("cases", c, "basinana.txt"))
    if len(ro) != len(rr):
        print(c, "attractor count differs", len(ro), len(rr)); continue
    # map ours -> ref: identical value (printed) and closest position, else mirror position
    m = {}
    for i, a in enumerate(ro):
        best = min(range(len(rr)), key=lambda j: (abs(rr[j][3]-a[3]) > 1e-7*abs(a[3]), sum((rr[j][q]-a[q])**2 for q in range(3))))
        m[i+1] = best+1
    perm = sum(1 for k, v in m.items() if k != v)
    nd = sum(1 for a, b in zip(lo, lr) if (m.get(a, a) if a > 0 else a) != b)
    ninterior = sum(1 for b in lr if b != -2)
    print(f"{c:14s} attractors {len(ro):3d} renumbered {perm:3d}  labels differing after mapping {nd:7d} / {ninterior}")
