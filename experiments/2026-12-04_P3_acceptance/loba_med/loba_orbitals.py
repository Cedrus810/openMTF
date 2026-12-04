"""Per-orbital check of LOBA/mLOBA attributions: original (outmedinfo=1, nt 1/2/4/8) vs openMTF.

Every (orbital, atom) attribution that differs between any two of {original nt1, nt2, nt4, nt8, openMTF} must be a
critical case on openMTF's own compositions:
  threshold mode: |composition - threshold| < 1e-10 (the orbital sits on the threshold)
  mLOBA:          the atom is among the tied maxima of that orbital (max - composition < 1e-9)
Fragment threshold attributions (LOBA with fragment) are checked the same way on the fragment sum.
Only occupied orbitals are compared: the original skips MOocc==0 in the atom loops (orbcomp.f90:1634,1643); its
fragment loop also prints 0.0000-electron lines for virtual orbitals, which change no printed number.
"""
import re
import sys

sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import openmtf  # noqa: E402

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
SECTIONS = [("LOBA 50", 50.0, False, False), ("LOBA 30", 30.0, False, False), ("mLOBA", None, True, False),
            ("LOBA 50 + fragment 1,2", 50.0, False, True), ("mLOBA + fragment 1,2", None, True, True)]
FRAG = [1, 2]
TOL_THR, TOL_TIE = 1e-10, 1e-9


def parse(path):
    """per result section: (set of (imo, iatm), set of imo attributed to the fragment, oxidation lines)"""
    chunks = open(path).read().split("Input 0 can exit")[1:]
    out = []
    for c in chunks:
        if "Oxidation state" not in c:
            continue
        c = c.split("Input percentage threshold")[0]
        atoms = {(int(m.group(1)), int(m.group(2))) for m in re.finditer(r"electrons in LMO\s+(\d+) are attributed to atom\s+(\d+)", c)}
        frag = {int(m.group(1)) for m in re.finditer(r"electrons in LMO\s+(\d+) are attributed to the defined fragment", c)}
        ox = [l.strip() for l in c.splitlines() if "Oxidation state" in l or "sum of oxidation" in l]
        out.append((atoms, frag, ox))
    return out


def cpp_attrib(comp, thr, mloba, frag, occ):
    natm, norb = comp.shape
    atoms, fr = set(), set()
    for imo in range(norb):
        if occ[imo] == 0:
            continue
        col = comp[:, imo]
        if mloba:
            atoms.add((imo + 1, int(col.argmax()) + 1))
        else:
            for i in range(natm):
                if col[i] > thr / 100:
                    atoms.add((imo + 1, i + 1))
            if frag and sum(col[a - 1] for a in FRAG) > thr / 100:
                fr.add(imo + 1)
    return atoms, fr


def critical(comp, imo, iatm, thr, mloba):
    col = comp[:, imo - 1]
    if mloba:
        return col.max() - col[iatm - 1] < TOL_TIE
    return abs(col[iatm - 1] - thr / 100) < TOL_THR


def critical_frag(comp, imo, thr):
    return abs(sum(comp[a - 1, imo - 1] for a in FRAG) - thr / 100) < TOL_THR


def main(mol, fname):
    w = openmtf.load(f"{EX}/{fname}")
    comp = w.loba(threshold=50.0)["atom_composition"]
    occ = list(w.occ)
    occupied = {i + 1 for i in range(comp.shape[1]) if occ[i] != 0}
    runs = {f"orig nt{nt}": parse(f"{mol}_nt{nt}.out") for nt in (1, 2, 4, 8)}
    for v in runs.values():  # keep occupied orbitals only (see module docstring)
        for k, (a, f, ox) in enumerate(v):
            v[k] = ({x for x in a if x[0] in occupied}, {x for x in f if x in occupied}, ox)
    nbad = 0
    print(f"== {mol}: {comp.shape[1]} orbitals, {comp.shape[0]} atoms")
    for s, (label, thr, mloba, frag) in enumerate(SECTIONS):
        sets = {k: (v[s][0], v[s][1]) for k, v in runs.items()}
        sets["openMTF"] = cpp_attrib(comp, thr, mloba, frag, occ)
        union_a = set().union(*(a for a, _ in sets.values()))
        union_f = set().union(*(f for _, f in sets.values()))
        diff_a = {x for x in union_a if not all(x in a for a, _ in sets.values())}
        diff_f = {x for x in union_f if not all(x in f for _, f in sets.values())}
        noncrit = [x for x in diff_a if not critical(comp, x[0], x[1], thr, mloba)]
        noncrit += [("frag", x) for x in diff_f if not critical_frag(comp, x, thr)]
        nbad += len(noncrit)
        orbs = sorted({x[0] for x in diff_a} | diff_f)
        print(f"  {label:24s} differing attributions: {len(diff_a)} atom + {len(diff_f)} fragment, "
              f"orbitals {orbs if orbs else '-'}; non-critical: {len(noncrit)} {noncrit[:5] if noncrit else ''}")
        for k, v in runs.items():
            print(f"      {k:9s} {' | '.join(v[s][2])}")
    cpp_ox = []
    for label, thr, mloba, frag in SECTIONS:
        r = w.loba(threshold=thr if thr else 50.0, mloba=mloba, fragment=FRAG if frag else None)
        cpp_ox.append(f"{label}: atoms {r['oxidation_state']} sum {r['sum']}" + (f" fragment {r['fragment']}" if frag else ""))
    print("  openMTF oxidation states:")
    for x in cpp_ox:
        print("      " + x)
    return nbad


if __name__ == "__main__":
    bad = main("O2", "O2.fch") + main("benzene", "benzene.fch")
    print(f"non-critical differing attributions: {bad}")
