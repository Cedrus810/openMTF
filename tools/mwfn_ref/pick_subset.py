#!/usr/bin/env python3
"""T0.4: pick a stratified subset of points cases (format x wavefunction type, round-robin) and write
copies with a different thread count into refdata/cases/points_ntN/ (same case name -> runs/points/<f>/ntN/).

Usage: python3 -I tools/mwfn_ref/pick_subset.py --n 30 --nthreads 32
"""
import argparse, collections, itertools, json, re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "refdata" / "cases"
RUNS = ROOT / "refdata" / "runs"


def fmt_of(name):
    n = name.lower()
    for e in ("molden.input", "molden", "fchk", "fch", "wfn", "wfx", "mwfn"):
        if n.endswith("." + e):
            return "molden" if e.startswith("molden") else e
    return "?"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30)
    ap.add_argument("--nthreads", type=int, default=32)
    a = ap.parse_args()
    groups = collections.defaultdict(list)
    for f in sorted(set((CASES / "points").glob("*.toml"))):
        v = json.loads((RUNS / "inv" / f.stem / "nt1" / "values.json").read_text())
        wt = v["wfntype"][0][0] if v["wfntype"] else "?"
        groups[(fmt_of(f.stem), wt)].append(f)
    picked = []
    for batch in itertools.zip_longest(*groups.values()):
        for f in batch:
            if f is not None and len(picked) < a.n:
                picked.append(f)
    out = CASES / f"points_nt{a.nthreads}"
    out.mkdir(parents=True, exist_ok=True)

    def write(f):
        t = re.sub(r"^nthreads = .*$", f"nthreads = [{a.nthreads}]", f.read_text(), count=1, flags=re.M)
        (out / f.name).write_text(t)
    with ThreadPoolExecutor(32) as ex:
        list(ex.map(write, picked))
    print(f"{len(groups)} strata; picked {len(picked)} -> {out}")
    for f in picked:
        print("  ", f.stem)


if __name__ == "__main__":
    main()
