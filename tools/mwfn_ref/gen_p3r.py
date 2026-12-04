#!/usr/bin/env python3
"""P3-R matrix-analysis reference cases (M1).

One case per basis-bearing wavefunction. Each case runs menu 7 methods 5--9,
menu 8 methods 1--3 on the HOMO, and menu 9 methods 1/2/3/4/5/6/11.
Run from the local reference workdir, never directly on NFS.
"""
import argparse
import json
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "refdata" / "cases"
RUNS = ROOT / "refdata" / "runs"


def q(s):
    return json.dumps(s, ensure_ascii=False)


def write_case(group, stem, wfn, stdin, nt, extra=None):
    d = CASES / group
    d.mkdir(parents=True, exist_ok=True)
    lines = [f"name = {q(group + '/' + stem)}", f"wavefunction = {q(wfn)}",
             f"stdin = {q(stdin)}", f"nthreads = [{nt}]", "rules = \"p3m1\""]
    for k, v in (extra or {}).items():
        lines.append(f"{k} = {json.dumps(v)}")
    (d / f"{stem}.toml").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--nthreads", type=int, default=1)
    a = ap.parse_args()
    n = 0
    for f in sorted(set((CASES / "points").glob("*.toml"))):
        stem = f.name[:-5]
        if a.only and stem not in a.only:
            continue
        c = tomllib.load(open(f, "rb"))
        inv = json.loads((RUNS / "inv" / stem / "nt1" / "values.json").read_text())
        if not inv["nbasis"]:
            continue
        nbasis = inv["nbasis"][0]["val"][0]
        if nbasis <= 0:
            continue
        natoms = int(inv["natoms"][0]["val"][0])
        homo = c["orbitals"][0]
        atoms = [[p[i] - c["offset_bohr"][i] for i in range(3)]
                 for p, k in zip(c["points_bohr"], c["point_kinds"]) if k.startswith("offset:")]
        s = "7\n5\n1\nn\n0\n6\n\nn\n7\nn\n8\nn\n9\nn\n0\n"
        s += "8\n"
        for method in (1, 2, 3):
            s += f"{method}\n{homo}\n0\n"
        s += "-10\n"
        s += "9\n1\nn\n3\nn\n4\nn\n"
        if natoms >= 2:
            pair = "1,2"
            s += f"2\n{pair}\n0\n5\n{pair}\n0,0\n6\n{pair}\n"
        if natoms >= 4:
            ring = ",".join(str(i) for i in range(1, min(natoms, 6) + 1))
            s += f"11\n{ring}\nq\n"
        s += "0\nq\n"
        write_case("p3r_m1", stem, c["wavefunction"], s, a.nthreads,
                   {"nbasis": nbasis, "natoms": natoms, "homo": homo})
        n += 1
    print(json.dumps({"p3r_m1": n}))


if __name__ == "__main__":
    main()
