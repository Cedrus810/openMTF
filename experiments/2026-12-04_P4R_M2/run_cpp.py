"""Compare P4-R M2 against Multiwfn using the P4-R M1 rules and the scoped IGM roundoff rule."""
import importlib.util
import os
import subprocess
import sys
import tomllib
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m1", os.path.join(HERE, "..", "2026-12-04_P4R_M1", "run_cpp.py"))
m1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m1)
CLI = m1.CLI
TOLERANCES = Path(HERE).parents[1] / "refdata" / "tolerances.toml"
with TOLERANCES.open("rb") as f:
    IGM_ROUNDOFF = tomllib.load(f)["report_only"]["igm_dg_inter"]
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
OPT = {"nci": "1", "ncipro": "2", "iri": "4", "dori": "5"}
POST = {"A": ["--scatter", "--cubes"], "B": ["--set-within", "-0.02,0.02,50", "--cubes"],
        "C": ["--set-outside", "-0.01,0.01,7", "--f2-range", "0.3,0.5"],
        "R": ["--set-within", "-0.02,0.02,50", "--restore", "--cubes"], "D": ["--screen-covalent", "--cubes"]}


IGM = {
    "igmPD_igm_A": ["--type", "1", "--frag", "1-13", "--frag", "c", "--sl2r", "1", "--scatter", "--cubes", "--pairs", "1,2", "--pair-grid", "1", "--pdb"],
    "igmPD_igmpro_A": ["--type", "1", "--frag", "1-13", "--frag", "c", "--sl2r", "2", "--scatter", "--cubes"],
    "igmPD_migm_A": ["--type", "-1", "--frag", "1-13", "--frag", "c", "--sl2r", "1", "--scatter", "--cubes", "--pairs", "1,2", "--pair-grid", "2", "--pdb"],
    "igmPD_igmh_A": ["--type", "2", "--frag", "1-13", "--frag", "c", "--scatter", "--cubes", "--pairs", "1,2", "--pair-grid", "2", "--pdb"],
    "igmPD_igmh_B": ["--type", "2", "--frag", "1-13", "--frag", "c", "--screen-intra", "-0.12,0.08", "--set-dg", "-0.04,-0.025,0", "--set-dginter", "-0.05,0.01,0.5", "--cubes", "--scatter"],
    "igmPD_igm_3frag": ["--type", "1", "--frag", "1-6", "--frag", "7-13", "--frag", "c", "--sl2r", "1", "--pairs", "2,3", "--pair-grid", "1", "--scatter"],
    "igmH2O_igmh_A": ["--type", "2", "--frag", "1", "--frag", "2", "--frag", "3", "--scatter", "--cubes", "--pairs", "1,3", "--pair-grid", "2", "--pdb"],
    "igmH2O_igm_a": ["--type", "1", "--frag", "a", "--sl2r", "2", "--scatter", "--cubes"],
    "igmO2_igmh_A": ["--type", "2", "--frag", "1", "--frag", "2", "--scatter", "--cubes", "--pairs", "1,2", "--pair-grid", "2", "--pdb"],
    "igmO2_migm_A": ["--type", "-1", "--frag", "1", "--frag", "2", "--sl2r", "2", "--scatter", "--cubes"],
}


VDW = {"vdwPhenolDimer_C": ["--probe", "6", "--cubes"], "vdwH2O_C": ["--probe", "6", "--cubes"],
       "vdwH2O_Ar": ["--probe", "18", "--cubes"]}


TRAJ = {"anci_all": ["--frames", "1,4", "--scatter", "--cubes", "--tfi", "--avgdens"]}
AIGM = {"aigm_all": ["--type", "1"], "amigm_all": ["--type", "-1"]}
AIGM_POST = ["--frag", "1-3", "--frag", "c", "--scatter", "--cubes", "--avgrdg", "--tfi", "--std"]


def cube_data_start(text):
    lines = text.splitlines()
    natoms = int(lines[2].split()[0])
    # These references are ordinary single-field cubes with a positive atom count.
    if natoms <= 0 or len(lines) <= 6 + natoms:
        raise ValueError("expected a single-field cube with atom records")
    return sum(len(line.split()) for line in lines[:6 + natoms])


def compare_output(name, filename, ref, got):
    if name not in IGM_ROUNDOFF["cases"] or filename not in ("output.txt", "dg_inter.cub"):
        count, failures = m1.cmp_text(ref, got)
        return count, failures, []

    r, g = ref.split(), got.split()
    if len(r) != len(g):
        return 0, [f"token count {len(r)} vs {len(g)}"], []
    scatter = filename == "output.txt"
    start = 0
    if not scatter:
        try:
            start = cube_data_start(ref)
            if cube_data_start(got) != start:
                return len(r), ["cube header length differs"], []
        except (IndexError, ValueError):
            return len(r), ["invalid cube header"], []

    failures, reported = [], []
    for i, (a, b) in enumerate(zip(r, g)):
        if m1.tok_equal(a, b):
            continue
        if (scatter and i % 4 == 0) or (not scatter and i >= start):
            try:
                x, y = float(a.replace("D", "E")), float(b.replace("D", "E"))
            except ValueError:
                pass
            else:
                limit = IGM_ROUNDOFF["near_zero_max"]
                error = abs(x - y)
                if abs(x) <= limit and abs(y) <= limit and error <= IGM_ROUNDOFF["abs_tol"]:
                    reported.append(error)
                    continue
        failures.append(f"{a} vs {b}")
    return len(r), failures, reported


def main(only=None):
    nfail = tot = nroundoff = 0
    names = sorted(os.listdir(os.path.join(HERE, "cases")))
    for name in names:
        if only and name not in only:
            continue
        d = os.path.join(HERE, "cases", name)
        cd = os.path.join(d, "cpp")
        os.makedirs(cd, exist_ok=True)
        main_file = open(os.path.join(d, "main.txt")).read().strip()
        if name in AIGM:
            args = [CLI, "aigm", os.path.join(HERE, "gen", main_file), "--grid-quality", "1", "--nthreads", "8"] + AIGM[name] + AIGM_POST
        elif name in TRAJ:
            args = [CLI, "anci", os.path.join(HERE, "gen", main_file), "--grid-quality", "1", "--nthreads", "8"] + TRAJ[name]
        elif name in VDW:
            args = [CLI, "vdwpot", f"{EX}/{main_file}", "--grid-quality", "1", "--nthreads", "8"] + VDW[name]
        elif name in IGM:
            args = [CLI, "igm", f"{EX}/{main_file}", "--grid-quality", "1", "--nthreads", "8"] + IGM[name]
        else:
            mol, kind, post = name.split("_")
            args = [CLI, "weak", f"{EX}/{main_file}", "--option", OPT[kind], "--grid-quality", "1", "--nthreads", "8"] + POST[post]
        p = subprocess.run(args, cwd=cd, capture_output=True, text=True)
        if p.returncode != 0:
            nfail += 1
            print(f"FAIL {name}: rc={p.returncode} {p.stderr.strip()}")
            continue
        nv, bad, roundoff = 0, [], []
        for f in sorted(os.listdir(d)):
            if f in ("in.txt", "main.txt", "ref.out", "cpp") or f.endswith(".ini"):
                continue
            g = os.path.join(cd, f)
            if not os.path.exists(g):
                bad.append(f"{f}: missing")
                continue
            k, b, reported = compare_output(name, f, Path(d, f).read_text(), Path(g).read_text())
            nv += k
            roundoff.extend(reported)
            bad += [f"{f}: {x}" for x in b[:5]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 5 else [])
        k, b = m1.cmp_report(open(os.path.join(d, "ref.out"), errors="replace").read(), p.stdout)
        nv += k
        bad += [f"screen: {x}" for x in b]
        tot += nv
        nfail += bool(bad)
        nroundoff += len(roundoff)
        note = f", {len(roundoff)} dg_inter roundoff (max |diff| {max(roundoff):.3g})" if roundoff else ""
        print(f"{'PASS' if not bad else 'FAIL'} {name}: {nv} values{note}" + ("" if not bad else "\n    " + "\n    ".join(bad[:8])))
    print(f"{len(only) if only else len(names)} cases, {tot} values, {nfail} failed, {nroundoff} dg_inter roundoff")
    return int(nfail != 0)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
