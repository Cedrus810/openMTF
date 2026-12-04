"""Run openMTF `weak` for every P4-R M2 case and compare with the original (same rules as P4R_M1/run_cpp.py)."""
import importlib.util
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m1", os.path.join(HERE, "..", "2026-12-04_P4R_M1", "run_cpp.py"))
m1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m1)
CLI = m1.CLI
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


def main(only=None):
    nfail = tot = 0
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
        nv, bad = 0, []
        for f in sorted(os.listdir(d)):
            if f in ("in.txt", "main.txt", "ref.out", "cpp") or f.endswith(".ini"):
                continue
            g = os.path.join(cd, f)
            if not os.path.exists(g):
                bad.append(f"{f}: missing")
                continue
            k, b = m1.cmp_text(open(os.path.join(d, f)).read(), open(g).read())
            nv += k
            bad += [f"{f}: {x}" for x in b[:5]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 5 else [])
        k, b = m1.cmp_report(open(os.path.join(d, "ref.out"), errors="replace").read(), p.stdout)
        nv += k
        bad += [f"screen: {x}" for x in b]
        tot += nv
        nfail += bool(bad)
        print(f"{'PASS' if not bad else 'FAIL'} {name}: {nv} values" + ("" if not bad else "\n    " + "\n    ".join(bad[:8])))
    print(f"{len(only) if only else len(names)} cases, {tot} values, {nfail} failed")


if __name__ == "__main__":
    main(sys.argv[1:] or None)
