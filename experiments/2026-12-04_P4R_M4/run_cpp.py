"""Run openMTF `topo` for every P4-R M4 case; CLI arguments are derived from the original's stdin (in.txt).
usage: run_cpp.py CASES_DIR CLI [--jobs N] [--only NAME ...]"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def args_from_stdin(steps):
    it = iter(steps)
    assert next(it) == "2"
    a = []
    for t in it:
        if t == "":
            continue
        if t == "-10":
            break
        if t == "-11":
            f = next(it)
            if f == "4":
                a += ["--orbital", next(it)]
            if f == "24":
                a += ["--iri-type", next(it)]
            a += ["--func", f]
        elif t == "-1":
            keys = {"1": "maxcyc", "2": "stepscale", "3": "gradconv", "4": "dispconv", "5": "minicpdis",
                    "6": "vdwsumcrit", "8": "singularcrit", "11": "trustrad", "12": "method"}
            while (s := next(it)) != "0":
                if s == "-1":
                    a += ["--restore-defaults"]
                elif s == "9":
                    a += ["--set", "range=" + next(it)]
                elif s == "10":
                    m = next(it)
                    if m == "1":
                        a += ["--search-atoms", next(it)]
                    elif m == "2":
                        a += ["--search-frags", next(it), next(it)]
                else:
                    a += ["--set", f"{keys[s]}={next(it)}"]
        elif t in ("2", "3", "4", "5"):
            a += ["--search", t]
        elif t == "1":
            while (s := next(it)) != "0":
                if s == "1":
                    v = next(it)
                    a += ["--start", v.replace(" ", ",")]
                elif s == "2":
                    a += ["--start-atoms", next(it)]
                elif s == "4":
                    a += ["--start-file", next(it)]
        elif t in ("8", "9"):
            a += ["--paths", t]
        elif t == "0":
            a += ["--summary"]
        elif t == "-4":
            while (s := next(it)) != "0":
                if s in ("1", "-1"):
                    a += ["--cp-summary", "b" if s == "1" else "a"]
                elif s == "4":
                    a += ["--cps-txt"]
                elif s == "5":
                    a += ["--load-cps", next(it)]
                elif s == "3":
                    xyz = next(it)
                    a += ["--add-cp", xyz + "," + next(it)]
                elif s == "2":
                    while (m := next(it)) != "0":
                        if m == "1":
                            a += ["--delete-cps", "1:" + next(it)]
                        elif m == "2":
                            a += ["--delete-cps", "2:" + next(it)]
                        elif m == "7":
                            fac = next(it)
                            a += ["--delete-cps", f"7:{fac}:{next(it)}"]
                        else:
                            a += ["--delete-cps", m]
        elif t == "7":
            a += ["--cpprop", next(it)]
        elif t == "-5":
            while (s := next(it)) != "0":
                if s == "1":
                    a += ["--paths-summary"]
                elif s == "2":
                    a += ["--path-detail", next(it)]
                elif s == "3":
                    a += ["--delete-paths", next(it)]
                elif s == "4":
                    a += ["--paths-txt"]
                elif s == "5":
                    a += ["--load-paths", next(it)]
                elif s == "8":
                    a += ["--retain", next(it), next(it), next(it)]
                elif s == "9":
                    a += ["--bpcp"]
        elif t == "10":
            while (s := next(it)) != "q":
                if s.startswith("o"):
                    a += ["--surpath", s[1:].strip()]
                else:
                    a += ["--surfaces", s]
        elif t == "20":
            while (s := next(it)) != "q":
                a += ["--shannon", s]
        elif t == "21":
            p = next(it)
            if "," in p or " " in p.strip():
                if next(it) == "2":
                    p += ",A"
            d = next(it)
            v = next(it)
            a += ["--curvature", p, ("dir:" if d == "1" else "plane:") + v]
        elif t == "-9":
            while (s := next(it)) != "q":
                a += ["--measure", s]
        else:
            raise ValueError(f"unhandled menu item {t}")
    return a


def run(case_dir, cli):
    case_dir = os.path.abspath(case_dir)
    steps = open(os.path.join(case_dir, "in.txt")).read().split("\n")[:-1]
    wfn = os.path.join(EX, open(os.path.join(case_dir, "main.txt")).read().strip())
    out = os.path.join(case_dir, "cpp")
    os.makedirs(out, exist_ok=True)
    args = [cli, "topo", wfn] + args_from_stdin(steps)
    with open(os.path.join(out, "out.txt"), "w") as fo, open(os.path.join(out, "err.txt"), "w") as fe:
        rc = subprocess.call(args, cwd=out, stdout=fo, stderr=fe, env=dict(os.environ, OMP_NUM_THREADS="1"))
    open(os.path.join(out, "rc"), "w").write(f"{rc}\n{' '.join(args)}\n")
    return os.path.basename(case_dir), rc


def main():
    cases, cli = sys.argv[1], sys.argv[2]
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 8
    only = sys.argv[sys.argv.index("--only") + 1:] if "--only" in sys.argv else None
    names = sorted(n for n in os.listdir(cases) if only is None or n in only)
    with ThreadPoolExecutor(jobs) as ex:
        for name, rc in ex.map(lambda n: run(os.path.join(cases, n), cli), names):
            if rc:
                print(f"{name} rc={rc}")
    print(len(names), "cases run")


if __name__ == "__main__":
    main()
