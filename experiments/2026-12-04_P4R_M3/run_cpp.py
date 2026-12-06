"""Run openMTF `fuzzy` for every P4-R M3 case: the CLI arguments are derived from the case's stdin (in.txt) for the
original, so both sides run the same menu sequence. Output: cases/<name>/cpp/{out.txt, files}, rc in cpp/rc.
usage: run_cpp.py CASES_DIR CLI [--jobs N] [--only NAME ...]"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def args_from_stdin(steps):
    it = iter(steps)
    assert next(it) == "15"
    a = []
    for t in it:
        if t == "-1":
            p = next(it)
            a += ["--partition", p]
            if p in ("4", "5"):
                assert next(it) == "1"
        elif t == "-2":
            while True:
                s = next(it)
                if s == "0":
                    break
                if s == "11":
                    a += ["--radius-set", next(it)]
                else:
                    a += ["--radius", s]
        elif t == "-3":
            a += ["--becke-iter", next(it)]
        elif t == "-6":
            a += ["--aom-grid", next(it)]
        elif t == "-5":
            a += ["--atoms", next(it)]
        elif t == "-4":
            while (s := next(it)) != "q":
                a += ["--flu-ref", s]
        else:
            task = t
            a += ["--task", task]
            if task in ("1", "8"):
                f = next(it)
                a += ["--func", f]
                if f == "4":
                    a += ["--orbital", next(it)]
                if task == "8":
                    next(it)  # y/n
            elif task == "2":
                if next(it) == "2":
                    a += ["--to-file"]
            elif task == "33":
                mode = next(it)
                a += ["--frag1", next(it)]
                if mode == "2":
                    a += ["--frag2", next(it)]
            elif task == "101":
                a += ["--func", next(it)]
            elif task in ("99", "102", "103", "104"):
                pass
            elif task in ("4", "9"):
                next(it)
            elif task == "44":
                a += ["--frag1", next(it), "--frag2", next(it)]
            elif task in ("5", "6", "10", "11"):
                while (s := next(it)) != "q":
                    a += ["--ring", s]
            elif task == "7":
                a += ["--orbitals", next(it)]
                while (s := next(it)) != "q":
                    a += ["--ring", s]
            elif task == "12":
                a += ["--info", next(it), "--ring", next(it)]
            elif task == "13":
                for s in it:
                    if s == "0":
                        break
                    a += ["--free", os.path.basename(s).split(".")[0] + "=" + s]
                return a
            rest = list(it)
            assert rest == ["0", "q"], rest
            return a
    raise ValueError("no task")


def run(case_dir, cli):
    case_dir = os.path.abspath(case_dir)
    steps = open(os.path.join(case_dir, "in.txt")).read().split("\n")[:-1]
    wfn = os.path.join(EX, open(os.path.join(case_dir, "main.txt")).read().strip())
    out = os.path.join(case_dir, "cpp")
    os.makedirs(out, exist_ok=True)
    args = [cli, "fuzzy", wfn] + args_from_stdin(steps)
    if os.path.exists(os.path.join(case_dir, "settings.txt")):  # the ispecial=2 settings copy
        args += ["--ispecial2"]
    if os.path.lexists(os.path.join(case_dir, "atomwfn")):
        args += ["--atomwfn", os.path.join(case_dir, "atomwfn")]
    if os.path.lexists(os.path.join(case_dir, "atmrad")):
        args += ["--atmrad", os.path.join(case_dir, "atmrad")]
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
