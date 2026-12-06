"""Run openMTF `surface` for every P4-R M6 case; CLI arguments are derived from the original's stdin (in.txt).
usage: run_cpp.py CASES_DIR CLI [--jobs N] [--only NAME ...]"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
EUNIT = {1, 2, 3, 4, -4}


def args_from_stdin(steps):
    it = iter(steps)
    assert next(it) == "12"
    a = []
    ifelim, mapped = 1, 1
    while True:
        t = next(it)
        if t == "-1":
            break
        if t == "1":
            ty = next(it)
            if ty == "1":
                a += ["--surface", "1:" + next(it)]
                ifelim = 1
            elif ty == "2":
                f = next(it)
                if f in ("4", "44"):
                    a += ["--orbital", next(it)]
                a += ["--surface", f"2:{f}:{next(it)}"]
                ifelim = 0
            elif ty in ("5", "6"):
                a += ["--surface", f"{ty}:{next(it)}"]
                ifelim, mapped = 1, 11
            elif ty == "10":
                p = next(it)
                a += ["--surface", f"10:{p}:{next(it)}"]
                ifelim = 1
        elif t == "2":
            mapped = int(next(it))
            if mapped == 3:
                a += ["--mapped", "3:" + next(it)]
            elif mapped == 5:
                a += ["--mapped", "5:" + next(it)]
            elif mapped == 6:
                mode = next(it)
                a += ["--mapped", "6:" + (next(it) if mode == "1" else "")]
            else:
                a += ["--mapped", str(mapped)]
        elif t == "3":
            a += ["--spacing", next(it)]
        elif t == "4":
            while (s := next(it)) != "0":
                if s == "1":
                    a += ["--vdw-scale", next(it)]
                elif s == "2":
                    if ifelim == 1:
                        a += ["--toggle-elim"]
                        ifelim = 0
                    else:
                        a += ["--toggle-elim", next(it)]
                        ifelim = 1
                elif s == "3":
                    a += ["--nbisec", next(it)]
        elif t in ("0", "6"):
            a += ["--analyze" if t == "0" else "--analyze-nomap"]
            while (s := next(it)) != "-1":
                if s == "1":
                    a += ["--extrema-txt"]
                elif s == "2":
                    a += ["--extrema-pdb"]
                elif s == "3":
                    a += ["--discard-min", next(it)]
                elif s == "4":
                    a += ["--discard-max", next(it)]
                elif s in ("6", "66"):
                    a += ["--vtx-pdb" if s == "6" else "--vtx-pdb-conect"] + ([next(it)] if mapped in (11, 12) else [])
                elif s == "7":
                    a += ["--vtx-txt"]
                elif s == "8":
                    a += ["--vtx-pqr"]
                elif s == "9":
                    fr, rg, n = next(it), next(it), next(it)
                    a += ["--area-range", f"{fr};{rg};{n}" + (f";{next(it)}" if mapped in EUNIT else "")]
                elif s == "10":
                    a += ["--dist", next(it)]
                elif s == "11":
                    a += ["--atom-props"] + (["y"] if next(it) == "y" else [])
                elif s == "12":
                    lst = next(it)
                    a += ["--frag-props", lst + (":y" if next(it) == "y" else "")]
                elif s == "13":
                    a += ["--mapfunc-cube"]
                elif s == "14":
                    ty, idx, crit = next(it), next(it), next(it)
                    a += ["--extreme-area", f"{ty},{idx},{crit}"]
                elif s == "15":
                    a += ["--surf-basins"]
                elif s == "16":
                    a += ["--tri-pdb"]
                elif s in ("18", "19"):
                    ty = next(it)
                    a += ["--discard-ext" if s == "18" else "--merge-ext", f"{ty}:{next(it)}"]
                elif s == "-2":
                    a += ["--surf-cube"]
                elif s == "20":
                    while (f := next(it)) != "-1":
                        if f == "0":
                            files = False
                            while (g := next(it)) != "-1":
                                if g in ("4", "5"):
                                    files = True
                                elif g in ("2",):
                                    next(it)
                                elif g == "3":
                                    next(it)
                                    next(it)
                            a += ["--contacts"] + (["files"] if files else [])
                        elif f in ("1", "2"):
                            lst, el = next(it), next(it)
                            a += ["--contact-in" if f == "1" else "--contact-out", f"{lst}:{el}" if el else lst + ":"]
                        elif f == "3":
                            a += ["--element-contacts"]
                else:
                    raise ValueError(f"unhandled post-processing item {s!r}")
        else:
            raise ValueError(f"unhandled menu item {t!r}")
    return a


def run(case_dir, cli):
    case_dir = os.path.abspath(case_dir)
    steps = open(os.path.join(case_dir, "in.txt")).read().split("\n")[:-1]
    wfn = os.path.join(EX, open(os.path.join(case_dir, "main.txt")).read().strip())
    out = os.path.join(case_dir, "cpp")
    os.makedirs(out, exist_ok=True)
    args = [cli, "surface", wfn] + args_from_stdin(steps)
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
