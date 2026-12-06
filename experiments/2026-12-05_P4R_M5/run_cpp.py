"""Run openMTF `basin` for every P4-R M5 case; CLI arguments are derived from the original's stdin (in.txt).
usage: run_cpp.py CASES_DIR CLI [--jobs N] [--only NAME ...]"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def args_from_stdin(steps, cube_input=False, pbc=False, lowval=False):
    """pbc: periodic system (P6-R M5): the IMPORTANT NOTE + ENTER of integration / multipoles is not printed.
    lowval: the original asks how to treat low-value attractors after each generation (answer read from stdin)"""
    it = iter(steps)
    first = next(it)
    if first == "7":  # population -> 14 (AIM charges)
        assert next(it) == "14"
        a = ["--aim-charges", next(it)]
        if next(it) == "y":
            a.append("--chg")
        return a
    if first == "9":  # bond order -> 12 (AIM DI)
        assert next(it) == "12"
        return ["--aim-di", next(it)]
    assert first == "17"
    a = []
    func, has_grid, exported = 0, cube_input, False
    pending = None

    def nxt():
        nonlocal pending
        if pending is not None:
            t, pending = pending, None
            return t
        return next(it)

    while True:
        t = nxt()
        if t == "-10":
            break
        if t == "-1":
            while (s := nxt()) != "0":
                if s == "1":
                    a += ["--method", nxt()]
                elif s == "2":
                    a += ["--minima"]
        elif t == "-6":
            while (s := nxt()) != "0":
                if s == "1":
                    a += ["--clus-value", nxt()]
                elif s == "2":
                    a += ["--clus-dist", nxt()]
                elif s == "3":
                    a += ["--cluster", nxt()]
        elif t == "1":
            if exported and nxt() == "y":
                a += ["--load"]
                func, has_grid = 1, True
                continue
            src = nxt() if has_grid else "1"
            if src == "2":
                a += ["--regen"]
                continue
            f = nxt()
            if f in ("4", "44"):
                a += ["--orbital", nxt()]
            while True:
                s = nxt()
                if s == "-10":
                    e = nxt()
                    a += ["--grid-ext", f"{e}:{nxt()}"]
                    continue
                a += ["--grid-mode", s]
                if s == "5":
                    a += ["--spacing", nxt()]
                elif s == "6":
                    a += ["--counts", nxt()]
                elif s == "7":
                    a += ["--origin", nxt(), "--step", nxt(), "--counts", nxt()]
                elif s == "8":
                    a += ["--center", nxt(), "--spacing", nxt(), "--lengths", nxt()]
                elif s == "11":  # setgrid_for_PBC: origin, lengths, spacing (ENTER = defaults)
                    o_, l_, sp_ = nxt(), nxt(), nxt()
                    a += (["--origin", o_] if o_ else []) + (["--lengths", l_] if l_ else []) + (["--spacing", sp_] if sp_ else [])
                break
            a += ["--gen", f]
            if lowval:
                a += ["--lowval", nxt()]
            func, has_grid = int(f), True
        elif t == "2":
            if func == 1 and not pbc:
                nxt()  # ENTER
            f = nxt()
            if f == "-1":
                a += ["--integrate", "-1:" + nxt()]
            elif f != "-2":
                if f in ("4", "44"):
                    a += ["--orbital", nxt()]
                a += ["--integrate", f]
        elif t == "3":
            if func == 1 and not pbc:
                nxt()
            ks = []
            while (k := nxt()) != "0":
                ks.append(k)
            if ks:
                a += ["--multipoles", ",".join(ks)]
        elif t == "4":
            kind = nxt() if func == 1 else "1"
            a += ["--lidi", kind + (":y" if nxt() == "y" else "")]
        elif t in ("5", "6"):
            kind = nxt() if func == 1 else "1"
            a += ["--bom" if t == "5" else "--aom", kind]
        elif t == "7":
            ty = nxt()
            if ty != "0":
                f = nxt()
                if f in ("4", "44"):
                    a += ["--orbital", nxt()]
                a += ["--mixed", f"{ty}:{f}"]
        elif t == "8":
            a += ["--mixed-multipoles"] + (["y"] if nxt() == "y" else [])
        elif t == "9":
            q = []
            s = nxt()
            if s == "":
                a += ["--extbasin", "none"]
                continue
            while s != "0":
                q.append(f"{s}:{nxt()}")
                s = nxt()
            a += ["--extbasin", ",".join(q)]
        elif t == "10":
            elf, rho = "0.5", "0.001"
            while (s := nxt()) != "-1":
                if s == "1":
                    elf = nxt()
                elif s == "2":
                    rho = nxt()
                elif s == "0":
                    a += ["--help-helv", f"{nxt()}:{elf}:{rho}"]
        elif t == "11":
            q = []
            while (s := nxt()) != "0":
                q.append("-9:" + nxt() if s == "-9" else s)
            a += ["--orbcomp", ";".join(q)]
        elif t == "12":
            a += ["--elf-labels"]
        elif t == "-3":
            s = nxt()
            if s in ("y", "n"):
                a += ["--info" if s == "y" else "--info-nosort"]
            else:
                a += ["--info-nosort"]
                pending = s
        elif t == "-2":
            while (s := nxt()) != "q":
                a += ["--measure", s]
        elif t == "-4":
            k = nxt()
            if k != "0":
                a += ["--attfile", k]
        elif t == "-5":
            s = nxt()
            if s == "a":
                a += ["--cubes", "a"]
            elif s == "b":
                mono = nxt()
                a += ["--cubes", f"b:{mono}:{nxt()}"]
            elif s == "c":
                lst = nxt()
                a += ["--cubes", f"c:{lst}:{nxt()}"]
            else:
                a += ["--cubes", f"{s}:{nxt()}"]
        elif t == "-45":
            a += ["--export"]
            exported = True
        elif t == "":
            continue
        else:
            raise ValueError(f"unhandled menu item {t!r}")
    return a


def run(case_dir, cli):
    case_dir = os.path.abspath(case_dir)
    steps = open(os.path.join(case_dir, "in.txt")).read().split("\n")[:-1]
    wfn = os.path.join(EX, open(os.path.join(case_dir, "main.txt")).read().strip())  # absolute paths stay
    out = os.path.join(case_dir, "cpp")
    os.makedirs(out, exist_ok=True)
    args = [cli, "basin", wfn] + args_from_stdin(steps, wfn.endswith(".cub"), os.path.exists(os.path.join(case_dir, "pbc.txt")),
                                                     os.path.exists(os.path.join(case_dir, "lowval.txt")))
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
