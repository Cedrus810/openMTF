"""Re-compare the CPprop.txt failures that are not near-zero Hessian components or singular source-function values,
with one common full-precision coordinate set: openMTF's CP coordinates (%.17g) are fed to both the original's
main function 1 (f<func> selects the gradient/Hessian block, as CPprop.txt uses the topology function) and
`openmtf point-report`, and the two point reports are compared with the [point_report] criterion (cmp2.compare_block).
usage: recompute_fullprec.py CASES_DIR CLI OUTDIR"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cmp2  # noqa: E402
import run_cpp  # noqa: E402
from p2_point_report_parity import ref_blocks, tokens  # noqa: E402

B = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
TARGETS = {"C6H5Br_rho": (1, [5]), "acet_elf": (9, [16]), "acet_lapl": (3, [7, 16, 19]), "benz_elf": (9, [31]),
           "benz_lapl": (3, [18, 41, 44]), "benz_rho": (1, [19]), "benz_rho11": (1, [19])}


def main():
    cases, cli, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    total_n = total_f = 0
    for case, (func, cps) in TARGETS.items():
        d = os.path.join(cases, case)
        steps = open(os.path.join(d, "in.txt")).read().split("\n")[:-1]
        wf = os.path.join(run_cpp.EX, open(os.path.join(d, "main.txt")).read().strip())
        args = [cli, "topo", wf] + run_cpp.args_from_stdin(steps) + ["--cps-full"]
        lines = subprocess.run(args, cwd=out, capture_output=True, text=True, check=True).stdout.splitlines()
        full = {int(l.split()[0]): l.split()[1:4] for l in lines if len(l.split()) == 5 and l.split()[0].isdigit()}
        for icp in cps:
            x, y, z = full[icp]
            stdin = f"1\nf{func}\n{x},{y},{z}\n1\nq\nq\n"
            env = dict(os.environ, OMP_NUM_THREADS="1")
            env.pop("DISPLAY", None)
            ref = subprocess.run(["/lib64/ld-linux-x86-64.so.2", f"{B}/Multiwfn", wf, "-nt", "1", "-set",
                                  "/home/ruigengji/openMTF/refdata/settings.ini"], input=stdin, capture_output=True,
                                 text=True, env=env, cwd=out).stdout
            (out / f"{case}_cp{icp}_ref.out").write_text(ref)
            ours = subprocess.run([cli, "point-report", wf, "--xyz", x, y, z, "--func", str(func)], capture_output=True,
                                  text=True, check=True).stdout
            (out / f"{case}_cp{icp}_ours.txt").write_text(ours)
            blk = ref_blocks(ref)[0]
            fails = cmp2.compare_block(blk, ours, cli, wf, [float(x), float(y), float(z)])
            n = len(tokens(blk))
            total_n += n
            total_f += len(fails)
            print(f"{case:12s} CP{icp:3d} f{func}  values {n:4d}  failures {len(fails)}   xyz {x} {y} {z}")
            for f in fails:
                print("    " + f)
    print(f"TOTAL values {total_n} failures {total_f}")


if __name__ == "__main__":
    main()
