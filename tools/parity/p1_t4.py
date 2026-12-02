#!/usr/bin/env python3
"""P1 T4 (REPORT ONLY, user decision 2026-12-02 "T4 改为只报告，积分另设硬检查"): orthonormality C S C^T = I
(S from libcint) for every example file with a basis-function layer. It reports input-file quality; correctness of
the integrals is checked by tests/test_integrals.cpp (libcint vs an independent Obara-Saika implementation).
Criterion and its derivation: `openmtf orthonorm` (apps/openmtf/main.cpp, cmd_orthonorm).

Usage: python3 -I tools/parity/p1_t4.py --cli BUILD/apps/openmtf/openmtf --refroot R --out OUTDIR
"""
import argparse, datetime as dt, json, os, subprocess, sys, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args()
    R = Path(a.refroot)
    cases = sorted({p for p in (R / "refdata" / "cases" / "inv").glob("*.toml")})
    files = []
    for c in cases:
        wf = tomllib.loads(c.read_text())["wavefunction"]
        if wf.lower().endswith((".fch", ".fchk", ".molden", ".molden.input", ".mwfn")):
            files.append((c.stem, str(R / wf)))
    T0 = time.time()
    print(f"[{ts()}] START T4 on {len(files)} files", flush=True)

    def one(item):
        name, wf = item
        # one thread per process: the pool already runs --jobs processes (Eigen would otherwise use all cores)
        env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        p = subprocess.run([a.cli, "orthonorm", wf, "--json"], capture_output=True, text=True, env=env)
        if p.returncode != 0:
            return name, None, p.stderr.strip()[-300:]
        return name, json.loads(p.stdout), ""

    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(one, files))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    L = [f"# P1 T4：轨道正交归一（{ts()}，tools/parity/p1_t4.py）", "",
         "**只报告，不当门**（用户 2026-12-02 选择\"T4 改为只报告，积分另设硬检查\"）。积分的正确性由 tests/test_integrals.cpp 检查（libcint 对独立 Obara–Saika 实现）。", "",
         "判据：每对同自旋轨道 |CSCᵀ − I|_ij ≤ B_ij，B 由文件中系数的打印位数一阶传播得到（见 apps/openmtf/main.cpp cmd_orthonorm）。",
         "比值 = max |CSCᵀ − I| / B，≤ 1 为通过。", "",
         "| 文件 | 基函数 | 轨道（文件中有） | max\\|CSCᵀ−I\\| | 比值 | 占据轨道比值 | diag(S) 范围 | 结果 |",
         "|---|---|---|---|---|---|---|---|"]
    npass = nfail = nerr = 0
    worst = (0, "")
    for name, r, err in res:
        if r is None:
            nerr += 1
            L.append(f"| {name} | | | | | | | 错误：{err} |")
            continue
        ok = r["pass"]
        npass += ok
        nfail += not ok
        if r["max_ratio_present"] > worst[0]:
            worst = (r["max_ratio_present"], name)
        L.append(f"| {name} | {r['nbasis']} | {r['n_present']} | {r['max_dev_present']:.2e} | {r['max_ratio_present']:.3f} | "
                 f"{r['max_ratio_occupied']:.3f} | {r['diagS_min']:.10f}–{r['diagS_max']:.10f} | {'在上界内' if ok else '超出上界'} |")
    L[3:3] = [f"结果：在上界内 {npass}，超出上界 {nfail}，读入错误 {nerr}；最大比值 {worst[0]:.3f}（{worst[1]}）。", ""]
    (out / "t4_summary.md").write_text("\n".join(L) + "\n")
    print(f"[{ts()}] END   pass={npass} fail={nfail} errors={nerr} worst_ratio={worst[0]:.3f} ({worst[1]})  total {time.time() - T0:.1f}s")
    return 0  # report only


if __name__ == "__main__":
    sys.exit(main())
