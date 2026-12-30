#!/usr/bin/env python3
"""各功能里选“用户自定义函数”（100）的对照：点报告（含函数 11 的导数）、全空间积分、拓扑、定量表面（映射函数 -1）、盆、模糊空间。
比屏幕上的浮点数。用法：python3 -I run_modules.py OPENMTF"""
import math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
EX = BIN / "examples"
CLI = sys.argv[1]
OUT = Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p2r_userfunc_modules"
P = "0.31,0.22,-0.43"
DER = r"(?s)Components of gradient.*?Determinant of Hessian:.*?\n"
CASES = {}
for i in (49, 50, 51, 52, 99, 10, 20, 1000):
    pre = "1000\n17\nn\n" if i == 49 else ""
    a = ["--user-par", f"atomwfn={EX / 'atomwfn'}"] if i == 49 else []
    CASES[f"point_{i}"] = ("H2CO.wfn", i, pre + f"1\nf100\n{P}\n1\nq\n", ["point-report", "--xyz", *P.split(","), "--func", "100", "--user", str(i), *a], DER)
CASES["point_f11"] = ("H2CO.wfn", 0, f"1\nf11\n{P}\n1\nq\n", ["point-report", "--xyz", *P.split(","), "--func", "11"], DER)
for i in (11, 56, 100, 1000, 1200):
    CASES[f"integrate_{i}"] = ("H2CO.wfn", i, "100\n4\n100\n0\n", ["integrate", "--func", "100", "--user", str(i), "--user-par", "ked=3"], r"Final result:.*")
for i in (50, 51, 10):
    CASES[f"topo_{i}"] = ("H2CO.wfn", i, "2\n-11\n100\n2\n3\n-4\n-1\n0\n0\n-10\n", ["topo", "--user", str(i), "--func", "100", "--search", "2", "--search", "3", "--cp-summary", "b"],
                          r"(?m)^ {5}\d +-?\d+\.\d{8} +-?\d+\.\d{8} +-?\d+\.\d{8}   \(3.*$")
CASES["surface_10"] = ("H2O.fch", 10, "12\n2\n-1\n0\n", ["surface", "--user", "10", "--mapped", "-1", "--analyze"],
                       r"(?m)^\*? +\d+ +-?\d+\.\d+.*$|(?:Minimal|Overall|Positive|Negative|Overall average|Volume|Isosurface).*$")
CASES["basin_100"] = ("H2O.fch", 100, "17\n1\n100\n1\n2\n1\n", ["basin", "--grid-mode", "1", "--user", "100", "--gen", "100", "--integrate", "1"],
                      r"(?m)^ +\d+ +-?\d+\.\d+ +-?\d+\.\d+ +-?\d+\.\d+ +-?\d+\.\d+.*$|(?m:^ +\d+ +-?\d+\.\d{6,}.*$)|Sum of above.*")
CASES["fuzzy_100"] = ("H2O.fch", 100, "15\n1\n100\n", ["fuzzy", "--task", "1", "--func", "100", "--user", "100"], r"(?m)^ +\d+\(.*$|Summing up.*$")
NUM = re.compile(r"-?\d*\.\d+(?:[ED][-+]?\d+)?")

def run(item):
    name, (f, uf, text, args, pat) = item
    d = OUT / name
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    ini = (ROOT / "refdata/settings.ini").read_text()
    for k, v in {"iuserfunc": uf, "iKEDsel": 3, "nthreads": 1}.items(): ini = re.sub(rf"(?m)^(\s*{k}=\s*)\S+", rf"\g<1>{v}", ini)
    (d / "settings.ini").write_text(ini)
    shutil.copy(EX / f, d / f)
    shutil.copytree(EX / "atomwfn", d / "atomwfn")
    r = subprocess.run(["bash", "-c", f"ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 {BIN}/Multiwfn"], cwd=d, input=f"{f}\n{text}" + "q\n" * 3, capture_output=True,
                       text=True, errors="replace", timeout=100, env=os.environ | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)})
    (d / "screen.txt").write_text(r.stdout + r.stderr)
    m = subprocess.run([CLI, args[0], str(EX / f), *args[1:]] + ([] if args[0] == "point-report" else ["--nthreads", "4"]), cwd=d, capture_output=True, text=True, timeout=100)
    (d / "mine.txt").write_text(m.stdout + m.stderr)
    pick = lambda t: [x for s in re.finditer(pat, t) for x in NUM.findall(s[0])]
    a, b = pick(r.stdout), pick(m.stdout)
    if name[:4] == "topo": a = a[:len(b)]  # 原版 -4 之后把同一张表又打印一遍
    if name[:5] == "point": a, b = [x.strip("-") for x in a], [x.strip("-") for x in b]  # 特征向量的正负号任取
    bad, worst, at = 0, 0, ""
    for x, y in zip(a, b):
        u, v = (float(t.replace("D", "E")) for t in (x, y))
        dec = len(x.split(".")[1].split("E")[0]); exp = int(x.split("E")[1]) if "E" in x else 0
        if abs(u - v) > 1.0000001 * 10 ** (exp - dec):
            bad += 1
            if abs(u - v) / (abs(u) or 1) > worst: worst, at = abs(u - v) / (abs(u) or 1), f"原版 {x} openMTF {y}"
    state = "一致" if a and len(a) == len(b) and not bad else "差异"
    return f"{state} {name}: {len(a)}/{len(b)} 个数，超差 {bad}，最大相对差 {worst:.1e} {at} {m.stderr[-150:] if m.returncode else ''}"

with ThreadPoolExecutor(6) as ex:
    out = "\n".join(ex.map(run, CASES.items()))
(OUT / "report.txt").write_text(out + "\n"); print(out)
