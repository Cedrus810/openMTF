#!/usr/bin/env python3
"""P2：需要额外准备的用户自定义函数对照：38（平面）、49（促分子波函数）、57-59（只能画线/面/格点，这里用线）、-1/-3（格点数据插值）、
1303（官网预编译版没有 2F2，只有 alpha = p 可比）。用法：python3 -I run_special.py OPENMTF"""
import math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
EX = BIN / "examples"
CLI = sys.argv[1]
OUT = Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p2r_userfunc_special"
PTS = [[0.31, 0.22, -0.13], [0.4, -0.7, 1.1], [-1.2, 0.35, 0.8], [0.05, 0.9, -1.4], [1.7, -0.3, 0.6], [-0.6, -1.3, -0.9], [0.9, 1.1, 2.2]]
P5 = "5\n100\n100\npts.txt\n%s\n"
S = lambda i: f"1000\n2\n{i}\n"
# 名字: (文件, 原版输入, 输出文件, openMTF 参数)
CASES = {
    "38": (EX / "H2O.fch", "1000\n4\n1\n1,2,3\n" + S(38) + P5 % "o.txt", ["--user", "38", "--user-par", "plane=PLANE"]),
    "1303_p1": (EX / "H2O.fch", "1000\n1303\nset_p\n1\n1\nspecial\n" + S(1303) + P5 % "o.txt", ["--user", "1303", "--user-par", "alpha=1", "--user-par", "p=1"]),
    "1303_p0": (EX / "H2O.fch", "1000\n1303\nset_p\n0\n0\nspecial\n" + S(1303) + P5 % "o.txt", ["--user", "1303", "--user-par", "alpha=0", "--user-par", "p=0"])}
for m in ("H2CO", "LiF"):
    CASES[f"49_{m}"] = (EX / f"{m}.wfn", "1000\n17\nn\n" + S(49) + P5 % "o.txt", ["--user", "49", "--user-par", f"atomwfn={EX / 'atomwfn'}"])
    for k in (57, 58, 59):
        CASES[f"{k}_{m}"] = (EX / f"{m}.wfn", S(k) + "3\n100\n1\n1,2\n2\n0\n", ["--user", str(k), "--user-par", f"atomwfn={EX / 'atomwfn'}"])
for k in (-1, -3):
    CASES[f"{k}"] = (EX / "H2O.fch", "5\n1\n1\n2\n0\n1000\n19\ndensity.cub\n" + S(k) + P5 % "o.txt", ["--user", str(k), "--user-par", "grid=density.cub"])

def run(item):
    name, (f, text, args) = item
    d = OUT / name
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / "settings.ini").write_text(re.sub(r"(?m)^(\s*nthreads=\s*)\S+", r"\g<1>1", (ROOT / "refdata/settings.ini").read_text()))
    shutil.copy(f, d / ("in" + f.suffix))
    if "atomwfn" in " ".join(args):
        shutil.copytree(EX / "atomwfn", d / "atomwfn")
    (d / "pts.txt").write_text(f"{len(PTS)}\n" + "".join("%.6f %.6f %.6f\n" % tuple(p) for p in PTS))
    (d / "pts1.txt").write_text("".join("%.6f %.6f %.6f\n" % tuple(p) for p in PTS))
    r = subprocess.run(["bash", "-c", f"ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 {BIN}/Multiwfn"], cwd=d, input="in" + f.suffix + "\n" + text + "q\n",
                       env=os.environ | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)}, capture_output=True, text=True, timeout=100, errors="replace")
    (d / "screen.txt").write_text(r.stdout + r.stderr)
    if name == "38":
        n = re.search(r"normal to the plane is:\s*(\S+)\s+(\S+)\s+(\S+)", r.stdout)
        args = [a.replace("PLANE", ",".join(n.groups())) for a in args]
    line = name[:2] in ("57", "58", "59")
    if line:
        r = subprocess.run([CLI, "line", str(f), "--func", "100", "--atoms", "1,2", "--out", "mine.txt", *args], cwd=d, capture_output=True, text=True)
        ref, mine = d / "line.txt", d / "mine.txt"
        if not ref.exists() or r.returncode: return f"{name}: 没有输出 {r.stderr[-200:]}"
        a = [x.split() for x in ref.read_text().splitlines()]; b = [x.split() for x in mine.read_text().splitlines()]
    else:
        r = subprocess.run([CLI, "func", str(f), "--func", "100", "--points-file", "pts1.txt", *args], cwd=d, capture_output=True, text=True)
        if not (d / "o.txt").exists() or r.returncode: return f"{name}: 没有输出 {r.stderr[-200:]}"
        a = [[x[39:].strip()] for x in (d / "o.txt").read_text().splitlines()[1:]]
        b = [[x.split()[-1]] for x in r.stdout.splitlines() if x.strip()][-len(PTS):]
    assert len(a) == len(b), (name, len(a), len(b))
    bad, worst, at = 0, 0, ""
    for x, y in zip(a, b):
        u, v = float(x[-1]), float(y[-1])
        digits = len(re.sub(r"[eE].*|[-+.]", "", x[-1]).lstrip("0")) or 1
        ulp = 10 ** (math.floor(math.log10(abs(u))) - digits + 1) if u else 1e-99
        if not abs(u - v) <= 1.0000001 * ulp:
            bad += 1
            if abs(u - v) / (abs(u) or 1) >= worst: worst, at = abs(u - v) / (abs(u) or 1), f"原版 {x} openMTF {y}"
    return f"{name}: {len(a)} 点，超差 {bad}，最大相对差 {worst:.1e} {at}"

with ThreadPoolExecutor(10) as ex:
    out = "\n".join(ex.map(run, CASES.items()))
(OUT / "report.txt").write_text(out + "\n")
print(out)
