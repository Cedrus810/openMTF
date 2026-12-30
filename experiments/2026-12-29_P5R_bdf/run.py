#!/usr/bin/env python3
"""P5：BDF 激发态读入对照（菜单 18）。没有真实 BDF 输出，把 4-nitroaniline 的 Gaussian 激发态改写成 BDF 格式（格式照 BDF 手册）：
  abs     系数取绝对值：原版（由 Per 开方）与 openMTF（读 c_i）应一致；
  signed  系数带符号：openMTF 读 BDF 应等于读 Gaussian；原版读 BDF 丢符号，与自己读 Gaussian 的结果不同。
用法：python3 -I run.py OPENMTF可执行文件 [输出根目录]"""
import os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
N = BIN / "examples/excit/4-nitroaniline"
CLI = sys.argv[1]
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p5_bdf"
IN = OUT / "inputs"
CASES = {  # 名字: (主菜单 18 之后的输入，{x} 是激发文件, openMTF 选项)
    "tdm": (["9", "1", "{x}", "2", "0", "n"], "--state 2 --tdm"),
    "delta_r": (["4", "{x}", "2", "y", "-1"], "--state 2 --delta-r"),
    "lambda": (["14", "{x}", "2", "y", "-1", "n"], "--state 2 --lambda"),
    "states": (["5", "{x}", "2"], "--state-dipoles"),
}
NUM = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+")

def write_inputs():
    IN.mkdir(parents=True, exist_ok=True)
    states = []
    for l in N.with_suffix(".out").read_text().splitlines():
        if m := re.match(r" Excited State\s+(\d+):.*?([\d.]+) eV.*f=([\d.]+)", l):
            states.append((m[2], m[3], []))
        elif states and (m := re.match(r"\s+(\d+)\s*(->|<-)\s*(\d+)\s+(-?[\d.]+)\s*$", l)):
            states[-1][2].append((m[1], m[2], m[3], float(m[4]) * 2 ** 0.5))
    for kind, f in (("abs", abs), ("signed", float)):
        t = "          BDF   \n" + "   ---- Start TD-DFT Calculations for isf = 0 ----\n"
        for k, (e, osc, pairs) in enumerate(states, 1):
            t += f" No. {k:5d}    w={float(e):12.4f} eV     -492.0000000000 a.u.  f=    {osc}   D<Pab>= 0.0000   Ova= 0.5000\n"
            for a, d, b, c in pairs:
                t += f"      CV(0):    A({a:>4} ){d}   A({b:>4} )  c_i: {f(c):19.15f}  Per: {c * c * 100:.15f}%  IPA:     5.000 eV  Oai: 0.5000\n"
            t += "\n"
        (IN / f"{kind}.out").write_text(t)

def compare(a, b):
    a, b = NUM.findall(a), NUM.findall(b)
    if not a or len(a) != len(b):
        return f"个数不同（{len(a)} / {len(b)}）", False
    zero = lambda x: "E" in x and abs(float(x)) < 1e-10
    d = [float(abs(Decimal(x) - Decimal(y)) / Decimal(1).scaleb(Decimal(x).as_tuple().exponent)) for x, y in zip(a, b) if x != y and not (zero(x) and zero(y))]
    return f"{len(a)} 个值，最大差 {max(d, default=0):.2f} 个末位单位", all(x <= 1 for x in d)

def run(job):
    who, kind, name = job
    keys, opt = CASES[name]
    x = str(N.with_suffix(".out") if kind == "gaussian" else IN / f"{kind}.out")
    d = OUT / who / kind / name
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    if who == "ours":
        p = subprocess.run([CLI, "excitation", x, "--wfn", str(N.with_suffix(".fch")), *opt.split()], cwd=d, capture_output=True, text=True, timeout=50)
        (d / "screen.out").write_text(p.stdout + p.stderr)
        return
    shutil.copy(ROOT / "refdata/settings.ini", d / "settings.ini")
    stdin = "\n".join([str(N.with_suffix(".fch")), "18", *(k.format(x=x) for k in keys), "0", "0", "q"]) + "\n"
    env = {k: v for k, v in os.environ.items() if k != "DISPLAY"} | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)}
    with open(d / "screen.out", "w") as f:
        subprocess.run(["bash", "-c", 'ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 "$0"', str(BIN / "Multiwfn")],
                       input=stdin, text=True, cwd=d, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=50)

def outputs(who, kind, name):
    d = OUT / who / kind / name
    r = {f.name: f.read_text() for f in sorted(d.iterdir()) if f.name not in ("screen.out", "settings.ini")}
    if who == "ours" and "delta_r.txt" in r:  # openMTF 多一行标题，轨道对之间多一个 "->"
        r["delta_r.txt"] = r["delta_r.txt"].split("\n", 1)[1].replace("->", "")
    r["屏幕"] = "\n".join(re.findall(r"^ State: .*$|Delta_r = .*$|lambda = .*$", (d / "screen.out").read_text(errors="replace"), re.M))
    return r

write_inputs()
with ThreadPoolExecutor(8) as ex:
    list(ex.map(run, [(w, k, n) for w in ("ref", "ours") for k in ("abs", "signed", "gaussian") for n in CASES]))
total = bad = 0
for title, a, b, expect in (("原版读 BDF(abs) / openMTF 读 BDF(abs)", ("ref", "abs"), ("ours", "abs"), True),
                            ("openMTF 读 Gaussian / 读 BDF(signed)", ("ours", "gaussian"), ("ours", "signed"), True),
                            ("原版读 Gaussian / 读 BDF(signed)，原版 bug", ("ref", "gaussian"), ("ref", "signed"), False)):
    print("==", title)
    for n in CASES:
        x, y = outputs(*a, n), outputs(*b, n)
        for f in x:
            if f == "屏幕" and not x[f]:   # 原版这一项不往屏幕上打印
                continue
            text, ok = compare(x[f], y.get(f, ""))
            total += expect
            bad += expect and not ok
            print("  ", "通过  " if ok else "不同  ", n, f, text)
print(f"计入判定 {total} 项，不通过 {bad}")
for w in ("ref", "ours"):
    for k in ("gaussian", "signed"):
        print(w, k, re.findall(r"Delta_r = .*$", (OUT / w / k / "delta_r/screen.out").read_text(errors="replace"), re.M))
        t = (OUT / w / k / "states/transdipmom.txt")
        print("   ", *[l for l in t.read_text().splitlines() if re.match(r"\s+0\s+[123]\s", l)], sep="\n    ") if t.exists() else print("无 transdipmom")
