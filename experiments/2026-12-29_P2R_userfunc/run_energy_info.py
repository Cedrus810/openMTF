#!/usr/bin/env python3
"""菜单 2000（energy_info_project）对照：屏幕上的数字和 ITA.cub。原版 0*ln(0) 得 NaN 的情形两边都应是 NaN。
用法：python3 -I run_energy_info.py OPENMTF [--fast]"""
import math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
EX = BIN / "examples"
CLI = sys.argv[1]
OUT = Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p2r_energy_info"
DENS = [1, 2, -2, 3, 4, 5, 6, 7, -7]
CASES = []
for i in range(1, 7):
    for d in DENS:
        CASES.append((f"i{i}_d{d}", EX / "LiF.wfn", i, d, True, "promol", ""))
for i, d in ((2, 2), (1, -2), (3, 5), (5, -2)):
    CASES.append((f"orig_i{i}_d{d}", EX / "LiF.wfn", i, d, False, "promol", ""))
for i, d, sc in ((1, -2, False), (3, 5, True), (6, -2, True), (5, 4, True), (4, 3, True)):
    CASES.append((f"grid_i{i}_d{d}", EX / "H2CO.wfn", i, d, sc, "promol", "4\n20,20,20\n"))
for i in (4, 5, 6):
    CASES.append((f"ref_i{i}", EX / "H2CO.wfn", i, -2, True, "ref", ""))
NUM = re.compile(r"-?\d\.\d{10}E[-+]\d+|NaN")

def run(c):
    name, f, info, dens, scaled, ref, grid = c
    d = OUT / name
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    ini = (ROOT / "refdata/settings.ini").read_text()
    (d / "settings.ini").write_text(re.sub(r"(?m)^(\s*iKEDsel=\s*)\S+", r"\g<1>3", ini))
    shutil.copy(f, d / "in.wfn")
    shutil.copytree(EX / "atomwfn", d / "atomwfn")
    other = EX / "orb_densdiff/H2CO/S1.wfn"
    shutil.copy(other, d / "ref.wfn")
    text = f"in.wfn\n2000\n{info}\n" + (("1\n" if ref == "promol" else "2\nref.wfn\n") if info >= 4 else "")
    text += f"{dens}\n{2 if scaled else 1}\n{2 if grid else 1}\n{grid}0\nq\n"
    r = subprocess.run(["bash", "-c", f"ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 {BIN}/Multiwfn"], cwd=d, input=text, capture_output=True,
                       text=True, errors="replace", timeout=300, env=os.environ | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)})
    (d / "screen.txt").write_text(r.stdout + r.stderr)
    if grid: (d / "ITA.cub").rename(d / "ref_ITA.cub")
    act = f"energy-info={info},{dens}" + (",scaled" if scaled else "")
    if info >= 4: act += f"|promol={EX / 'atomwfn'}" if ref == "promol" else "|ref=ref.wfn"
    if grid: act += "|grid=4:20,20,20"
    m = subprocess.run([CLI, "other", "in.wfn", "--actions", act + "|ked=3", "--nthreads", "4"], cwd=d, capture_output=True, text=True, timeout=300)
    (d / "mine.txt").write_text(m.stdout + m.stderr)
    if m.returncode: return f"{name}: openMTF 报错 {m.stderr[-200:]}"
    pick = lambda t: [x for l in t.splitlines() if re.match(r" (Integral of|Contribution|Result)", l) for x in NUM.findall(l)]
    return name, pick(r.stdout), pick(m.stdout), d, bool(grid)

def diff(a, b):
    bad, worst, k = 0, 0, ""
    for x, y in zip(a, b):
        if x == y or ("NaN" in (x, y) and x == y): continue
        u, v = float(x), float(y)
        if u != u and v != v: continue
        e = abs(u - v) / (abs(u) or 1)
        digits = len(re.sub(r"[eE].*|[-+.]", "", x))
        if not abs(u - v) <= 1.0000001 * 10 ** (math.floor(math.log10(abs(u))) - digits + 1 if u else -99):
            bad += 1
            if not e <= worst: worst, k = e, f"原版 {x} openMTF {y}"
    return bad, worst, k

with ThreadPoolExecutor(5) as ex:
    out, ok = [], 0
    for r in ex.map(run, CASES):
        if isinstance(r, str): out.append(r); continue
        name, a, b, d, grid = r
        if grid:
            cut = lambda p: [x for l in p.read_text().splitlines()[2 + 4 + 4:] for x in l.split()]
            u, v = cut(d / "ref_ITA.cub"), cut(d / "ITA.cub")
            a, b = a + u, b + v
        note = f"{len(a)}/{len(b)} 个数"
        bad, worst, k = diff(a, b)
        if len(a) != len(b) or bad: out.append(f"{name}: {note} 超差 {bad} 最大相对差 {worst:.1e} {k}")
        else: ok += 1; out.append(f"{name}: {note} 一致" + ("（NaN）" if "NaN" in a else ""))
text = f"共 {len(CASES)} 项，一致 {ok} 项\n" + "\n".join(out) + "\n"
(OUT / "report.txt").write_text(text); print(text)
