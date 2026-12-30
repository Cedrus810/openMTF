#!/usr/bin/env python3
"""P2：用户自定义函数（iuserfunc）逐点对照。原版：1000 -> 2 选函数，5 -> 100 -> 100 读点列；openMTF：func --func 100 --user N。
判据：差 <= 原版输出（E20.10）末位 1 个单位；含有限差分的函数另给出相对差，由人看。
用法：python3 -I run.py OPENMTF [--out 目录] [--only 体系,...] [--jobs 12]"""
import argparse, json, math, os, random, re, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
EX = BIN / "examples"
SCRATCH = Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch"))
P = argparse.ArgumentParser()
P.add_argument("cli"); P.add_argument("--out", default=str(SCRATCH / "p2r_userfunc"))
P.add_argument("--only", default=""); P.add_argument("--jobs", type=int, default=12); P.add_argument("--reuse", action="store_true")
A = P.parse_args()
OUT = Path(A.out)
# 体系：文件，是否开壳层，是否有基函数和虚轨道
MOLS = {"h2o": (EX / "H2O.fch", 0, 1), "co": (EX / "CO.fch", 0, 1), "ch3": (EX / "EI_BPI/CH3.fch", 1, 1), "o2": (EX / "O2.fch", 1, 1),
        "rohf": (ROOT / "tests/data/rohf_o2.mwfn", 1, 1), "ccsd": (EX / "H2_CCSD.wfn", 2, 0), "uno": (EX / "COBH3_CCSD.wfn", 2, 0),
        "edf": (EX / "Cl_lanl2.wfx", 1, 0), "hcn": (EX / "HCN.wfn", 0, 0),
        "graphene": (SCRATCH / "experiments/2026-12-07_P6R_M5/inputs/graphene.mwfn", 0, 1)}
ESP = {8, 12, 14, 34, 33, 39, 60, 61, 62, 63, 64, 65, 66, 67, 68, 101, 102, 103, 110, 111, 112, 113, 911, 912, 10012}  # 原版不支持周期体系
PLAIN = [-2, *range(1, 24), 25, 26, 30, 31, 32, 35, 36, 37, *range(40, 48), *range(50, 57), 68,
         *range(70, 87), *range(87, 91), 92, 93, 94, 99, 100, 101, 102, 103, 115, 116, 117, 118, *range(802, 808),
         *range(812, 818), 819, 820, 821, 900, 901, 902, 1000, 69, -69, 110, 10001, 10009, 10012]
CLOSED = [24, 27, -27, 28, 29, 95, 96, 97, 98]
FD = {45, 47, 61, 62, 64, 65, 66, 67, 80, 103, 112, 113, 1210, 34, 111, 1100, 1101, 1102, 60, 63}
XC = [0, 1, 2, 3, 30, 31, 32, 33, 34, 70, 71, 80, 81, 82, 83, 84, 85]

def jobs(mol):
    f, spin, basis = MOLS[mol]
    j = {"plain": ({}, [], PLAIN + (CLOSED if spin == 0 and basis else []) + ([33, 34, 60, 111, 1100] if spin == 0 else []) +
                   ([1101, 1102] if spin == 1 else []) + [-11, 11, 39]),
         "espfd": ({}, [], ([63, 61, 62, 112, 113] if spin == 0 else []) + [64, 65, 66, 67])}  # 单独的会话：LIBRETA 没初始化过
    if mol == "graphene":
        return {"plain": ({}, [], [i for i in j["plain"][2] if i not in ESP and i not in (15, 16)] + [15, 16]),
                "ked": ({"iKEDsel": "5"}, ["ked=5"], [1200, 114, 1210])}
    if mol in ("h2o", "ch3", "uno"):
        j["steric"] = ({"steric_addminimal": "0.001", "steric_potcutrho": "0.01", "steric_potcons": "0.3", "uservar": "0.02"},
                       ["steric-add=0.001", "steric-cutrho=0.01", "steric-const=0.3", "uservar=0.02"], [7, 41, 42, 43, 44, 45, 46, 47])
        j["steric2"] = ({"steric_potcutrho": "-4.6", "steric_potcons": "0.1"}, ["steric-cutrho=-4.6", "steric-const=0.1"], [44, 45, 46, 47])
    if mol in ("h2o", "ch3"):
        for k in range(1, 25):
            j[f"ked{k}"] = ({"iKEDsel": str(k)}, [f"ked={k}"], [1200, 114, 1201, 1202, 1203, 1204] + ([1210] if spin == 0 and k in (3, 5, 7) else []))
        j["kedlap"] = ({"iKEDsel": "5", "uservar": "6"}, ["ked=5", "uservar=6"], [1200, 1201])
        for x in XC:
            j[f"xc{x}"] = ({"iDFTxcsel": str(x)}, [f"xc={x}"], [1000, 69] + ([1100] if spin == 0 else [1101, 1102]))
        for a in (1, 2):
            j[f"weight{a}"] = ({"uservar": str(a)}, [f"uservar={a}"], [910, 911, 912, 913, 914])
        for pc in (1, 2):
            pass
    if mol == "h2o":
        j["probe"] = ({"ivdwprobe": "8"}, ["probe=8"], [92, 93, 94])
        j["special"] = ({"iKEDsel": "3", "ispecial": "1"}, ["ked=3", "special=1"], [60, 61, 62, 63, 64, 65, 111])
    if mol in ("h2o", "hcn", "o2"):
        j["hf"] = ({}, [], [999])
    if mol in ("h2o", "ch3"):
        j["skip"] = ({}, ["skipnuc=1"], [39], "1000\n3\n1\n")
        j["frag"] = ({}, ["frag1=1", "frag2=2-3"], [91], "1000\n16\n2\n1\n2-3\n")
    return j

def atoms(mol):
    r = json.loads(subprocess.run([A.cli, "info", str(MOLS[mol][0]), "--json"], capture_output=True, text=True, check=True).stdout)
    r = r.get("result", r)
    return [a.get("xyz_bohr") or a["xyz"] for a in r["atoms"]]

def points(mol):
    rng = random.Random(20261229)
    at = atoms(mol)
    pts = [[x + d for x, d in zip(a, (0.31, 0.22, -0.13))] for a in at[:4]]
    pts += [[(x + y) / 2 + d for x, y, d in zip(at[0], a, (0.05, -0.08, 0.11))] for a in at[1:4]]
    lo, hi = [min(a[k] for a in at) - 2.5 for k in range(3)], [max(a[k] for a in at) + 2.5 for k in range(3)]
    pts += [[rng.uniform(lo[k], hi[k]) for k in range(3)] for _ in range(16 - len(pts))]
    return [[round(x, 6) for x in p] for p in pts]

def prepare(mol, name, job, pts):
    d = OUT / mol / name
    if A.reuse and d.exists():
        return d
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    ini = (ROOT / "refdata/settings.ini").read_text()
    for k, v in ({"nthreads": "1"} | job[0]).items():  # 单线程：36、46、47 会改全局变量，多线程时互相影响
        ini, n = re.subn(rf"(?m)^(\s*{k}=\s*)\S+", rf"\g<1>{v}", ini)
        assert n == 1, k
    (d / "settings.ini").write_text(ini)
    shutil.copy(MOLS[mol][0], d / ("in" + MOLS[mol][0].suffix))
    (d / "pts.txt").write_text(f"{len(pts)}\n" + "".join("%.6f %.6f %.6f\n" % tuple(p) for p in pts))
    pre = job[3] if len(job) > 3 else ""
    text = "in" + MOLS[mol][0].suffix + "\n" + pre + "".join(f"1000\n2\n{i}\n5\n100\n100\npts.txt\nu{i}.txt\n" for i in job[2]) + "q\n"
    (d / "stdin.txt").write_text(text)
    env = os.environ | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)}
    with open(d / "screen.txt", "w") as o:
        subprocess.run(["bash", "-c", f"ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 {BIN}/Multiwfn"], cwd=d, env=env,
                       stdin=open(d / "stdin.txt"), stdout=o, stderr=subprocess.STDOUT, timeout=600)
    return d

def number(t):
    try:
        return float(t)
    except ValueError:
        m = re.fullmatch(r"([-+]?[\d.]+)([-+]\d+)", t)
        return float(m[1] + "e" + m[2]) if m else math.nan

def compare(mol, name, job, d, i):
    ref = d / f"u{i}.txt"
    tag = f"{mol}/{name}/{i}"
    if not ref.exists():
        return tag, "原版没有输出", 0, 0, ""
    rows = [l for l in ref.read_text().splitlines()[1:] if l.strip()]
    toks = [l[39:].strip() for l in rows]
    cmd = [A.cli, "func", str(MOLS[mol][0]), "--func", "100", "--user", str(i), "--points-file", str(d / "pts1.txt"), "--json"]
    for p in job[1]:
        cmd += ["--user-par", p]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        return tag, "openMTF 报错：" + r.stderr.strip()[-150:], 0, 0, ""
    v = json.loads(r.stdout)["result"]["values"]
    v = [math.nan if x is None else x if isinstance(x, (int, float)) else float(x) for x in v]
    bad, worst, at = 0, 0.0, ""
    for k, (t, x) in enumerate(zip(toks, v)):
        y = number(t)
        if math.isnan(y) or math.isinf(y):
            if not (math.isnan(x) or math.isinf(x)):
                bad += 1; worst = math.inf; at = f"点{k + 1} 原版 {t} openMTF {x:.10e}"
            continue
        ulp = 10 ** (math.floor(math.log10(abs(y))) - 9) if y else 1e-99
        e = abs(x - y)
        if not e <= 1.0000001 * ulp + 1e-99:
            bad += 1
            rel = e / abs(y) if y else math.inf
            if math.isnan(rel) or rel > worst:
                worst = rel; at = f"点{k + 1} 原版 {t} openMTF {x:.10e}"
    return tag, "", bad, worst, at

def main():
    mols = A.only.split(",") if A.only else list(MOLS)
    todo = []
    for m in mols:
        pts = points(m)
        todo += [(m, n, j, pts) for n, j in jobs(m).items()]
    with ThreadPoolExecutor(A.jobs) as ex:
        dirs = list(ex.map(lambda t: prepare(*t), todo))
        for (m, n, j, pts), d in zip(todo, dirs):
            (d / "pts1.txt").write_text("".join("%.6f %.6f %.6f\n" % tuple(p) for p in pts))
        tasks = [(m, n, j, d, i) for (m, n, j, _), d in zip(todo, dirs) for i in j[2]]
        res = list(ex.map(lambda t: compare(*t), tasks))
    ok = sum(1 for r in res if not r[1] and r[2] == 0)
    lines = [f"{'差异' if not r[1] else '缺失'} {r[0]:<22} {r[2]:>2} 点 最大相对差 {r[3]:.1e} {'[差分]' if int(r[0].split('/')[-1]) in FD else ''} {r[1]}{r[4]}"
             for r in res if r[1] or r[2]]
    text = f"共 {len(res)} 项，逐位一致 {ok} 项\n" + "\n".join(lines) + "\n"
    (OUT / "report.txt").write_text(text)
    print(text)

main()
