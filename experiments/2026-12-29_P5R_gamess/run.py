#!/usr/bin/env python3
"""P5：GAMESS-US/Firefly 激发态读入与原版逐值对照（菜单 18）。原版由 stdin 驱动。
容差为参考值最后一位的 1 个单位，不比空白。用法：python3 -I run.py OPENMTF可执行文件 [输出根目录]"""
import os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
CLI = sys.argv[1]
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p5_gamess"
FILES = {"gamess": BIN / "examples/excit/H2CO_TDDFT_GAMESS.gms", "firefly": BIN / "examples/excit/H2CO_TDDFT_Firefly.gms"}
SUMMARY = r"^ State: .*$"

def reference_input(prog):
    """原版 readgms 找不到 CONTAMINANTS DROPPED 行时仍往下读一行，直接 EOF 崩溃；给原版的副本补上这一行，内容等价"""
    if prog != "firefly":
        return FILES[prog]
    q = OUT / "inputs" / FILES[prog].name
    q.parent.mkdir(parents=True, exist_ok=True)
    key = " LOG10 OF CONDITION NUMBER"
    q.write_text(FILES[prog].read_text(errors="replace").replace(key, " TOTAL NUMBER OF CONTAMINANTS DROPPED = 0\n" + key, 1))
    return q
# 名字: (主菜单 18 之后的输入, openMTF 选项, 屏幕上要比的行)；.gms 既是波函数也是激发文件，原版不问路径
CASES = {
    "major": (["15", "y"], "--major-transitions", None),
    "tdm": (["9", "1", "2", "0", "n"], "--state 2 --tdm", SUMMARY),
    "nto": (["6", "2", "0"], "--state 2 --nto", r"^ +(?:\d\.\d{6} *){5}$|^ (?:Highest 10|Sum of all eig).*$"),
    "delta_r": (["4", "2", "y", "-1"], "--state 2 --delta-r", r"Delta_r = .*$"),
    "lambda": (["14", "2", "y", "-1", "n"], "--state 2 --lambda", r"lambda = .*$"),
    "states": (["5", "2"], "--state-dipoles", None),
    "hole": (["1", "2", "1", "1", "0"], "--state 2 --hole-electron --ghost-nthreads 4", r"^ (?:Integral of|Sm index|Sr index|D index|H index|t index|HDI|EDI|RMSD|X:|Centroid|H_CT|Ghost).*$"),
}
NUM = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+")

def compare(ref, our):
    if ref.split() == our.split():
        return f"一致（{len(NUM.findall(ref))} 个值）", bool(ref.split())
    a, b = NUM.findall(ref), NUM.findall(our)
    if len(a) != len(b) or NUM.sub("#", ref).split() != NUM.sub("#", our).split():
        return f"文字或个数不同（{len(a)} / {len(b)}）", False
    zero = lambda x: "E" in x and abs(float(x)) < 1e-10
    d = [float(abs(Decimal(x) - Decimal(y)) / Decimal(1).scaleb(Decimal(x).as_tuple().exponent)) for x, y in zip(a, b) if x != y and not (zero(x) and zero(y))]
    return f"{len(a)} 个值，最大差 {max(d, default=0):.2f} 个末位单位", all(x <= 1 for x in d)

def run(job):
    prog, name = job
    keys, opt, screen = CASES[name]
    r, o = OUT / "ref" / prog / name, OUT / "ours" / prog / name
    for d in (r, o):
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)
    shutil.copy(ROOT / "refdata/settings.ini", r / "settings.ini")
    stdin = "\n".join([str(INPUT[prog]), "18", *keys, "0", "0", "q"]) + "\n"
    (r / "in.txt").write_text(stdin)
    env = {k: v for k, v in os.environ.items() if k != "DISPLAY"} | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(r)}
    with open(r / "ref.out", "w") as f:
        subprocess.run(["bash", "-c", 'ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 "$0"', str(BIN / "Multiwfn")],
                       input=stdin, text=True, cwd=r, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=50)
    p = subprocess.run([CLI, "excitation", str(FILES[prog]), "--wfn", str(FILES[prog]), *opt.split()], cwd=o, capture_output=True, text=True, timeout=50)
    (o / "ours.out").write_text(p.stdout + p.stderr)
    res = [("运行", (p.stderr.strip()[:300], False))] if p.returncode else []
    if screen:
        pick = lambda t: " ".join(NUM.findall("\n".join(re.findall(screen, t, re.M)).replace("Highest 10", "")))   # 只比数字
        res.append(("屏幕", compare(pick((r / "ref.out").read_text(errors="replace")), pick(p.stdout))))
    for f in sorted(r.iterdir()):
        if f.name not in ("in.txt", "ref.out", "settings.ini"):
            q = o / f.name
            a, b = f.read_text(), q.read_text() if q.exists() else ""
            if f.name == "delta_r.txt" and b:   # openMTF 多一行标题，轨道对之间多一个 "->"
                b = b.split("\n", 1)[1].replace("->", "")
            res.append((f.name, compare(a, b)))
    return prog, name, res

INPUT = {p: reference_input(p) for p in FILES}
total = bad = 0
with ThreadPoolExecutor(7) as ex:
    for prog, name, res in ex.map(run, [(p, n) for p in FILES for n in CASES]):
        if not res:
            res = [("无可比输出", ("", False))]
        for what, (text, ok) in res:
            total += 1
            bad += not ok
            print("通过  " if ok else "不通过", prog, name, what, text)
print(f"{len(FILES) * len(CASES)} 个用例，{total} 项，不通过 {bad}")
