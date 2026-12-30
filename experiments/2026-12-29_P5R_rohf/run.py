#!/usr/bin/env python3
"""P5：ROHF 参考的激发分析对照（菜单 18），含 β -> 单占轨道的跃迁。原版按 UHF 处理开壳层，所以把 tests/data/rohf_o2.mwfn
写成等价的 UHF 形式（α、β 各一套相同的轨道）给原版；openMTF 分别读 ROHF 和 UHF 形式。激发态是自造的，只比数字。
用法：python3 -I run.py OPENMTF可执行文件 [输出根目录]"""
import os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
CLI = sys.argv[1]
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(os.environ.get("OPENMTF_SCRATCH", "/tmp/openmtf_scratch")) / "p5_rohf"
IN = OUT / "inputs"
ROHF, UHF, EXC = IN / "rohf.mwfn", IN / "uhf.mwfn", IN / "states.txt"
STATES = """Excited State   1  3   5.0000
     8A ->  10A   0.80000
     7B ->   8B   0.60000

Excited State   2  3   6.0000
     7A ->  10A   0.50000
     7B ->  10B  -0.50000
     7B ->   9B   0.50000
     6B ->   8B   0.50000

Excited State   3  3   7.0000
     6B ->   9B   0.95000
     7B ->   8B   0.35000
     9A ->  11A   0.10000
     7B <-   8B   0.15811

"""
SC = r"^ State: .*$|Delta_r = .*$|lambda = .*$"
HE = r"^ (?:Integral of|Sm index|Sr index|D index|H index|t index|HDI|EDI|RMSD|X:|Centroid|H_CT|Ghost).*$"
CASES = {}
for s in "123":  # 名字: (主菜单 18 之后的输入, openMTF 选项, 屏幕上要比的行)
    CASES |= {"tdm" + s: (["9", "1", str(EXC), s, "0", "n"], f"--state {s} --tdm", SC),
              "nto" + s: (["6", str(EXC), s, "0"], f"--state {s} --nto", r"^ +(?:\d\.\d{6} *){5}$|^ Highest 10.*$|^ Sum of all .*eig.*$"),
              "delta_r" + s: (["4", str(EXC), s, "y", "-1"], f"--state {s} --delta-r", SC),
              "lambda" + s: (["14", str(EXC), s, "y", "-1", "n"], f"--state {s} --lambda", SC),
              "charge" + s: (["12", str(EXC), s], f"--state {s} --transcharge", None),
              "hole" + s: (["1", str(EXC), s, "1", "1", "0"], f"--state {s} --hole-electron --ghost-nthreads 2", HE),
              "natural" + s: (["13", str(EXC), s], f"--state {s} --natural-orbitals", None)}
CASES["states"] = (["5", str(EXC), "2"], "--state-dipoles", None)
NUM = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+")

def write_inputs():
    IN.mkdir(parents=True, exist_ok=True)
    text = (ROOT / "tests/data/rohf_o2.mwfn").read_text()
    ROHF.write_text(text)
    EXC.write_text(STATES)
    start = text.index("Index=")
    tail = re.search(r"\n\s*\n+#", text[start:])
    end = start + tail.start() if tail else len(text)
    nb = int(re.search(r"Nbasis=\s*(\d+)", text)[1])
    blocks = [b.rstrip() for b in re.split(r"(?=Index=)", text[start:end]) if b.strip()]
    assert len(blocks) == nb
    out = []
    for spin, nocc in ((1, 9), (2, 7)):
        for i, b in enumerate(blocks):
            b = re.sub(r"Index=.*", f"Index= {i + 1 + (spin - 1) * nb:9d}", b)
            b = re.sub(r"Type=.*", f"Type= {spin}", b)
            out.append(re.sub(r"Occ=.*", f"Occ=  {float(i < nocc):.8f}", b))
    head = re.sub(r"Wfntype=.*", "Wfntype=   1", text[:start])
    UHF.write_text(head + "\n \n".join(out) + text[end:])

def compare(a, b):
    a, b = NUM.findall(a), NUM.findall(b)
    if not a or len(a) != len(b):
        return f"个数不同（{len(a)} / {len(b)}）", False
    zero = lambda x: "E" in x and abs(float(x)) < 1e-10
    d = [float(abs(Decimal(x) - Decimal(y)) / Decimal(1).scaleb(Decimal(x).as_tuple().exponent)) for x, y in zip(a, b) if x != y and not (zero(x) and zero(y))]
    return f"{len(a)} 个值，最大差 {max(d, default=0):.2f} 个末位单位", all(x <= 1 for x in d)

def run(job):
    who, name = job
    keys, opt, _ = CASES[name]
    d = OUT / who / name
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    if who != "ref":
        p = subprocess.run([CLI, "excitation", str(EXC), "--wfn", str(ROHF if who == "rohf" else UHF), *opt.split()], cwd=d, capture_output=True, text=True, timeout=50)
        (d / "screen.out").write_text(p.stdout + p.stderr)
        return
    shutil.copy(ROOT / "refdata/settings.ini", d / "settings.ini")
    stdin = "\n".join([str(UHF), "18", *keys, "0", "0", "q"]) + "\n"
    env = {k: v for k, v in os.environ.items() if k != "DISPLAY"} | {"OMP_STACKSIZE": "200M", "Multiwfnpath": str(d)}
    with open(d / "screen.out", "w") as f:
        subprocess.run(["bash", "-c", 'ulimit -s unlimited; exec /lib64/ld-linux-x86-64.so.2 "$0"', str(BIN / "Multiwfn")],
                       input=stdin, text=True, cwd=d, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=50)

def density(text):
    """.mwfn 的占据数和 α、β 密度矩阵（自然轨道的符号和简并组合不唯一，比密度矩阵）"""
    nb = int(re.search(r"Nbasis=\s*(\d+)", text)[1])
    occ, p = [], [[[0.0] * nb for _ in range(nb)] for _ in range(2)]
    for m in re.finditer(r"Occ=\s*(\S+)(.*?)\$Coeff\n(.*?)(?=\n\s*\n|\nIndex=|\Z)", text, re.S):
        o, c = float(m[1]), [float(x) for x in m[3].split()][:nb]
        q = p[len(occ) // nb]
        occ.append(o)
        if o:
            for i in range(nb):
                for j in range(nb):
                    q[i][j] += o * c[i] * c[j]
    return occ, [x for q in p for r in q for x in r]

def outputs(who, name):
    d, screen = OUT / who / name, CASES[name][2]
    r = {f.name: f.read_text() for f in sorted(d.iterdir()) if f.name not in ("screen.out", "settings.ini", "NTO.mwfn", "SOS.txt", "dipmom.txt")}
    if who != "ref" and "delta_r.txt" in r:
        r["delta_r.txt"] = r["delta_r.txt"].split("\n", 1)[1].replace("->", "")
    if screen:
        r["屏幕"] = "\n".join(re.findall(screen, (d / "screen.out").read_text(errors="replace"), re.M)).replace("Highest 10", "")
        if name[:3] == "nto":   # 两边打印 α、β 的先后不同
            r["屏幕"] = " ".join(sorted(NUM.findall(r["屏幕"])))
    return r

write_inputs()
with ThreadPoolExecutor(10) as ex:
    list(ex.map(run, [(w, n) for w in ("ref", "rohf", "uhf") for n in CASES]))
total = bad = 0
for who in ("rohf", "uhf"):
    print("== 原版（UHF 形式） / openMTF 读", who.upper())
    for n in CASES:
        x, y = outputs("ref", n), outputs(who, n)
        if not x:
            x = {"无原版输出": ""}
        for f in x:
            if f.endswith(".mwfn") and y.get(f):
                (o1, p1), (o2, p2) = density(x[f]), density(y[f])
                a, b = (max(abs(u - v) for u, v in zip(s, t)) for s, t in ((o1, o2), (p1, p2)))
                text, ok = f"占据数最大差 {a:.1e}，密度矩阵最大差 {b:.1e}", a <= 2e-8 and b <= 5e-7  # 与第二批对照相同：系数印 8 位小数
            else:
                text, ok = compare(x[f], y.get(f, ""))
            total += 1
            bad += not ok
            if not ok or who == "rohf":
                print("  ", "通过  " if ok else "不通过", n, f, text)
print(f"{total} 项，不通过 {bad}")
