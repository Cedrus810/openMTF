#!/usr/bin/env python3
"""T0.4: original Multiwfn's own run-to-run fluctuation (nt1 vs ntN) and print precision, per quantity.

Writes refdata/noise_T04.md (table) and refdata/tolerances_proposal_T04.toml (proposal only; the confirmed
criteria live in refdata/tolerances.toml, which this script never touches).
Usage: python3 -I tools/mwfn_ref/noise.py --nt 32
"""
import argparse, collections, json, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "refdata" / "runs" / "points"
CASES = ROOT / "refdata" / "cases"
EF = re.compile(r"^([-+]?)(\d*)\.(\d+)(?:[EeDd]([-+]?\d+)|([-+]\d{3}))$")  # incl. "0.1231098109-103"
FF = re.compile(r"^([-+]?)(\d*)\.(\d+)$")


def ffloat(raw):
    m = EF.match(raw)
    if m and m.group(5):
        return float(raw[:-4] + "E" + m.group(5))
    return float(raw.replace("D", "E"))


def half_ulp(raw):
    """absolute half unit of the last printed digit"""
    m = EF.match(raw)
    if m:
        return 0.5 * 10.0 ** (int(m.group(4) or m.group(5)) - len(m.group(3)))
    m = FF.match(raw)
    if m:
        return 0.5 * 10.0 ** (-len(m.group(3)))
    return 0.5  # integer


def items(v):
    """flatten values.json -> {(quantity, k-th match, j-th number): raw}"""
    out = {}
    for name, ms in v.items():
        if name == "scalar":
            cnt = collections.Counter()
            for label, raw in ms:
                lab = re.sub(r"\s+\d+$", "", label)          # "Wavefunction value for orbital 16" -> class
                out[(f"scalar:{lab}", cnt[lab], 0)] = raw
                cnt[lab] += 1
        else:
            for k, m in enumerate(ms):
                for j, raw in enumerate(m["raw"]):
                    out[(name, k, j)] = raw
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nt", type=int, default=32)
    a = ap.parse_args()
    stat = collections.defaultdict(lambda: dict(n=0, nz=0, max_rel_prec=0.0, max_abs_prec=0.0,
                                                 max_rel_diff=0.0, max_abs_diff=0.0, n_diff=0, n_over=0, worst=None))
    files = sorted({p.stem for p in (CASES / f"points_nt{a.nt}").glob("*.toml")})
    missing = []
    for f in files:
        p1, pn = RUNS / f / "nt1" / "values.json", RUNS / f / f"nt{a.nt}" / "values.json"
        if not (p1.exists() and pn.exists()):
            missing.append(f); continue
        A, B = items(json.loads(p1.read_text())), items(json.loads(pn.read_text()))
        if A.keys() != B.keys():
            missing.append(f + " (different keys)"); continue
        for key, ra in A.items():
            rb = B[key]
            if "." not in ra:      # integers are indices/labels (e.g. orbital number), not measured values
                continue
            x, y = ffloat(ra), ffloat(rb)
            s = stat[key[0]]
            s["n"] += 1
            h = max(half_ulp(ra), half_ulp(rb))
            s["max_abs_prec"] = max(s["max_abs_prec"], h)
            d = abs(x - y)
            scale = max(abs(x), abs(y))
            if scale > 0:
                s["nz"] += 1
                s["max_rel_prec"] = max(s["max_rel_prec"], h / scale)
            if d > 0:
                s["n_diff"] += 1
                s["max_abs_diff"] = max(s["max_abs_diff"], d)
                rel = d / scale
                if d > 2 * h:  # differs by more than one printed unit -> beyond rounding
                    s["n_over"] += 1
                if rel > s["max_rel_diff"]:
                    s["max_rel_diff"] = rel; s["worst"] = (f, key[1], key[2], ra, rb)

    L = [f"# T0.4 原版自身波动：nt=1 vs nt={a.nt}（由 tools/mwfn_ref/noise.py 生成）", "",
         f"子集 {len(files)} 个文件，可比 {len(files) - len(missing)} 个。数据：`refdata/runs/points/<文件>/nt1|nt{a.nt}/`。",
         "打印精度 = 最后一位的半个单位；相对打印精度取该量所有非零值中最大的。", "",
         "| 量 | 值个数 | 不同的个数 | 超过 1 个打印单位的个数 | 最大相对差 | 最大相对打印精度 |",
         "|---|---|---|---|---|---|"]
    tol = {}
    for q in sorted(stat):
        s = stat[q]
        t = max(s["max_rel_diff"], s["max_rel_prec"])
        tol[q] = t
        L.append(f"| {q} | {s['n']} | {s['n_diff']} | {s['n_over']} | {s['max_rel_diff']:.2e} | {s['max_rel_prec']:.2e} |")
    if missing:
        L += ["", "缺数据：" + "、".join(missing)]
    worst = [(q, s["worst"]) for q, s in stat.items() if s["n_over"]]
    L += ["", "## 超过 1 个打印单位的差异（最差一处）", ""]
    L += [f"- {q}: 文件 {w[0]}，第 {w[1]} 次出现，第 {w[2]} 个数：{w[3]} vs {w[4]}" for q, w in worst] or ["- 无"]
    (ROOT / "refdata" / "noise_T04.md").write_text("\n".join(L) + "\n")

    n_vals = sum(s["n"] for s in stat.values()); n_diff = sum(s["n_diff"] for s in stat.values())
    T = ["# 对照容差提案（T0.4 生成）。状态：待用户确认。用户确认前 P1 不得引用。",
         "status = \"proposed\"", "",
         "[rule]",
         "# 逐值判据：|本库值 - 参考值| <= 1 个打印单位（参考值字符串最后一位的 1 个单位）",
         "default = \"one_printed_unit\"",
         f"# 依据：T0.4 nt=1 vs nt={a.nt}，{len(files) - len(missing)} 个文件、{len(stat)} 个量、{n_vals} 个值，不同的 {n_diff} 个（实测波动）；",
         "# 参考值本身是四舍五入到最后一位的结果，误差 <= 0.5 个单位；取 1 个单位，覆盖这 0.5 个单位加上本库自身末位的差异。",
         "# 10 位有效数字的 E 格式下，1 个单位相当于相对 1e-10 到 1e-9；定点格式（坐标 f14.8、能量等）按各自小数位换算成绝对量。",
         "# 不适用的情况（P1 遇到时报告给用户，不自行放宽）：由大项相减得到的接近零的量（例如拉普拉斯量、总 ESP 的过零区）。原因：参考值和本库都只有双精度，相减后有效位数会损失。",
         "", "[measured]  # 每个量：实测最大相对差 / 最大相对打印精度（仅供参考）"]
    T += [f"{json.dumps(q)} = [{stat[q]['max_rel_diff']:.3e}, {stat[q]['max_rel_prec']:.3e}]" for q in sorted(stat)]
    (ROOT / "refdata" / "tolerances_proposal_T04.toml").write_text("\n".join(T) + "\n")
    print(f"wrote noise_T04.md and tolerances_proposal_T04.toml: {len(stat)} quantities, {len(files) - len(missing)} files compared")


if __name__ == "__main__":
    main()
