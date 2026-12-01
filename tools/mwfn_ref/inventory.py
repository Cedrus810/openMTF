#!/usr/bin/env python3
"""T0.2: summarize refdata/runs/inv/*/nt1 into refdata/inventory.md (table + coverage gaps)."""
import json, collections
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "refdata" / "runs" / "inv"
CASES = ROOT / "refdata" / "cases" / "inv"
OUT = ROOT / "refdata" / "inventory.md"
LNAME = "SPDFGHIK"


def first(v, key, i=0):
    m = v.get(key) or []
    return m[0]["val"][i] if m and isinstance(m[0], dict) and len(m[0]["val"]) > i else None


def fmt_of(name):
    n = name.lower()
    for e in ("molden.input", "molden", "fchk", "fch", "wfn", "wfx", "mwfn"):
        if n.endswith("." + e):
            return "molden" if e.startswith("molden") else e
    return "?"


def main():
    rows, fails = [], []
    for case in sorted(set(CASES.glob("*.toml"))):
        name = case.stem
        d = RUNS / name / "nt1"
        meta = json.loads((d / "meta.json").read_text()) if (d / "meta.json").exists() else None
        vf = d / "values.json"
        if not vf.exists():
            fails.append((name, meta["status"] if meta else "not run")); continue
        v = json.loads(vf.read_text())
        types = [g[3] for g in v["gtf"]]
        lmax_gtf = max((0 if t == "S" else len(t)) for t in types) if types else None
        wt = v["wfntype"][0][0] if v["wfntype"] else "?"
        orbtypes = collections.Counter(o[5] for o in v["orb"])
        rows.append(dict(
            name=name, fmt=fmt_of(name), natoms=first(v, "natoms"), nbasis=first(v, "nbasis"),
            ngtf=first(v, "ngtf"), norb=len(v["orb"]), wfntype=wt,
            lmax=LNAME[lmax_gtf] if lmax_gtf is not None else "?",
            sph="sph" if v["cart2sph"] else ("cart" if first(v, "nbasis") else "-"),
            edf=first(v, "edf_core_electrons") or 0,
            frac=any(0 < float(o[4]) < 2 and float(o[4]) != 1.0 for o in v["orb"]),
            orbtypes=dict(orbtypes), elapsed=meta["elapsed_s"]))

    L = ["# P0 测试集清单（T0.2，由 tools/mwfn_ref/inventory.py 生成）", "",
         f"可加载 {len(rows)} 个，失败 {len(fails)} 个。来源：`refdata/runs/inv/*/nt1/`。", "",
         "| 文件 | 格式 | 原子 | 基函数 | GTF | 轨道 | 波函数类型 | GTF 最高角动量 | 球谐/笛卡尔 | EDF 内核电子 | 分数占据 | 耗时 s |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        nb = int(r["nbasis"]) if r["nbasis"] else "-"
        L.append(f"| {r['name']} | {r['fmt']} | {int(r['natoms'])} | {nb} | {int(r['ngtf'])} | {r['norb']} | "
                 f"{r['wfntype']} | {r['lmax']} | {r['sph']} | {int(r['edf'])} | {'是' if r['frac'] else ''} | {r['elapsed']} |")
    if fails:
        L += ["", "## 加载失败", ""] + [f"- {n}: {s}" for n, s in fails]

    by = lambda k: collections.Counter(r[k] for r in rows)
    L += ["", "## 覆盖情况", "",
          f"- 格式：{dict(by('fmt'))}",
          f"- 波函数类型：{dict(by('wfntype'))}",
          f"- GTF 最高角动量：{dict(by('lmax'))}",
          f"- 球谐/笛卡尔（仅有基函数信息的格式）：{dict(by('sph'))}",
          f"- 含 EDF（ECP 内核）：{sum(1 for r in rows if r['edf'])} 个",
          f"- 原子数范围：{min(int(r['natoms']) for r in rows)}–{max(int(r['natoms']) for r in rows)}；"
          f"GTF 数范围：{min(int(r['ngtf']) for r in rows)}–{max(int(r['ngtf']) for r in rows)}",
          "", "## 缺口（只报告，补不补由用户决定）", ""]
    gaps = []
    for f in ("wfn", "wfx", "fch", "fchk", "molden", "mwfn"):
        if by("fmt")[f] == 0:
            gaps.append(f"- 没有可加载的 {f} 文件")
    nhi = sum(1 for r in rows if r["lmax"] in "GHIK")
    gaps.append(f"- g 及以上角动量的文件只有 {nhi} 个" + ("（含 h 及以上）" if any(r["lmax"] in "HIK" for r in rows) else "；没有 h 及以上"))
    gaps.append(f"- 最大体系只有 {max(int(r['natoms']) for r in rows)} 个原子、{max(int(r['ngtf']) for r in rows)} 个 GTF，没有大体系")
    for k, n in collections.Counter(r["wfntype"] for r in rows).items():
        if n < 3:
            gaps.append(f"- 波函数类型「{k}」只有 {n} 个")
    for f in ("wfx", "molden", "mwfn", "fchk"):
        if 0 < by("fmt")[f] < 3:
            gaps.append(f"- {f} 只有 {by('fmt')[f]} 个")
    L += gaps or ["- 无"]
    OUT.write_text("\n".join(L) + "\n")
    print(f"wrote {OUT}: {len(rows)} ok, {len(fails)} failed")


if __name__ == "__main__":
    main()
