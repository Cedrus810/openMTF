#!/usr/bin/env python3
"""Inventory openMTF CLI commands, Python APIs, and parity scripts.

This is the P8-M0 baseline generator and the precursor of the API consistency
checker. It intentionally has no third-party dependencies.
"""
from __future__ import annotations

import argparse
import importlib
import inspect
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COMMAND_RE = re.compile(r"^\s*openmtf\s+([A-Za-z0-9][A-Za-z0-9_-]*)\b")
OPTION_RE = re.compile(r"--[A-Za-z0-9][A-Za-z0-9-]*")


def cli_inventory(cli: str) -> dict:
    proc = subprocess.run([cli], capture_output=True, text=True)
    usage = proc.stdout + proc.stderr
    lines = usage.splitlines()
    commands: dict[str, dict] = {}
    current: str | None = None
    for line in lines:
        match = COMMAND_RE.match(line)
        if match:
            current = match.group(1)
            commands[current] = {"usage": [line], "options": []}
        elif current is not None:
            if line.startswith("  --nthreads N:"):
                current = None
                continue
            commands[current]["usage"].append(line)
    for item in commands.values():
        text = "\n".join(item["usage"])
        item["options"] = sorted(set(OPTION_RE.findall(text)))
        item["usage"] = item["usage"][:1] + [
            line for line in item["usage"][1:] if line.strip()
        ]
    return {"returncode": proc.returncode, "commands": commands}


def python_inventory(pythonpath: str) -> dict:
    if pythonpath:
        sys.path.insert(0, pythonpath)
    module = importlib.import_module("openmtf")
    exports = sorted(getattr(module, "__all__", []))
    methods: dict[str, str] = {}
    for name in sorted(dir(module.Wavefunction)):
        if name.startswith("_"):
            continue
        obj = getattr(module.Wavefunction, name)
        if callable(obj):
            try:
                methods[name] = str(inspect.signature(obj))
            except (TypeError, ValueError):
                methods[name] = ""
        else:
            methods[name] = "<property>"
    return {
        "module": str(Path(module.__file__).resolve()),
        "exports": exports,
        "wavefunction_members": methods,
    }


def parity_inventory() -> list[dict]:
    rows: list[dict] = []
    for path in sorted((ROOT / "tools" / "parity").glob("*.py")):
        rows.append({"path": str(path.relative_to(ROOT)), "kind": "tools_parity"})
    for path in sorted((ROOT / "experiments").rglob("*.py")):
        if path.name == "run_cpp.py" or path.name.startswith("cmp"):
            rows.append({"path": str(path.relative_to(ROOT)), "kind": "experiment_compare"})
    return rows


def markdown(data: dict) -> str:
    commands = data["cli"]["commands"]
    exports = data["python"]["exports"]
    methods = data["python"]["wavefunction_members"]
    parity = data["parity_scripts"]
    out = [
        "# P8 基线清单",
        "",
        "由 `tools/api/inventory.py` 生成；用于 P8-M0 冻结当前接口面貌。",
        "",
        "## 汇总",
        "",
        f"- CLI 命令：{len(commands)}",
        f"- Python 顶层导出：{len(exports)}",
        f"- `Wavefunction` 成员：{len(methods)}",
        f"- 对照/比较脚本：{len(parity)}",
        "",
        "## CLI 命令",
        "",
        "| 命令 | 选项数 | 选项 |",
        "|---|---:|---|",
    ]
    for name, item in commands.items():
        out.append(f"| `{name}` | {len(item['options'])} | {', '.join(item['options']) or '—'} |")
    out += [
        "",
        "## Python 顶层导出",
        "",
        ", ".join(f"`{name}`" for name in exports),
        "",
        "## 对照/比较脚本",
        "",
        "| 路径 | 类型 |",
        "|---|---|",
    ]
    for row in parity:
        out.append(f"| `{row['path']}` | `{row['kind']}` |")
    return "\n".join(out) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli", required=True)
    parser.add_argument("--pythonpath", default="")
    parser.add_argument("--out", required=True)
    parser.add_argument("--markdown", default="")
    args = parser.parse_args()

    data = {
        "schema_version": 1,
        "cli": cli_inventory(args.cli),
        "python": python_inventory(args.pythonpath),
        "parity_scripts": parity_inventory(),
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    if args.markdown:
        md = Path(args.markdown)
        md.parent.mkdir(parents=True, exist_ok=True)
        md.write_text(markdown(data))
    print(
        f"wrote {out}: {len(data['cli']['commands'])} commands, "
        f"{len(data['python']['exports'])} Python exports, {len(data['parity_scripts'])} parity scripts"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
