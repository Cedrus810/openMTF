#!/usr/bin/env python3
"""P8-M2 API consistency checker: command registry <-> CLI usage <-> Python <-> doc/cli*.md.

    python3 tools/api/check_consistency.py --cli BUILD/apps/openmtf/openmtf --pythonpath BUILD/python \
        --fixture H2O.fch --check [--report out.json]
    python3 tools/api/check_consistency.py --cli ... --write-generated

The registry (`openmtf commands --json`, also `openmtf.command_specs()`) is the single source. Problems in stable
commands, generated doc blocks that are out of date and registry/usage differences fail `--check` (exit 1); gaps of
legacy commands (undocumented, CLI-only, Python-only, doc option lists) are reported, not failed, until P8-M4
migrates them. Exit 2 = bad invocation or environment.
"""
from __future__ import annotations

import argparse
import importlib
import inspect
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from inventory import OPTION_RE, cli_inventory  # noqa: E402

META_COMMANDS = {"help", "commands"}
DOCS = {"en": ROOT / "doc" / "cli.md", "zh": ROOT / "doc" / "cli.zh-CN.md"}
TABLE_HEAD = {
    "en": "| Option | Type | Default | Unit | Index | Python |",
    "zh": "| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |",
}
CLI_ONLY = {"en": "CLI only", "zh": "仅 CLI"}
# Infrastructure exports that are not the Python side of a command.
PYTHON_INFRA = {"load", "run", "render_text", "write_artifacts", "command_specs", "command_help", "Wavefunction",
                "ParseError", "Unsupported"}


class Report:
    def __init__(self) -> None:
        self.failures: list[dict] = []
        self.gaps: list[dict] = []

    def fail(self, category: str, command: str, message: str) -> None:
        self.failures.append({"category": category, "command": command, "message": message})

    def gap(self, category: str, command: str, message: str) -> None:
        self.gaps.append({"category": category, "command": command, "message": message})

    def add(self, stable: bool, category: str, command: str, message: str) -> None:
        (self.fail if stable else self.gap)(category, command, message)


def load_registry(cli: str) -> dict:
    proc = subprocess.run([cli, "commands", "--json"], capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"error: '{cli} commands --json' failed: {proc.stderr.strip()}")
    return json.loads(proc.stdout)


# ---------------------------------------------------------------- registry <-> CLI usage
def check_usage(cli: str, registry: dict, rep: Report) -> None:
    usage = {k: v for k, v in cli_inventory(cli)["commands"].items() if k not in META_COMMANDS}
    specs = {c["name"]: c for c in registry["commands"]}
    for name in sorted(set(usage) - set(specs)):
        rep.fail("unregistered", name, "command in the CLI usage text but not in the registry")
    for name, spec in specs.items():
        stable = spec["status"] == "stable"
        if name not in usage:
            rep.add(stable, "usage_missing", name, "registered command missing from the CLI usage text")
            continue
        declared = {o["name"] for o in spec["options"]}
        shown = set(usage[name]["options"])
        for o in sorted(declared - shown):
            rep.fail("usage_mismatch", name, f"{o} registered but not in the usage text")
        for o in sorted(shown - declared):
            rep.fail("usage_mismatch", name, f"{o} in the usage text but not registered")
        if stable:
            proc = subprocess.run([cli, "help", name], capture_output=True, text=True)
            if proc.returncode != 0:
                rep.fail("help", name, f"'openmtf help {name}' failed: {proc.stderr.strip()}")


# ---------------------------------------------------------------- registry <-> docs
def anchor(heading: str) -> str:
    text = heading.strip().lower()
    text = re.sub(r"[^\w\- ]", "", text)
    return text.replace(" ", "-")


def doc_synopsis(text: str) -> dict[str, set[str]]:
    """Options per command from the synopsis lines (`openmtf CMD ...` and indented continuation lines)."""
    out: dict[str, set[str]] = {}
    current = None
    in_code = False
    for line in text.splitlines():
        if line.startswith("```"):
            in_code = not in_code
            current = None
            continue
        if not in_code:
            continue
        m = re.match(r"^openmtf\s+([a-z][a-z0-9-]*)", line)
        if m:
            current = m.group(1)
            out.setdefault(current, set()).update(OPTION_RE.findall(line[m.end():]))
        elif current and line.startswith(" "):
            out[current].update(OPTION_RE.findall(line))
        else:
            current = None
    return out


def generated_block(spec: dict, lang: str) -> str:
    lines = [f"<!-- BEGIN GENERATED options:{spec['name']} (tools/api/check_consistency.py --write-generated) -->",
             "", TABLE_HEAD[lang], "|---|---|---|---|---|---|"]
    for o in spec["options"]:
        kind = o["kind"]
        if o["choices"]:
            kind += " " + "/".join(o["choices"])
        if o["required"]:
            kind += ", required" if lang == "en" else "，必填"
        unit = "per `--unit`" if o["unit"] == "--unit" and lang == "en" else (
            "按 `--unit`" if o["unit"] == "--unit" else o["unit"])
        python = f"`{o['python_name']}`" if o["python_name"] else CLI_ONLY[lang]
        default = f"`{o['default']}`" if o["default"] else ""
        index = f"{o['index_base']}-based" if o["index_base"] and lang == "en" else (
            f"从 {o['index_base']} 起" if o["index_base"] else "")
        lines.append(f"| `{o['name']}` | {kind} | {default} | {unit} | {index} | {python} |")
    lines += ["", f"<!-- END GENERATED options:{spec['name']} -->"]
    return "\n".join(lines)


BLOCK_RE = re.compile(r"<!-- BEGIN GENERATED options:([a-z0-9-]+) .*?-->.*?<!-- END GENERATED options:\1 -->",
                      re.S)


def write_generated(registry: dict) -> list[str]:
    changed = []
    for lang, path in DOCS.items():
        text = path.read_text()
        original = text
        # reversed: blocks inserted after the same synopsis code block end up in registry order
        for spec in reversed(registry["commands"]):
            if spec["status"] != "stable":
                continue
            block = generated_block(spec, lang)
            pattern = re.compile(
                rf"<!-- BEGIN GENERATED options:{re.escape(spec['name'])} .*?-->.*?"
                rf"<!-- END GENERATED options:{re.escape(spec['name'])} -->", re.S)
            if pattern.search(text):
                text = pattern.sub(lambda _m: block, text)
                continue
            # insert after the code block holding the command's synopsis
            m = re.search(rf"^openmtf\s+{re.escape(spec['name'])}\b", text, re.M)
            if not m:
                continue
            end = text.find("\n```", m.end())
            if end < 0:
                continue
            end = text.find("\n", end + 1)
            text = text[:end + 1] + "\n" + block + "\n" + text[end + 1:]
        if text != original:
            path.write_text(text)
            changed.append(str(path.relative_to(ROOT)))
    return changed


def check_docs(registry: dict, rep: Report) -> None:
    en_text = DOCS["en"].read_text()
    anchors = {anchor(m.group(1)) for m in re.finditer(r"^#+\s+(.*)$", en_text, re.M)}
    for lang, path in DOCS.items():
        text = path.read_text()
        synopsis = doc_synopsis(text)
        blocks = {m.group(1): m.group(0) for m in BLOCK_RE.finditer(text)}
        for spec in registry["commands"]:
            name, stable = spec["name"], spec["status"] == "stable"
            if name not in synopsis:
                rep.add(stable, "undocumented", name, f"no synopsis in {path.name}")
                continue
            declared = {o["name"] for o in spec["options"]}
            for o in sorted(declared - synopsis[name]):
                rep.add(stable, "doc_mismatch", name, f"{o} registered but not in the {path.name} synopsis")
            for o in sorted(synopsis[name] - declared):
                rep.add(stable, "doc_mismatch", name, f"{o} in the {path.name} synopsis but not registered")
            if stable:
                want = generated_block(spec, lang)
                if name not in blocks:
                    rep.fail("generated_block", name, f"generated option table missing in {path.name}")
                elif blocks[name] != want:
                    rep.fail("generated_block", name, f"generated option table out of date in {path.name}")
        for name in sorted(set(blocks) - {c["name"] for c in registry["commands"] if c["status"] == "stable"}):
            rep.fail("generated_block", name, f"generated block for a non-stable command in {path.name}")
    for spec in registry["commands"]:
        if spec["doc_anchor"] and spec["doc_anchor"] not in anchors:
            rep.add(spec["status"] == "stable", "doc_anchor", spec["name"],
                    f"anchor #{spec['doc_anchor']} not found in doc/cli.md")


# ---------------------------------------------------------------- registry <-> Python
def resolve(module, dotted: str):
    obj = module
    parts = dotted.split(".")
    if parts[0] == "openmtf":
        parts = parts[1:]
    for part in parts:
        obj = getattr(obj, part)
    return obj


def doc_signature(obj) -> dict[str, str]:
    """Parameter defaults from the pybind11 signature line of a function's docstring."""
    try:
        sig = inspect.signature(obj)
        return {k: repr(p.default) for k, p in sig.parameters.items() if p.default is not inspect.Parameter.empty}
    except (TypeError, ValueError):
        pass
    doc = (getattr(obj, "__doc__", "") or "").splitlines()
    head = doc[0] if doc else ""
    m = re.match(r"^\w+\((.*)\)", head)
    out: dict[str, str] = {}
    if m:
        for part in re.split(r",\s*(?![^\[]*\])", m.group(1)):
            mm = re.match(r"^\s*(\w+)\s*:\s*[^=]+?(?:\s*=\s*(.+))?$", part)
            if mm and mm.group(2) is not None:
                out[mm.group(1)] = mm.group(2).strip()
    return out


def same_default(registry_value: str, python_value: str) -> bool:
    a, b = registry_value.strip("'\""), python_value.strip("'\"")
    try:
        return float(a) == float(b)
    except ValueError:
        pass

    def numeric_list(text: str):
        text = text.strip("[]() ")
        if "," not in text:
            return None
        try:
            return tuple(float(x) for x in text.split(","))
        except ValueError:
            return None

    la, lb = numeric_list(a), numeric_list(b)
    if la is not None and lb is not None:
        return la == lb
    return a == b


def check_python(module, registry: dict, rep: Report) -> None:
    referenced = set()
    for spec in registry["commands"]:
        name, stable = spec["name"], spec["status"] == "stable"
        if not spec["python_api"]:
            if spec["cli_only_reason"]:
                rep.gap("cli_only", name, f"declared CLI-only: {spec['cli_only_reason']}")
            else:
                rep.add(stable, "cli_only", name, "no Python entry point and no declared reason")
        for api in spec["python_api"]:
            referenced.add(api.split(".")[1] if api.startswith("openmtf.") else api.split(".")[0])
            try:
                obj = resolve(module, api)
            except AttributeError:
                rep.add(stable, "python_missing", name, f"{api} does not exist")
                continue
            if stable and api.startswith("Wavefunction."):
                defaults = doc_signature(obj)
                for o in spec["options"]:
                    py = o["python_name"]
                    if py in defaults and o["default"] and not same_default(o["default"], defaults[py]):
                        rep.fail("default_mismatch", name,
                                 f"{o['name']} default {o['default']} but {api}({py}={defaults[py]})")
        if stable:
            for o in spec["options"]:
                if not o["python_name"] and not o["cli_only_reason"]:
                    rep.fail("cli_only", name, f"{o['name']} has neither a Python name nor a declared reason")
    for export in sorted(set(getattr(module, "__all__", [])) - PYTHON_INFRA - referenced):
        rep.gap("python_only", export, "Python export not referenced by any registered command")


# ---------------------------------------------------------------- CLI <-> Python behaviour
def python_cases(fixture: str) -> list[tuple[str, list[str], dict]]:
    """(command, CLI arguments, openmtf.run keywords) with the same meaning; defaults are exercised by omission."""
    pts = [[0.0, 0.0, 0.0], [0.3, -0.2, 1.1]]
    xyz = ["--xyz", "0", "0", "0", "--xyz", "0.3", "-0.2", "1.1"]
    return [
        ("info", [], {}),
        ("info", ["--with-coef"], {"with_coef": True}),
        ("orthonorm", [], {}),
        ("point", xyz, {"points": pts}),
        ("point", xyz + ["--deriv", "1", "--orbitals", "1,3", "--unit", "angstrom"],
         {"points": pts, "deriv": 1, "orbitals": [1, 3], "unit": "angstrom"}),
        ("func", ["--func", "1"] + xyz, {"func": 1, "points": pts}),
        ("func", ["--func", "4", "--orbital", "2"] + xyz, {"func": 4, "orbital": 2, "points": pts}),
        ("func", ["--func", "20", "--edr-d", "1.2"] + xyz, {"func": 20, "edr_d": 1.2, "points": pts}),
        ("func", ["--func", "19", "--ref", "0.1,0.2,0.3"] + xyz, {"func": 19, "ref": [0.1, 0.2, 0.3], "points": pts}),
        ("func", ["--func", "12", "--esp-code", "old"] + xyz, {"func": 12, "esp_code": "old", "points": pts}),
        ("func", ["--func", "100", "--user", "1200", "--user-par", "ked=5", "--user-par", "uservar=6"] + xyz,
         {"func": 100, "user": 1200, "user_par": ["ked=5", "uservar=6"], "points": pts}),
        ("integrate", ["--func", "100", "--user", "5", "--radpot", "10", "--sphpot", "26"],
         {"func": 100, "user": 5, "radpot": 10, "sphpot": 26}),
        ("integrate", ["--func", "1", "--radpot", "10", "--sphpot", "26"], {"func": 1, "radpot": 10, "sphpot": 26}),
        ("integrate", ["--func", "1"], {"func": 1}),
        # P8-M4 batch 2 (no --chg/--cmbis-mpl here: the CLI would write those files into the working directory)
        ("charge", ["--method", "5"], {"method": 5}),
        ("charge", ["--method", "5", "--frag1", "1"], {"method": 5, "frag1": [1]}),
        ("charge", ["--method", "11"], {"method": 11}),
        ("charge", ["--method", "17", "--net-charge", "-1", "--eem-set", "3"], {"method": 17, "net_charge": -1,
                                                                               "eem_set": 3}),
        ("charge", ["--method", "12", "--atoms", "1,2"], {"method": 12, "atoms": "1,2"}),
        ("charge", ["--method", "18", "--resp-grid", "2"], {"method": 18, "resp_grid": 2}),
        ("charge", ["--method", "21", "--cmbis-constraint", "1"], {"method": 21, "cmbis_constraint": 1}),
        ("orbcomp", ["--method", "1", "--orbitals", "1,5"], {"method": 1, "orbitals": [1, 5]}),
        ("orbcomp", ["--method", "4", "--orbitals", "3", "--frag1", "1", "--frag2", "2-3"],
         {"method": 4, "orbitals": [3], "frag1": [1], "frag2": "2-3"}),
        ("orbcomp", ["--method", "100", "--mloba"], {"method": 100, "mloba": True}),
        ("bondorder", ["--method", "1"], {"method": 1}),
        ("bondorder", ["--method", "2", "--atoms", "2,1,3", "--mcbo-type", "1"],
         {"method": 2, "atoms": [2, 1, 3], "mcbo_type": 1}),
        ("bondorder", ["--method", "7", "--frag1", "1", "--frag2", "2,3"], {"method": 7, "frag1": [1], "frag2": [2, 3]}),
        ("bondorder", ["--method", "10"], {"method": 10}),
        ("bondorder", ["--method", "6", "--atoms", "1,2"], {"method": 6, "atoms": [1, 2]}),
        ("chgint", ["--frag1", "1", "--frag2", "2,3"], {"frag1": [1], "frag2": [2, 3]},
         str(Path(fixture).parent / "ClF3.chg")),
        # P8-M4 batch 3 (files are compared with what the CLI wrote into the scratch working directory)
        ("weak", ["--option", "1", "--grid-quality", "1", "--set-within", "-0.02,0.02,50", "--f2-range", "0.3,0.5"],
         {"option": 1, "grid_quality": 1, "set_within": "-0.02,0.02,50", "f2_range": [0.3, 0.5]}),
        ("igm", ["--type", "2", "--frag", "1", "--frag", "2,3", "--grid-quality", "1", "--pairs", "1,2"],
         {"type": 2, "frag": ["1", [2, 3]], "grid_quality": 1, "pairs": "1,2"}),
        ("gridproc", ["--option", "17"], {"option": 17}, "rho.cub"),
        ("gridproc", ["--option", "18", "--dir", "X", "--interp", "1,0.3", "--interp", "3,-1"],
         {"option": 18, "dir": "X", "interp": ["1,0.3", (3, -1)]}, "rho.cub"),
        ("topo", ["--search", "2", "--search", "3", "--cps-txt", "--summary"],
         {"steps": [("search", 2), ("search", 3), ("cps_txt", True), ("summary", True)]}),
        ("topo", ["--user", "50", "--func", "100", "--search", "2", "--summary"],
         {"user": 50, "func": 100, "search": 2, "summary": True}),
        ("topo", ["--func", "1", "--search-frags", "1", "2,3", "--search", "3", "--paths", "8", "--paths-summary"],
         {"func": 1, "search_frags": ["1", "2,3"], "search": 3, "paths": 8, "paths_summary": True}),
        ("basin", ["--grid-mode", "1", "--gen", "1", "--export", "--load", "--integrate", "1"],
         {"grid_mode": 1, "gen": 1, "export": True, "load": True, "integrate": 1}),
        ("surface", ["--toggle-elim", "--analyze", "--vtx-pdb", "2", "--atom-props", "y"],
         {"toggle_elim": True, "analyze": True, "vtx_pdb": 2, "atom_props": "y"}),
         # P8-M4 batch 4: ordered geometry/wavefunction sessions and action sessions
         ("geom", ["--props", "all"], {"props": "all"}),
         ("modwfn", ["--list-orb"], {"list_orb": True}),
         ("adndp", ["--actions", "ncen:2;search;pick:1;show"],
          {"actions": "ncen:2;search;pick:1;show"}, str(Path(fixture).parent / "AdNDP/B11-.out")),
         ("cda", ["--frags", f"{Path(fixture).parent}/CDA/CH3CH3/CH3_1.fch;"
                           f"{Path(fixture).parent}/CDA/CH3CH3/CH3_2.fch", "--actions", "comp:9"],
          {"frags": f"{Path(fixture).parent}/CDA/CH3CH3/CH3_1.fch;"
                    f"{Path(fixture).parent}/CDA/CH3CH3/CH3_2.fch", "actions": "comp:9"},
          str(Path(fixture).parent / "CDA/CH3CH3/ethane.fch")),
         ("cdft", ["--actions", "ddd=2||1,2/1,4/2,3"], {"actions": "ddd=2||1,2/1,4/2,3"},
          str(Path(fixture).parent / "benzene.fch")),
         ("etsnocv", ["--frags", f"{Path(fixture).parent}/ETS-NOCV/ethane/CH3_1.fch;"
                              f"{Path(fixture).parent}/ETS-NOCV/ethane/CH3_2.fch", "--actions", "genfock"],
          {"frags": f"{Path(fixture).parent}/ETS-NOCV/ethane/CH3_1.fch;"
                    f"{Path(fixture).parent}/ETS-NOCV/ethane/CH3_2.fch", "actions": "genfock"},
          str(Path(fixture).parent / "ETS-NOCV/ethane/ethane.fch")),
         ("other", ["--actions", "corridx"], {"actions": "corridx"}),
         # P8-M4 batch 5
         ("point-report", ["--atom", "1"], {"atom": 1}),
         ("intgrid", ["--radpot", "2", "--sphpot", "6", "--out", "intpt.txt"],
          {"radpot": 2, "sphpot": 6, "out": "intpt.txt"}),
         ("line", ["--func", "1", "--atoms", "1,2", "--out", "line.txt"],
          {"func": 1, "atoms": "1,2", "out": "line.txt"}),
         ("plane", ["--func", "1", "--atoms", "1,2,3", "--n", "5,6", "--out", "plane.txt"],
          {"func": 1, "atoms": "1,2,3", "n": "5,6", "out": "plane.txt"}),
         ("grid", ["--func", "1", "--quality", "low", "--cube", "rho.cub"],
          {"func": 1, "quality": "low", "cube": "rho.cub"}),
         ("aom", ["--out", "AOM.txt"], {"out": "AOM.txt"}),
         ("nbo", [], {}, str(Path(fixture).parent / "H2CO_DMNAO.out")),
         ("excitation", ["--details"], {"details": True},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/NTO/uracil.fch"), "--state", "1", "--tdm", "--nto"],
          {"wfn": str(Path(fixture).parent / "excit/NTO/uracil.fch"), "state": 1, "tdm": True, "nto": True},
          str(Path(fixture).parent / "excit/NTO/uracil.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--state", "1", "--delta-r",
                          "--dipole-decomp", "--ifct", "--cts", "--frag", "1-9", "--frag", "10-16"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "state": 1, "delta_r": True,
           "dipole_decomp": True, "ifct": True, "cts": True, "frag": ["1-9", "10-16"]},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--state", "1",
                          "--transcharge", "--major-transitions"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "state": 1,
           "transcharge": True, "major_transitions": True},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--state", "1", "--lambda"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "state": 1, "lambda_index": True},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--state", "1",
                          "--ghost-hunter", "--ghost-nthreads", "4"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "state": 1,
           "ghost_hunter": True, "ghost_nthreads": 4},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--state", "1",
                          "--state-dipoles", "--natural-orbitals"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "state": 1,
           "state_dipoles": True, "natural_orbitals": True},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--hole-electron",
                          "--he-cubes", "sm", "--he-coulomb", "--he-mo", "--he-basis", "--he-atoms", "mulliken",
                          "--ghost-nthreads", "4"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "hole_electron": True, "he_cubes": "sm",
           "he_coulomb": True, "he_mo": True, "he_basis": True, "he_atoms": "mulliken", "ghost_nthreads": 4},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--wfn", str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "--set-coeff", "34->37=0.5",
                          "--pairs", "0.05", "--export-state", "state.txt", "--transition-matrix", "2",
                          "--tdm-symmetrize", "mean", "--tm-hydrogens", "--tm-normalize"],
          {"wfn": str(Path(fixture).parent / "excit/4-nitroaniline.fch"), "set_coeff": ["34->37=0.5"], "pairs": 0.05,
           "export_state": "state.txt", "transition_matrix": 2, "tdm_symmetrize": "mean", "tm_hydrogens": True,
           "tm_normalize": True},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("excitation", ["--g-factor", "cpl"], {"g_factor": "cpl"},
          str(Path(fixture).parent / "excit/g_factor/TDDFT_S0geom.out")),
          ("spectrum", ["--type", "ir", "--points", "21", "--xlow", "0", "--xhigh", "4000"],
           {"type": "ir", "points": 21, "xlow": 0, "xhigh": 4000},
           str(Path(fixture).parent / "spectra/NH3BF3_freq.out")),
         ("dos", ["--frag", "1", "--frag", "2", "--shift", "homo", "--levels"],
          {"frag": ["1", "2"], "shift": "homo", "levels": True}),
         ("dos", ["--type", "ldos", "--point", "0", "0", "0.5", "--unit", "ev"],
          {"type": "ldos", "point": [0, 0, 0.5], "unit": "ev"}),
         ("polar", ["--frequency", "2", "--shg", "--tensors"], {"frequency": 2, "shg": True, "tensors": True},
          str(Path(fixture).parent / "polar/NH3_polar_dynamic.out")),
         ("polar", ["--type", "sos", "--scan-freq", "0,0.1,0.05"], {"type": "sos", "scan_freq": "0,0.1,0.05"},
          str(Path(fixture).parent / "excit/4-nitroaniline.out")),
         ("aigm", ["--type", "1", "--frag", "1-3", "--frag", "c", "--scatter"],
          {"type": 1, "frag": ["1-3", "c"], "scatter": True},
          str(Path(fixture).parent / "C18_MD_500.xyz")),
         ("anci", ["--frames", "1,4", "--scatter"], {"frames": "1,4", "scatter": True},
          str(Path(fixture).parent / "C18_MD_500.xyz")),
         ("vdwpot", ["--probe", "6"], {"probe": 6}),
         ("fuzzy", ["--task", "3"], {"task": 3}),
         ("export", ["--format", "xyz", "--out", "new.xyz"], {"format": "xyz", "out": "new.xyz"}),
         ("scfmon", ["--last", "3"], {"last": 3}, str(Path(fixture).parent / "DFT_polar_static.out")),
    ]


def check_behaviour(cli: str, module, fixture: str, registry: dict, rep: Report, work: Path) -> int:
    """CLI calls run in `work` (an empty scratch folder): the files they write are compared with the artifacts
    openmtf.run returns."""
    stable = {c["name"] for c in registry["commands"] if c["status"] == "stable"}
    covered = set()
    n = 0
    fixture = str(Path(fixture).resolve())
    # grid input of the gridproc cases
    subprocess.run([cli, "grid", fixture, "--func", "1", "--quality", "low", "--cube", "rho.cub"], cwd=work,
                   capture_output=True)
    for command, cli_args, kwargs, *input_override in python_cases(fixture):
        covered.add(command)
        source = str(work / input_override[0]) if input_override else fixture
        case_dir = work / f"case{n:02d}_{command}"
        case_dir.mkdir()
        proc = subprocess.run([cli, command, source] + cli_args + ["--json"], capture_output=True,
                              text=True, cwd=case_dir)
        if proc.returncode != 0:
            rep.fail("behaviour", command, f"CLI failed ({proc.returncode}): {proc.stderr.strip()}")
            continue
        cli_result = json.loads(proc.stdout)
        try:
            py_result = module.run(command, source, **kwargs)
        except Exception as exc:  # noqa: BLE001 - reported, not raised
            rep.fail("behaviour", command, f"openmtf.run raised {type(exc).__name__}: {exc}")
            continue
        n += 1
        last = {}
        for a in py_result.get("artifacts", []):
            last[a["name"]] = a.pop("content", None)
        for name, content in last.items():
            path = case_dir / name
            if not path.exists() or path.read_text() != content:
                rep.fail("behaviour", command, f"artifact {name} differs from the file the CLI wrote ({cli_args})")
        if cli_result != py_result:
            keys = [k for k in cli_result if cli_result.get(k) != py_result.get(k)]
            rep.fail("behaviour", command, f"CLI and openmtf.run differ in {keys} for {cli_args}")
    for name in sorted(stable - covered):
        rep.fail("behaviour", name, "stable command without a CLI/Python behaviour case")
    # the older Python methods return the same numbers as openmtf.run
    w = module.load(fixture)
    pts = [[0.0, 0.0, 0.0], [0.3, -0.2, 1.1]]
    r = module.run("func", fixture, func=1, points=pts)["result"]["values"]
    if list(map(float, w.func(1, pts))) != r:
        rep.fail("behaviour", "func", "Wavefunction.func and openmtf.run('func') differ")
    d = w.density(pts, deriv=2)
    r = module.run("point", fixture, points=pts)["result"]
    if list(map(float, d["rho"])) != r["rho"]:
        rep.fail("behaviour", "point", "Wavefunction.density and openmtf.run('point') differ")
    i = w.integrate(1, radpot=10, sphpot=26)
    r = module.run("integrate", fixture, func=1, radpot=10, sphpot=26)["result"]
    if float(i["total"]) != r["total"]:
        rep.fail("behaviour", "integrate", "Wavefunction.integrate and openmtf.run('integrate') differ")
    # usage errors: unknown option, missing value, bad type, bad choice, missing required -> exit 2
    for args in (["func", fixture, "--func", "1", "--xyz", "0", "0", "0", "--bogus"],
                 ["func", fixture, "--func"],
                 ["func", fixture, "--func", "x", "--xyz", "0", "0", "0"],
                 ["point", fixture, "--xyz", "0", "0", "0", "--unit", "nm"],
                 ["integrate", fixture],
                 ["charge", fixture, "--method", "3"],
                 ["charge", fixture, "--method", "5", "--frag1", "0"],
                 ["orbcomp", fixture, "--method", "1", "--xyz", "0", "0", "0"],
                 ["bondorder", fixture],
                 ["weak", fixture, "--option", "3"],
                 ["igm", fixture, "--type", "1"],
                 ["gridproc", fixture, "--option", "21"],
                 ["topo", fixture, "--search"],
                 ["basin", fixture, "--mixed-multipoles", "n"],
                 ["surface", fixture, "--bogus"],
                 ["geom", fixture, "--props", "--json"],
                 ["modwfn", fixture, "--write-wfn", "--json"],
                 ["adndp", fixture, "--actions"],
                 ["line", fixture, "--func", "1", "--bogus"],
                 ["export", fixture, "--format", "xyz"],
                 ["fuzzy", fixture, "--task"]):
        proc = subprocess.run([cli] + args, capture_output=True, text=True, cwd=work)
        if proc.returncode != 2 or not proc.stderr.startswith("openmtf: error: "):
            rep.fail("usage_error", args[0], f"{args[2:]}: exit {proc.returncode}, stderr {proc.stderr.strip()!r}")
    for command, kwargs in (("func", {"func": 1, "points": pts, "bogus": 1}), ("func", {"points": pts}),
                            ("charge", {"method": 5, "bogus": 1}), ("charge", {}), ("igm", {"type": 1}),
                            ("topo", {"steps": [("bogus", 1)]}), ("geom", {"bogus": 1}),
                            ("modwfn", {"steps": [("bogus", 1)]}), ("export", {"format": "xyz"}),
                            ("fuzzy", {}), ("grid", {"func": 1, "bogus": 1})):
        try:
            module.run(command, fixture, **kwargs)
            rep.fail("usage_error", command, f"openmtf.run accepted {sorted(kwargs)}")
        except TypeError:
            pass
    for command, kwargs in (("charge", {"method": 3}), ("bondorder", {"method": 1, "frag1": "x"}),
                            ("weak", {"option": 3}), ("weak", {"option": 1, "grid_quality": 1, "set_within": "1,2"}),
                            ("topo", {"steps": [("search", 2), ("delete_paths", "x")]}),
                            ("modwfn", {"steps": [("write_wfn", "--json")]}),
                            ("geom", {"nthreads": "bad"}), ("intgrid", {"radpot": "x"}),
                            ("line", {"func": 1, "npts": "x"})):
        try:
            module.run(command, fixture, **kwargs)
            rep.fail("usage_error", command, f"openmtf.run accepted {kwargs}")
        except ValueError:
            pass
    # the older Python methods of the batch-2 commands return the same numbers as openmtf.run
    c = module.run("charge", fixture, method=11)["result"]["charge"]
    if list(map(float, w.charges(11)["charge"])) != c:
        rep.fail("behaviour", "charge", "Wavefunction.charges and openmtf.run('charge') differ")
    b = module.run("bondorder", fixture, method=1)["result"]["total"]
    if [list(map(float, row)) for row in w.bond_order(1)["total"]] != b:
        rep.fail("behaviour", "bondorder", "Wavefunction.bond_order and openmtf.run('bondorder') differ")
    return n


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cli", required=True)
    parser.add_argument("--pythonpath", default="")
    parser.add_argument("--fixture", default="", help="wavefunction file for the CLI/Python behaviour cases")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--registry-only", action="store_true",
                        help="check registry/help/docs without CLI/Python behaviour cases (for source-only CI)")
    parser.add_argument("--write-generated", action="store_true")
    parser.add_argument("--report", default="", help="write failures and gaps as JSON")
    parser.add_argument("--workdir", default=".", help="where the scratch folder of the CLI calls is made (default .)")
    args = parser.parse_args()
    if not (args.check or args.write_generated):
        parser.error("give --check and/or --write-generated")

    registry = load_registry(args.cli)
    if args.write_generated:
        for path in write_generated(registry):
            print(f"updated {path}")
    if not args.check:
        return 0

    if args.pythonpath:
        sys.path.insert(0, args.pythonpath)
    try:
        module = importlib.import_module("openmtf")
    except ImportError as exc:
        print(f"error: cannot import openmtf: {exc}", file=sys.stderr)
        return 2
    py_registry = module.command_specs()
    rep = Report()
    if py_registry != registry:
        rep.fail("registry", "*", "openmtf.command_specs() differs from 'openmtf commands --json'")
    check_usage(args.cli, registry, rep)
    check_docs(registry, rep)
    check_python(module, registry, rep)
    ncases = 0
    if args.registry_only:
        if args.fixture:
            rep.fail("invocation", "*", "--registry-only and --fixture are mutually exclusive")
    elif args.fixture:
        # scratch working directory of the CLI calls (they write files), removed afterwards
        with tempfile.TemporaryDirectory(prefix=".check_consistency_", dir=args.workdir or None) as work:
            ncases = check_behaviour(args.cli, module, args.fixture, registry, rep, Path(work))
    else:
        rep.fail("behaviour", "*", "no --fixture given; CLI/Python behaviour not checked")

    stable = [c["name"] for c in registry["commands"] if c["status"] == "stable"]
    summary = {
        "commands": len(registry["commands"]),
        "stable": stable,
        "behaviour_cases": ncases,
        "behaviour_checked": not args.registry_only,
        "failures": len(rep.failures),
        "gaps": {},
    }
    for g in rep.gaps:
        summary["gaps"][g["category"]] = summary["gaps"].get(g["category"], 0) + 1
    if args.report:
        Path(args.report).write_text(json.dumps({"summary": summary, "failures": rep.failures, "gaps": rep.gaps},
                                                ensure_ascii=False, indent=2) + "\n")
    for f in rep.failures:
        print(f"FAIL [{f['category']}] {f['command']}: {f['message']}")
    print(f"registry: {summary['commands']} commands, stable: {', '.join(stable)}")
    print(f"CLI/Python behaviour cases: {ncases}")
    print("legacy gaps (reported): " + (", ".join(f"{k} {v}" for k, v in sorted(summary["gaps"].items())) or "none"))
    print(f"failures: {len(rep.failures)}")
    return 1 if rep.failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
