"""P3-M5 NBO NAO-composition parity (8 -> 7, H2O orbitals 1-5)."""
from __future__ import annotations

import re
from pathlib import Path

from .. import numbers
from . import Case, ConfigError, Suite, register

PROMPT = "Input the index of the orbital to be analyzed, e.g. 5"
FLOAT = re.compile(r"[-+]?\d+\.\d+")


def reference_values(path):
    parts = path.read_text().split(PROMPT)[1:]
    result = []
    for part in parts[:5]:
        block = part.split(PROMPT)[0]
        values = []
        for line in block.splitlines():
            if (re.match(r"^\s*\d+\s+\d+\(", line) or "Shell:" in line
                    or re.match(r"^\s*s:", line) or "Orbital delocalization index" in line):
                values.extend(FLOAT.findall(line))
        result.append(values)
    return result


def composition_values(data, orbital):
    naos, matrix = data["naos"], data["naomo"]
    nao = [matrix[i][orbital - 1] ** 2 * 100.0 for i in range(len(naos))]
    shells, types, atoms = {}, {key: 0.0 for key in "spdfgh"}, {}
    for i, info in enumerate(naos):
        value = nao[i]
        key = (info["atom"], info["shell"])
        shells[key] = shells.get(key, 0.0) + value
        types[info["type"][0].lower()] += value
        atoms[info["atom"]] = atoms.get(info["atom"], 0.0) + value
    delocalization = 100.0 * sum((value / 100.0) ** 2 for value in atoms.values())
    return nao + list(shells.values()) + [types[key] for key in "spdfgh"] + [delocalization]


@register
class P3Nbo(Suite):
    name = "p3.nbo"
    phase, milestone = "P3", "M5"
    description = "NBO NAO, shell, angular-type and delocalization composition for H2O orbitals 1-5"
    expected_coverage = {"format": ["out"], "spin": ["closed_shell"]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P3_M5_nbo"
        if not (root / "H2O_NAOMO.out").exists() or not (root / "mo.out").exists():
            raise ConfigError(f"{root} NBO fixtures not found")
        if ctx.files and "H2O_NAOMO.out" not in ctx.files:
            return []
        return [Case("H2O_NAOMO.out", {"format": "out", "command": "nbo"}, {"root": root})]

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        root = case.data["root"]
        data = ctx.runner.json(["nbo", str(root / "H2O_NAOMO.out"), "--json-legacy"], case.id)
        refs = reference_values(root / "mo.out")
        for orbital, tokens in enumerate(refs, 1):
            ours = composition_values(data, orbital)
            if len(tokens) != len(ours):
                rec.error(f"orbital {orbital}: {len(ours)} values vs {len(tokens)} reference values")
                return rec
            for index, (token, value) in enumerate(zip(tokens, ours), 1):
                ref, unit = numbers.parse(token)
                rec.value("nao_composition", f"orbital {orbital} value {index}", token, value,
                          abs(value - ref) <= unit, diff=abs(value - ref), unit=unit)
        return rec
