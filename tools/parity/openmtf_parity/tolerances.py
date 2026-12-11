"""refdata/tolerances.toml is the only source of criteria; rules read their constants through this module."""
from __future__ import annotations

import tomllib
from pathlib import Path

DEFAULT_PATH = Path(__file__).resolve().parents[3] / "refdata" / "tolerances.toml"


class Tolerances:
    def __init__(self, path: Path | str = DEFAULT_PATH):
        self.path = Path(path)
        self.data = tomllib.loads(self.path.read_text())
        if self.data.get("rule", {}).get("default") != "one_printed_unit":
            raise ValueError(f"{self.path}: [rule] default is not one_printed_unit")

    def section(self, dotted: str) -> dict:
        node = self.data
        for part in dotted.split("."):
            if part not in node:
                raise KeyError(f"{self.path}: no [{dotted}]")
            node = node[part]
        return node

    def get(self, dotted: str, key: str):
        sec = self.section(dotted)
        if key not in sec:
            raise KeyError(f"{self.path}: [{dotted}] has no {key}")
        return sec[key]

    def has(self, dotted: str) -> bool:
        try:
            self.section(dotted)
            return True
        except KeyError:
            return False
