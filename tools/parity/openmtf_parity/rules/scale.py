"""Scale criteria of P1/P2: [derivative_components], [orbital_values], [p2_functions], [point_report]."""
from __future__ import annotations

import math
import threading
from pathlib import Path

DATA = Path(__file__).resolve().parents[4] / "data"
RDG_PREFACTOR = 0.161620459673995  # 1/(2 (3 pi^2)^(1/3)) of the RDG formula (physics constant, not a tolerance)


class ScaleRules:
    def __init__(self, tol):
        self.deriv_rel = tol.get("derivative_components", "rel_to_scale")
        self.orbital_rel = tol.get("orbital_values", "rel_to_scale")
        self.func_rel = tol.get("p2_functions", "rel_to_scale")
        self.scale_funcs = set(tol.get("p2_functions", "applies_to_funcs"))
        self._info: dict = {}
        self._sto: dict = {}
        self._lock = threading.Lock()

    # ---- helpers that need openMTF's own values at the point
    def info(self, runner, wf):
        with self._lock:
            if wf in self._info:
                return self._info[wf]
        d = runner.json(["info", wf, "--json-legacy"])
        with self._lock:
            self._info[wf] = d
        return d

    def func_value(self, runner, wf, fn, p):
        return runner.json(["func", wf, "--func", str(fn), "--xyz", *map(repr, p), "--json-legacy"])["values"][0]

    def sto_gradsum(self, runner, wf, p):
        with self._lock:
            if not self._sto:
                for line in open(DATA / "atmrad_sto_fit.txt"):
                    if not line.startswith("#"):
                        z, _, c, e = line.split()
                        self._sto.setdefault(int(z), []).append((float(c), float(e)))
                self._sto["cut"] = {int(l.split()[0]): float(l.split()[1]) for l in open(DATA / "element_atmrhocut.txt")
                                    if not l.startswith("#")}
        total = 0.0
        for a in self.info(runner, wf)["atoms"]:
            r = math.sqrt(sum((p[i] - a["xyz"][i]) ** 2 for i in range(3)))
            if a["Z"] == 0 or r * r >= self._sto["cut"][a["Z"]] ** 2 or r == 0:
                continue
            total += sum(c * e * math.exp(-r * e) for c, e in self._sto[a["Z"]])
        return total

    def pair_scale(self, runner, wf, r1, r2):
        """(sum_i sqrt(o_i) |phi_i(r1) phi_i(r2)|)^2 / rho_alpha(r1) over alpha spin orbitals (pairfunctype 1)."""
        orbs = self.info(runner, wf)["orbitals"]
        idx = ",".join(str(i + 1) for i in range(len(orbs)))
        vals = []
        for p in (r1, r2):
            out = runner.json(["point", wf, "--xyz", *map(repr, p), "--deriv", "0", "--orbitals", idx, "--json-legacy"])
            vals.append([out["orbitals"][str(i + 1)][0] for i in range(len(orbs))])
        s = ra1 = 0.0
        for i, (_, occ, spin) in enumerate(orbs):
            if spin == 2:
                continue
            o = occ / 2 if spin == 0 else occ
            s += math.sqrt(max(o, 0.0)) * abs(vals[0][i] * vals[1][i])
            ra1 += o * vals[0][i] ** 2
        return s * s / ra1 if ra1 > 0 else math.inf

    def p2_function_bound(self, runner, wf, p, fn, orb):
        """Bound (2) of [p2_functions] from openMTF's own rho, gradient and sum_j |c_ij g_j| at point p.
        Returns inf where the bound is undefined (rho <= 0 for 13/24, no alpha density for 17)."""
        rel = self.func_rel
        if fn == 23:  # sum_i |IGM atomic gradient| = delta_g + |grad rho|
            return rel * (self.func_value(runner, wf, 23, p) + self.func_value(runner, wf, 2, p))
        if fn == 22:  # sum_i |grad of STO-fitted free-atom density| (proatmgrad itype 2)
            return rel * self.sto_gradsum(runner, wf, p)
        if fn == 17:  # reference point = refxyz default (0,0,0)
            return rel * self.pair_scale(runner, wf, [0.0, 0.0, 0.0], p)
        if fn == 14:  # as 13 with promolecular rho = |f16| and |grad| from f14; only when |grad| < rho (s = rho)
            rho = abs(self.func_value(runner, wf, 16, p))
            rdg = self.func_value(runner, wf, 14, p)
            if not (0 < rho < 0.1):  # RDGprodens returns 100 at rho >= 0.1
                return math.inf
            gn = rdg * rho ** (4.0 / 3.0) / RDG_PREFACTOR
            return RDG_PREFACTOR * rel * rho / rho ** (4.0 / 3.0) if gn < rho else math.inf
        args = ["point", wf, "--xyz", *map(repr, p), "--deriv", "1", "--json-legacy"]
        if fn in (4, 44):
            args += ["--orbitals", str(orb)]
        out = runner.json(args)
        rho = out["rho"][0]
        s = max([rho] + [abs(x) for x in out["grad"][0]])
        if fn == 2:
            return rel * s
        if fn == 13:
            return RDG_PREFACTOR * rel * s / rho ** (4 / 3) if rho > 0 else math.inf
        if fn == 24:
            return rel * s / rho ** 1.1 if rho > 0 else math.inf
        if fn == 5:
            return rel * rho
        S = out["orbital_abs_scale"][str(orb)][0]
        if fn == 4:
            return rel * S
        return 2 * abs(out["orbitals"][str(orb)][0]) * rel * S + (rel * S) ** 2
