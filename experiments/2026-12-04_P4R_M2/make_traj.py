"""Water dimer trajectory (4 frames, Angstrom) for aNCI / aIGM reference runs: deterministic displacements."""
import math, os
HERE = os.path.dirname(os.path.abspath(__file__))
base = [("O", -1.551007, -0.114520, 0.000000), ("H", -1.934259, 0.762503, 0.000000), ("H", -0.599677, 0.040712, 0.000000),
        ("O", 1.350625, 0.111469, 0.000000), ("H", 1.680398, -0.373741, -0.758561), ("H", 1.680398, -0.373741, 0.758561)]
with open(os.path.join(HERE, "gen", "waterdimer_traj.xyz"), "w") as f:
    for t in range(4):
        f.write(f"{len(base)}\nframe {t + 1}\n")
        for i, (el, x, y, z) in enumerate(base):
            dx = 0.06 * math.sin(1.3 * t + 0.7 * i)
            dy = 0.05 * math.cos(0.9 * t + 1.1 * i)
            dz = 0.04 * math.sin(0.5 * t + 1.9 * i)
            f.write(f"{el:2s}{x + dx:14.6f}{y + dy:14.6f}{z + dz:14.6f}\n")
