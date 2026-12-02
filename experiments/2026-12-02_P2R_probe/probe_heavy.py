#!/usr/bin/env python3
"""P2-R probe (heavy): GC.wfn, expensive functions. Smoke only, one run."""
import sys, time
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
exec(open(__file__.replace("probe_heavy.py", "probe.py")).read().split("def main():")[0])
T0 = time.time(); log(f"START heavy nt={NT}")
f = "GC.wfn"; d = WORK / f
for tag, s in [("integrate f1", "100\n4\n1\n0\nq\nq\n"), ("integrate f12 ESP", "100\n4\n12\n0\nq\nq\n"),
               ("integrate f20 EDR", "100\n4\n20\n0.85\n0\nq\nq\n"), ("cube low f12 ESP", "5\n12\n1\n2\n0\nq\nq\n"),
               ("cube low f1", "5\n1\n1\n2\n0\nq\nq\n")]:
    run(f"{f} {tag}", EX / f, s, d / tag.replace(" ", "_"))
log(f"END total {time.time()-T0:.1f}s")
