#!/usr/bin/env python3
"""Compare numbers of two Multiwfn-style text outputs in order.

Usage: cmp_numbers.py REF CPP [--start REGEX] [--end REGEX] [--skip REGEX ...]
Lines matching --skip (in either file) are dropped; remaining numbers are compared one by one.
Tolerance per value: 1 unit of the last printed digit of the reference value (refdata/tolerances.toml rule);
Fortran asterisk fields must match exactly.
"""
import re, sys, argparse

NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?|\*{3,}')

def load(path, start, end, skips):
    t = re.sub(r'\x1b\[[0-9;]*m', '', open(path, errors='replace').read()).splitlines()
    out, on = [], start is None
    for line in t:
        if not on and start and re.search(start, line):
            on = True
        if not on:
            continue
        if end and re.search(end, line):
            break
        if any(re.search(s, line) for s in skips) or 'Progress' in line:
            continue
        for m in NUM.finditer(line):
            out.append((m.group(0), line))
    return out

ap = argparse.ArgumentParser()
ap.add_argument('ref'); ap.add_argument('cpp')
ap.add_argument('--start'); ap.add_argument('--end'); ap.add_argument('--skip', action='append', default=[])
a = ap.parse_args()
R = load(a.ref, a.start, a.end, a.skip)
C = load(a.cpp, a.start, a.end, a.skip)
bad = 0
for i, ((r, rl), (c, cl)) in enumerate(zip(R, C)):
    if '*' in r or '*' in c:
        ok = r == c
    else:
        rv = float(r.replace('D', 'E').replace('d', 'e')); cv = float(c.replace('D', 'E').replace('d', 'e'))
        mant = re.split(r'[EeDd]', r)[0]
        dec = len(mant.split('.')[1]) if '.' in mant else 0
        exp = int(re.split(r'[EeDd]', r)[1]) if re.search(r'[EeDd]', r) else 0
        unit = 10.0 ** (exp - dec)
        ok = round(abs(rv - cv) / unit, 6) <= 1.0  # at most 1 unit of the last printed digit
    if not ok:
        bad += 1
        if bad <= 25:
            print(f'#{i}: ref {r!r} cpp {c!r}\n   ref| {rl.strip()}\n   cpp| {cl.strip()}')
print(f'values ref={len(R)} cpp={len(C)} compared={min(len(R), len(C))} failed={bad}')
sys.exit(1 if bad or len(R) != len(C) else 0)
