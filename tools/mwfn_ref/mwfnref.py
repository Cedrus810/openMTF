#!/usr/bin/env python3
"""openMTF P0 reference runner: drive the original Multiwfn binary via stdin, extract numbers.

Usage:
  python3 -I tools/mwfn_ref/mwfnref.py run CASE.toml|DIR [...] [--force] [--budget N] [--timeout S]
  python3 -I tools/mwfn_ref/mwfnref.py reextract CASE.toml|DIR [...]   # re-extract from saved stdout.txt, no rerun

Case TOML fields:
  name          unique case name (output dir refdata/runs/<name>/nt<N>/)
  wavefunction  path (absolute, or relative to the openMTF root)
  stdin         text fed to Multiwfn (must end with enough "q" lines to exit)
  nthreads      list of thread counts, e.g. [1]
  files         optional table {filename = "content"}: written into the output dir (= Multiwfn cwd) before
                the run, e.g. a point list that stdin refers to by relative name (P2-R)
  rules         name of a rule set in tools/mwfn_ref/rules.toml (preferred), or inline:
  [[extract]]   name = "...", pattern = '<python regex, re.M>', kind = "num" | "text"
                num  (default): every match -> all numbers in all capture groups, {"raw": [...], "val": [...]}
                text:           every match -> list of capture groups as strings

Outputs per (case, nt): stdout.txt, values.json, meta.json.  values.json existing => skipped.
No window is ever opened: DISPLAY is removed from the environment, settings.ini has isilent=1.
"""
import argparse, datetime as dt, json, os, re, subprocess, sys, threading, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = ROOT / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux"
BINARY = BIN_DIR / "Multiwfn"
LOADER = "/lib64/ld-linux-x86-64.so.2"   # binary has no exec bit; do not chmod user files
SETTINGS = ROOT / "refdata" / "settings.ini"
RUNS = ROOT / "refdata" / "runs"
LOGS = ROOT / "refdata" / "logs"
RULES = Path(__file__).resolve().parent / "rules.toml"
OMP_STACKSIZE = "200M"
# Fortran E format drops the exponent letter for 3-digit exponents: "0.1231098109-103" = 0.1231098109E-103
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?")
NOISE = re.compile(r"Detect OpenMP Loop")

_log_lock = threading.Lock()
_logf = None
noise_count = 0


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(msg):
    line = f"[{ts()}] {msg}"
    with _log_lock:
        print(line, flush=True)
        if _logf:
            _logf.write(line + "\n"); _logf.flush()


def load_case(path):
    with open(path, "rb") as f:
        c = tomllib.load(f)
    for k in ("name", "wavefunction", "stdin", "nthreads"):
        if k not in c:
            raise ValueError(f"{path}: missing field '{k}'")
    wf = Path(c["wavefunction"])
    c["wavefunction"] = str(wf if wf.is_absolute() else ROOT / wf)
    c["_file"] = str(path)
    if "rules" in c:
        with open(RULES, "rb") as f:
            c["extract"] = tomllib.load(f)[c["rules"]]
    c.setdefault("extract", [])
    return c


def fortran_float(s):
    s = s.replace("D", "E").replace("d", "e")
    m = re.match(r"^([-+]?(?:\d+\.\d*|\.\d+|\d+))([-+]\d{3})$", s)
    return float(m.group(1) + "E" + m.group(2)) if m else float(s)


def extract(text, rules):
    out = {}
    for r in rules:
        rx = re.compile(r["pattern"], re.M)
        matches = []
        for m in rx.finditer(text):
            groups = m.groups() or (m.group(0),)
            if r.get("kind", "num") == "text":   # keep capture groups verbatim (stripped)
                matches.append([None if g is None else g.strip() for g in groups])
                continue
            raw = [s for g in groups if g is not None for s in NUM.findall(g)]
            matches.append({"raw": raw, "val": [fortran_float(s) for s in raw]})
        out[r["name"]] = matches
    return out


def run_one(case, nt, force, timeout):
    global noise_count
    outdir = RUNS / case["name"] / f"nt{nt}"
    vfile = outdir / "values.json"
    if vfile.exists() and not force:
        log(f"skip  {case['name']} nt={nt} (values.json exists)")
        return "skip"
    outdir.mkdir(parents=True, exist_ok=True)
    for fname, content in case.get("files", {}).items():
        (outdir / fname).write_text(content)
    settings = ROOT / case.get("settings", "refdata/settings.ini")
    cmd = [LOADER, str(BINARY), case["wavefunction"], "-nt", str(nt), "-set", str(settings)]
    env = {k: v for k, v in os.environ.items() if k != "DISPLAY"}
    env.update(OMP_STACKSIZE=OMP_STACKSIZE, OMP_NUM_THREADS=str(nt), MKL_NUM_THREADS=str(nt))
    t0 = time.time(); start = ts()
    status, rc = "ok", None
    try:
        p = subprocess.run(cmd, input=case["stdin"], capture_output=True, text=True,
                           errors="replace", cwd=outdir, env=env, timeout=timeout)
        rc, text = p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired as e:
        status = "timeout"
        text = (e.stdout or b"").decode(errors="replace") if isinstance(e.stdout, bytes) else (e.stdout or "")
    elapsed = time.time() - t0
    n_noise = len(NOISE.findall(text))
    if n_noise:
        with _log_lock:
            noise_count += n_noise
    (outdir / "stdout.txt").write_text(text)
    if status == "ok" and rc != 0:
        status = f"exit{rc}"
    if status == "ok" and "Loaded " not in text:
        status = "load_failed"
    ver = re.search(r"Version (\S+)", text)
    meta = dict(case=case["name"], case_file=case["_file"], wavefunction=case["wavefunction"],
                cmd=cmd, cwd=str(outdir), nthreads=nt, OMP_STACKSIZE=OMP_STACKSIZE,
                version=ver.group(1) if ver else None, start=start, end=ts(),
                elapsed_s=round(elapsed, 3), returncode=rc, status=status)
    (outdir / "meta.json").write_text(json.dumps(meta, indent=1))
    if status != "ok":
        if vfile.exists():
            vfile.unlink()
        log(f"FAIL  {case['name']} nt={nt} status={status} {elapsed:.1f}s")
        return status
    vfile.write_text(json.dumps(extract(text, case["extract"]), indent=0))
    log(f"done  {case['name']} nt={nt} {elapsed:.1f}s")
    return "ok"


def main():
    global _logf
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("cases", nargs="+")
    r.add_argument("--force", action="store_true")
    r.add_argument("--budget", type=int, default=32, help="total threads in flight (<= physical cores)")
    r.add_argument("--timeout", type=float, default=900)
    x = sub.add_parser("reextract")
    x.add_argument("cases", nargs="+")
    a = ap.parse_args()

    files = []
    for c in a.cases:
        p = Path(c)
        files += sorted(p.rglob("*.toml")) if p.is_dir() else [p]
    # NFS readdir here can return the same entry several times -> dedupe, else the same case runs
    # concurrently into one output dir (seen 2026-12-01: 381 listed for 199 files)
    files = sorted({f.resolve() for f in files})
    cases = [load_case(f) for f in files]
    names = [c["name"] for c in cases]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        sys.exit(f"duplicate case names: {sorted(dup)[:5]}")
    if a.cmd == "reextract":
        n = bad = 0
        for c in cases:
            for nt in c["nthreads"]:
                d = RUNS / c["name"] / f"nt{nt}"
                if not (d / "meta.json").exists():
                    continue
                if json.loads((d / "meta.json").read_text())["status"] != "ok":
                    bad += 1; continue
                (d / "values.json").write_text(json.dumps(extract((d / "stdout.txt").read_text(), c["extract"]), indent=0))
                n += 1
        print(f"re-extracted {n} runs ({bad} non-ok runs left untouched)")
        return 0
    tasks = [(c, nt) for c in cases for nt in c["nthreads"]]
    if any(nt > a.budget for _, nt in tasks):
        sys.exit(f"a task needs more threads than --budget {a.budget}")

    LOGS.mkdir(parents=True, exist_ok=True)
    _logf = open(LOGS / f"run_{dt.datetime.now():%Y%m%d_%H%M%S}.log", "w")
    T0 = time.time()
    log(f"START {len(cases)} cases, {len(tasks)} tasks, budget={a.budget} threads, binary={BINARY}")

    cv = threading.Condition(); used = [0]

    def worker(task):
        c, nt = task
        with cv:
            cv.wait_for(lambda: used[0] + nt <= a.budget)
            used[0] += nt
        try:
            return run_one(c, nt, a.force, a.timeout)
        except Exception as e:  # keep going; report at the end
            log(f"ERROR {c['name']} nt={nt}: {e!r}")
            return "error"
        finally:
            with cv:
                used[0] -= nt; cv.notify_all()

    with ThreadPoolExecutor(max_workers=a.budget) as ex:
        res = list(ex.map(worker, tasks))
    summary = {k: res.count(k) for k in sorted(set(res))}
    if noise_count:
        log(f"(filtered {noise_count} 'Detect OpenMP Loop' warnings)")
    log(f"END   {summary}  total {time.time() - T0:.1f}s")
    return 0 if all(x in ("ok", "skip") for x in res) else 1


if __name__ == "__main__":
    sys.exit(main())
