#!/usr/bin/env python3
"""Measurements for the numbers of Section 3.4 (dynamic programming) and of the protocol of
Section 5.1 of paper/methods.tex. See README.md.

Usage:
  python3 benchmarks/dynamic_programming/run.py                  parts 1, 2, 3, then 4
  python3 benchmarks/dynamic_programming/run.py --part 4         part 4 only (run it again
                                                                     after a change of the library)
  options: --jobs N (at most 4; processes for the runs that are not timed),
           --wait-load L --max-wait S (part 4: wait until the 1-minute load is below L, at most
           S seconds; default 4 and 600)

Parts 1 to 3 write one line per run to results/*.jsonl and skip the runs that are already
there (delete a file to run its part again). Part 4 always runs again: it moves the old
results/protocol.jsonl to results/protocol.<date>.jsonl.

  1. Cramer-von Mises, exact lists (s3.cpp): time, largest list.
  2. Watson U^2: exact lists (k = 6, n = 100), and the grid with 1e8 cells.
  3. Multinomial X^2, k = 10, n = 1000, uniform pi: method "dp" against "mitm" (Python package).
  4. Protocol of Section 5.1: times again with one run at a time, and the first call in a new
     process (benchmarks/tools.py).
Every timed run records the load average (os.getloadavg) when it starts.
"""
import argparse
import datetime
import json
import os
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BENCH = HERE.parent
BIN = HERE / "build" / "s3"
RES = HERE / "results"
sys.path.insert(0, str(BENCH))

MAX_JOBS = 4
CALL3 = 200.0  # part 3: time limit of one call (s)


def load():
    return list(os.getloadavg())


def uptime():
    return subprocess.run(["uptime"], capture_output=True, text=True).stdout.strip()


def build():
    BIN.parent.mkdir(exist_ok=True)
    subprocess.run(["c++", "-O2", "-std=c++17", "-I", str(ROOT / "core"), str(HERE / "s3.cpp"),
                    "-o", str(BIN)], check=True)


def s3(*args, timeout=None):
    p = subprocess.run([str(BIN)] + [str(a) for a in args], capture_output=True, text=True,
                       check=True, timeout=timeout)
    return json.loads(p.stdout)


def read(path):
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            d = json.loads(line)
            out[d["key"]] = d
    return out


def append(path, d):
    with path.open("a") as f:
        f.write(json.dumps(d) + "\n")


# ------------------------------------------------------------------ parts 1 and 2 (C++)
TARGETS = [0.05, 0.5]
# part 1: (kind, k, n, n2, pi); n2: total of the second row of a 2 x k table
CVM_CASES = [("cvm", 5, 200, 0, "unif"), ("cvm", 4, 3000, 0, "unif")] + \
            [("cvm2", k, 500, 500, "unif") for k in (2, 3, 4, 5)] + \
            [("cvm", 5, 200, 0, "lin"), ("cvm", 4, 3000, 0, "lin")]  # the null of Section 5
# part 2: lists for k = 6, n = 100; grid with 1e8 cells
WATSON_LISTS = [(6, 100, "unif"), (6, 100, "lin"), (6, 100, "benford")]
WATSON_GRID = [(k, n, pi) for (k, pi) in ((12, "unif"), (9, "unif"), (9, "benford")) for n in (100, 300, 1000)]
CELLS = 1e8


def solve_cvm(case, target):
    kind, k, n, n2, pi = case
    args = [k, n, n2] if kind == "cvm2" else [k, n, pi]
    return s3(f"{kind}-solve", *args, target)["t"]


def solve_watson(kind, case, target):
    """t of the counts with p near the target. Grid: a coarse t with 1e7 cells, then a
    bisection on the middle of the bounds with 1e8 cells, in [0.7 t, 1.4 t]."""
    k, n, pi = case
    if kind == "lists":
        return s3("watson-lists-solve", k, n, pi, target)["t"]
    import math
    t0 = s3("watson-grid-solve", k, n, pi, target, CELLS)["t"]

    def logp(t):
        try:
            r = s3("watson-grid", k, n, pi, t, CELLS)
        except subprocess.CalledProcessError:  # a negative count: t too large
            return -700.0
        return math.log(max(1e-300, 0.5 * (r["grid"]["p_lower"] + r["grid"]["p_upper"])))

    lt = math.log(target)
    lo, hi = 0.7 * t0, 1.4 * t0
    plo, phi = logp(lo), logp(hi)
    for _ in range(3):
        if plo >= lt:
            break
        lo *= 0.7
        plo = logp(lo)
    for _ in range(3):
        if phi <= lt:
            break
        hi *= 1.4
        phi = logp(hi)
    best = min(((abs(plo - lt), lo), (abs(phi - lt), hi)))
    for _ in range(7):
        mid = 0.5 * (lo + hi)
        pm = logp(mid)
        best = min(best, (abs(pm - lt), mid))
        if pm > lt:
            lo = mid
        else:
            hi = mid
    return best[1]


def part1(jobs):
    path = RES / "cvm_lists.jsonl"
    done = read(path)
    todo = [(c, tg) for c in CVM_CASES for tg in TARGETS if f"{c}|{tg}" not in done]
    with ThreadPoolExecutor(jobs) as ex:  # finding t is not timed: several processes
        ts = list(ex.map(lambda a: solve_cvm(*a), todo))
    for (c, tg), t in zip(todo, ts):  # timed runs: one at a time
        kind, k, n, n2, pi = c
        ld = load()
        args = [k, n, n2, t] if kind == "cvm2" else [k, n, pi, t]
        d = s3(kind, *args)
        d.update(key=f"{c}|{tg}", target=tg, load=ld)
        append(path, d)
        print(f"cvm {c} p~{tg}: p = {d['default']['p']:.3g}, {d['seconds_default'] * 1e3:.2f} ms, "
              f"largest list {d['max_state']}, step {d['max_step']}", flush=True)


def part2(jobs):
    path = RES / "watson.jsonl"
    done = read(path)
    todo = [("lists", c, tg) for c in WATSON_LISTS for tg in TARGETS] + \
           [("grid", c, tg) for c in WATSON_GRID for tg in TARGETS]
    todo = [a for a in todo if f"{a[0]}|{a[1]}|{a[2]}" not in done]
    with ThreadPoolExecutor(jobs) as ex:
        ts = list(ex.map(lambda a: solve_watson(*a), todo))
    for (kind, c, tg), t in zip(todo, ts):
        k, n, pi = c
        ld = load()
        if kind == "lists":
            d = s3("watson-lists", k, n, pi, t)
        else:
            d = s3("watson-grid", k, n, pi, t, CELLS)
        d.update(key=f"{kind}|{c}|{tg}", target=tg, load=ld)
        append(path, d)
        if kind == "lists":
            print(f"watson lists {c} p~{tg}: p = {d['default']['p']:.3g} ({d['default']['method']}), "
                  f"{d['seconds_default']:.3f} s, lists alone {d['seconds_lists']:.3f} s", flush=True)
        else:
            print(f"watson grid {c} p~{tg}: [{d['grid']['p_lower']:.4g}, {d['grid']['p_upper']:.4g}] "
                  f"width {d['width']:.3g}, {d['seconds']:.2f} s", flush=True)


# ------------------------------------------------------------------ part 3 (Python package)
K3, N3 = 10, 1000
TARGETS3 = [0.5, 0.05, 1e-3, 1e-6]


def counts3(t):
    """Uniform pi: the expected counts plus t sqrt(n / k) times a pattern; the last cell
    takes the rest."""
    e = N3 / K3
    u = [1.0, 0.5] + [0.0] * (K3 - 4) + [-0.5, 0.0]
    x = [max(0, round(e + t * v * e ** 0.5)) for v in u]
    x[-1] += N3 - sum(x)
    return x


def child_solve3(target):
    """t with the p of method "dp" (exact for this case) nearest to the target."""
    import math

    import exactcounts as ec
    p = [1.0 / K3] * K3

    def logp(t):
        x = counts3(t)
        if min(x) < 0:
            return -700.0
        return math.log(max(1e-300, ec.multinomial_test(x, p, "chisq", method="dp").pvalue))

    lt = math.log(target)
    lo, hi = 0.0, 12.0
    plo, phi = logp(lo), logp(hi)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        pm = logp(mid)
        if pm > lt:
            lo, plo = mid, pm
        else:
            hi, phi = mid, pm
        if hi - lo < 1e-3:
            break
    return lo if abs(plo - lt) < abs(phi - lt) else hi


def child_time3(method, x):
    """One method in this new process: the first call, then the protocol of tools.py."""
    import exactcounts as ec
    from tools import _timed
    p = [1.0 / K3] * K3
    # the time limit of part 3 (the default of the library is 60 s)
    f = lambda: ec.multinomial_test(x, p, "chisq", method=method, max_seconds=CALL3)  # noqa: E731
    t0 = time.perf_counter()
    try:
        r = f()
    except RuntimeError:  # method 'mitm' did not end within CALL3
        return {"status": "timeout"}
    first = time.perf_counter() - t0
    if first > 0.5:
        t = first
    else:
        r, t = _timed(f)
    return dict(p=r.pvalue, p_lower=r.p_lower, p_upper=r.p_upper, exact=bool(r.exact), method=r.method,
                first=first, seconds=t)


def child(args):
    """python3 run.py --child <name> <json args>: prints one JSON line."""
    name, a = args[0], json.loads(args[1])
    out = {"solve3": child_solve3, "time3": child_time3, "cold": child_cold}[name](*a)
    print(json.dumps(out))


def run_child(name, *a, timeout=None):
    p = subprocess.run([sys.executable, str(Path(__file__)), "--child", name, json.dumps(a)],
                       capture_output=True, text=True, timeout=timeout, cwd=str(BENCH))
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-500:])
    return json.loads(p.stdout.strip().splitlines()[-1])


def part3(jobs):
    path = RES / "mult_dp.jsonl"
    done = read(path)
    todo = [tg for tg in TARGETS3 if any(f"{tg}|{m}" not in done for m in ("dp", "mitm"))]
    with ThreadPoolExecutor(jobs) as ex:
        ts = list(ex.map(lambda tg: run_child("solve3", tg), todo))
    for tg, t in zip(todo, ts):
        x = counts3(t)
        for m in ("dp", "mitm"):
            key = f"{tg}|{m}"
            if key in done:
                continue
            ld = load()
            t0 = time.time()
            try:
                d = run_child("time3", m, x, timeout=CALL3 + 5)
                d.setdefault("status", "ok")
            except subprocess.TimeoutExpired:
                d = dict(status="timeout")
            d.update(key=key, target=tg, method_arg=m, x=x, k=K3, n=N3, load=ld, wall=time.time() - t0)
            append(path, d)
            done[key] = d
            print(f"X^2 k = 10, n = 1000, p~{tg}, {m}: {d.get('status')} p = {d.get('p')}, exact {d.get('exact')}, "
                  f"{d.get('seconds')} s (first call {d.get('first')} s)", flush=True)


# ------------------------------------------------------------------ part 4 (protocol)
# points of benchmarks/results/frontier.jsonl: (family, shape, tool, n)
POINTS = [
    ("gof", 3, "ours", 8388608),     # below 1 ms; k = 3: set-up of the log tables at a new n
    ("gof", 4, "ours", 8388608),
    ("gof", 10, "ours", 128),
    ("gof", 8, "ours", 4096),
    ("gof", 5, "existing", 2048),
    ("gof", 8, "existing", 128),
    ("t2k", 3, "ours", 8388608),
    ("t2k", 6, "ours", 2048),
    ("t2k", 5, "ours", 65536),
    ("t2k", 2, "existing", 1048576),
    ("t2k", 8, "existing", 512),
    ("rxc", [3, 3], "ours", 16384),
    ("rxc", [3, 4], "existing", 512),
    ("rxc", [4, 4], "existing", 128),
]
SEEDS = [0, 1, 2]
COLD_REPEATS = 3  # new processes per case


def stored_time(fam, shape, tool, n):
    for line in open(BENCH / "results" / "frontier.jsonl"):
        d = json.loads(line)
        if d["family"] == fam and d["shape"] == shape and d["tool"] == tool and d["n"] == n:
            return d["t"], d["p"]
    raise KeyError((fam, shape, tool, n))


def child_cold(family, case):
    """Our tool in this new process: the time of the first call after the import, then of
    the second call."""
    import exactcounts  # noqa: F401
    from tools import _ours
    t0 = time.perf_counter()
    v = _ours(family, case)
    t1 = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ours(family, case)
    t2 = time.perf_counter() - t0
    return dict(p=v, first=t1, second=t2)


R_COLD = """
t0 <- Sys.time(); v <- ({expr}); t1 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
t0 <- Sys.time(); v2 <- ({expr}); t2 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("OK", sprintf("%.17g", c(v, t1, t2)), "\\n")
"""


def cold_r(family, case):
    """The existing R tool in a new R process: the first call after library() (and, for
    fisher.test, with the workspace that the protocol chooses, found in another process)."""
    from tools import r_expr
    setup, expr = r_expr(family, case)
    if family in ("t2k", "rxc"):
        o = subprocess.run(["Rscript", "--vanilla", "-e", setup + "\ncat('WS', ws, '\\n')"],
                           capture_output=True, text=True, timeout=60)
        ws = float(o.stdout.split()[1])
        setup = setup.split("\n")[0] + f"\nws <- {ws:g}"
    o = subprocess.run(["Rscript", "--vanilla", "-e", setup + "\n" + R_COLD.format(expr=expr)],
                       capture_output=True, text=True, timeout=60)
    w = o.stdout.split()
    if not w or w[0] != "OK":
        return dict(status="error", msg=o.stderr[-300:])
    return dict(status="ok", p=float(w[1]), first=float(w[2]), second=float(w[3]))


def wait_load(limit, max_wait):
    t0 = time.time()
    while load()[0] >= limit and time.time() - t0 < max_wait:
        time.sleep(15)
    return time.time() - t0


def part4(wait_limit, max_wait):
    from tools import CALL_LIMIT, make_case, run_tool
    path = RES / "protocol.jsonl"
    if path.exists():
        stamp = datetime.datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y%m%d-%H%M%S")
        path.rename(RES / f"protocol.{stamp}.jsonl")
    waited = wait_load(wait_limit, max_wait)
    # this process does not import exactcounts: the children that run_tool forks import it,
    # as in frontier.py
    from importlib.metadata import version
    head = dict(key="meta", version=version("exactcounts"), waited=waited, uptime=uptime(),
                date=datetime.datetime.now().isoformat(timespec="seconds"))
    append(path, head)
    print(f"part 4: waited {waited:.0f} s; {head['uptime']}", flush=True)
    for fam, shape, tool, n in POINTS:
        t_old, p_old = stored_time(fam, shape, tool, n)
        cases = [make_case(fam, shape, n, s) for s in SEEDS]
        # (a) the protocol, one run at a time
        up_a = uptime()
        runs = [run_tool(fam, tool, c, CALL_LIMIT) for c in cases]
        ok = all(r["status"] == "ok" for r in runs)
        t_new = statistics.median(r["t"] for r in runs) if ok else None
        # (b) the first call in a new process
        up_b = uptime()
        cold = []
        for c in cases:
            reps = []
            for _ in range(COLD_REPEATS):
                r = run_child("cold", fam, c, timeout=120) if tool == "ours" else cold_r(fam, c)
                reps.append(r)
            cold.append(reps)
        firsts = [statistics.median(r["first"] for r in reps) for reps in cold]
        seconds = [statistics.median(r["second"] for r in reps) for reps in cold]
        # first call / time of the protocol, for each case, then the median of the 3 cases
        per_case = [f / r["t"] for f, r in zip(firsts, runs)] if ok else None
        d = dict(key=f"{fam}|{json.dumps(shape)}|{tool}|{n}", family=fam, shape=shape, tool=tool, n=n,
                 t_stored=t_old, t_now=t_new, ratio=(t_new / t_old) if ok else None,
                 runs=runs, p_stored=p_old, uptime_a=up_a, uptime_b=up_b, cold=cold,
                 t_first=statistics.median(firsts), t_second=statistics.median(seconds),
                 cold_ratio=statistics.median(per_case) if ok else None, cold_ratios=per_case)
        append(path, d)
        print(f"{fam} {shape} {tool} n={n}: stored {t_old:.4g} s, now {t_new:.4g} s (x{d['ratio']:.2f}); "
              f"first call {d['t_first']:.4g} s (x{d['cold_ratio']:.2f} of the protocol), "
              f"second {d['t_second']:.4g} s", flush=True)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        sys.path.insert(0, str(BENCH))
        child(sys.argv[2:])
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="1,2,3,4")
    ap.add_argument("--jobs", type=int, default=MAX_JOBS)
    ap.add_argument("--wait-load", type=float, default=4.0)
    ap.add_argument("--max-wait", type=float, default=600.0)
    a = ap.parse_args()
    jobs = max(1, min(a.jobs, MAX_JOBS))
    parts = a.part.split(",")
    RES.mkdir(exist_ok=True)
    build()
    print(uptime(), flush=True)
    if "1" in parts:
        part1(jobs)
    if "2" in parts:
        part2(jobs)
    if "3" in parts:
        part3(jobs)
    if "4" in parts:
        part4(a.wait_load, a.max_wait)


if __name__ == "__main__":
    main()
