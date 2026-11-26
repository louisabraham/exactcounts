"""Frontier of the exact rank-sum test with ties: ours (C++ harness) vs R wilcox.test.

Cases: make_case("ranks", k, n, seed) of ../tools.py (a typical draw under H0).
For each tool and k, n doubles from 16 while the median time over DRAWS
cases stays within the budget, then BISECT bisection steps. Each call runs in
its own process and is stopped after LIMIT[budget] seconds. One process at a
time per worker; at most 2 workers.

usage: python3 run.py frontier [--budget 1] [--jobs 2] [--ks 3,5,7]
       python3 run.py one TOOL K N        (TOOL = auto, dp, mitm or r)
       python3 run.py table               (frontier table and p-value check)
"""
import argparse
import json
import os
import statistics
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from tools import make_case, r_expr, run_r  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BIN = os.environ.get("BENCH_RANKS", os.path.join(HERE, "bench_ranks"))
OUT = os.path.join(HERE, "results.jsonl")
DRAWS = 3
BISECT = 4
LIMIT = {1.0: 5.0, 10.0: 15.0}
NMAX = 10**8


def run_ours(meth, case, limit):
    k = len(case["x"])
    inp = f"{k}\n{' '.join(map(str, case['x']))}\n{' '.join(map(str, case['y']))}\n"
    try:
        o = subprocess.run([BIN, meth], input=inp, capture_output=True, text=True, timeout=limit)
    except subprocess.TimeoutExpired:
        return dict(status="timeout", p=None, t=None)
    w = o.stdout.split()
    if o.returncode != 0 or len(w) < 4:
        return dict(status="error", p=None, t=None, msg=o.stderr[-200:])
    return dict(status="ok", p=float(w[0]), t=float(w[1]), work=int(w[2]), method=w[3])


def run_one(tool, k, n, seed, limit):
    case = make_case("ranks", k, n, seed)
    if tool == "r":
        return run_r(*r_expr("ranks", case), limit=limit)
    return run_ours(tool, case, limit)


def load():
    done = {}
    if os.path.exists(OUT):
        for line in open(OUT):
            d = json.loads(line)
            done[(d["tool"], d["k"], d["n"], d["limit"])] = d
    return done


def point(tool, k, n, limit, done):
    key = (tool, k, n, limit)
    if key in done:
        return done[key]
    runs = []
    for seed in range(DRAWS):
        r = run_one(tool, k, n, seed, limit)
        runs.append(r)
        if r["status"] != "ok":
            break
    ok = [r for r in runs if r["status"] == "ok"]
    d = dict(tool=tool, k=k, n=n, limit=limit,
             status="ok" if len(ok) == DRAWS else runs[-1]["status"],
             t=statistics.median(r["t"] for r in ok) if len(ok) == DRAWS else None,
             p=[r["p"] for r in runs], methods=[r.get("method") for r in runs])
    with open(OUT, "a") as f:
        f.write(json.dumps(d) + "\n")
    done[key] = d
    return d


def search(args):
    tool, k, budget = args
    limit = LIMIT[budget]
    done = load()
    good = lambda d: d["status"] == "ok" and d["t"] <= budget  # noqa: E731
    n, last_good, first_bad = 16, None, None
    while n <= NMAX:
        if good(point(tool, k, n, limit, done)):
            last_good, n = n, 2 * n
        else:
            first_bad = n
            break
    if last_good is not None and first_bad is not None:
        lo, hi = last_good, first_bad
        for _ in range(BISECT):
            mid = (lo + hi) // 2
            if mid in (lo, hi):
                break
            if good(point(tool, k, mid, limit, done)):
                lo = mid
            else:
                hi = mid
        last_good = lo
    return dict(tool=tool, k=k, budget=budget, n=last_good)


def frontier_n(rows, tool, k, budget):
    """Largest n with status ok and t <= budget, such that no smaller tested n failed."""
    pts = sorted((d["n"], d["status"] == "ok" and d["t"] <= budget) for d in rows
                 if d["tool"] == tool and d["k"] == k and d["limit"] == LIMIT[budget])
    best = None
    for n, ok in pts:
        if not ok:
            break
        best = n
    return best


def table(ks):
    rows = list(load().values())
    print("k | ours 1 s | wilcox 1 s | ours 10 s | wilcox 10 s")
    for k in map(int, ks.split(",")):
        v = [frontier_n(rows, t, k, b) for b in (1.0, 10.0) for t in ("auto", "r")]
        print(f"{k} | {v[0]} | {v[1]} | {v[2]} | {v[3]}")
    # p-values at the same (k, n, seed): ours vs R
    by = {}
    for d in rows:
        for s, p in enumerate(d["p"]):
            if p is not None:
                by.setdefault((d["k"], d["n"], s), {})[d["tool"]] = p
    rel = [abs(v["auto"] - v["r"]) / v["r"] for v in by.values() if "auto" in v and "r" in v]
    if rel:
        print(f"p-values ours vs wilcox.test: {len(rel)} cases, max relative difference {max(rel):.3g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--budget", type=float, default=1.0)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--ks", default="3,5,7,10,15,20,30,50")
    ap.add_argument("--tools", default="auto,r")
    a = ap.parse_args()
    if a.cmd == "one":
        tool, k, n = a.rest[0], int(a.rest[1]), int(a.rest[2])
        for seed in range(DRAWS):
            r = run_one(tool, k, n, seed, 15.0)
            print(seed, r, flush=True)
            if r["status"] != "ok":
                break
        return
    if a.cmd == "table":
        table(a.ks)
        return
    jobs = [(t, int(k), a.budget) for k in a.ks.split(",") for t in a.tools.split(",")]
    with ProcessPoolExecutor(min(a.jobs, 2)) as ex:
        for r in ex.map(search, jobs):
            print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
