"""Runs of the two measurements of review 5 (see README.md).

Part a: 2 x 4 and 2 x 5 tables, the last-level bypass (detail_table2k::small_2xk)
against meet in the middle (table_rxc), on the same tables. One series per
(k, stat, level, case); at each N both methods run; N doubles from 64 until a
method passes T_STOP s (or the next call is predicted to pass T_PRED s), or
N = 2^23. Output: results/pair.jsonl.

Part b: meet in the middle for tables with the four settings of the pruning
bounds (detail_rxc::bounds_option: 0 both, 1 no lower bound, 2 no upper bound,
3 neither). One series per (shape, stat, level, case, setting); N doubles from
64 until the call passes T_STOP s, stops at the time limit (MAXSEC) or at the
memory limit of rxc.hpp. Output: results/bounds.jsonl.

Part c: as part b, settings 0 and 2 only, 2 x 6 and 3 x 4 tables, p near 1e-8
and 1e-30 (does the upper bound act at small p?). Output: results/bounds.jsonl.

Cases (benchmark protocol, experiments/bench/tools.py make_case): equal row
totals, column probabilities proportional to 1 + c/k; of 9 null draws, the
one with the median statistic (p near 0.5). Cases 0, 1, 2 are the seeds 0, 1,
2. Levels 1e-3 and 1e-8: the deviation from the expected table is scaled by
s, so that the chi-square p-value with (r-1)(c-1) df is the level (as
experiments/bench/dpmitm_dev/run.py); the margins do not change. The p-value
of the call is recorded.

Each call is one process of ./driver (one thread); --jobs calls run at the
same time. Points already in the results are not computed again.

usage: python3 run.py [--part abc] [--jobs 4] [--seeds 0,1,2]
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from tools import make_case, _x2  # noqa: E402

DRIVER = os.path.join(HERE, "driver")
OUT_A = os.path.join(HERE, "results", "pair.jsonl")
OUT_B = os.path.join(HERE, "results", "bounds.jsonl")
T_STOP, T_PRED, T_KILL, MAXSEC = 10.0, 30.0, 150.0, 40.0
N0, NMAX = 64, 2**23
lock = threading.Lock()


# ------------------------------------------------------------------ cases
def scale_table(t, s):
    """E + s (t - E), rounded, with the same margins; None if a cell is < 0."""
    t = np.asarray(t, float)
    R, C = t.sum(1), t.sum(0)
    E = np.outer(R, C) / t.sum()
    y = np.rint(E + s * (t - E))
    y[:-1, -1] = R[:-1] - y[:-1, :-1].sum(1)
    y[-1, :] = C - y[:-1, :].sum(0)
    if (y < 0).any():
        return None
    return y.astype(int).tolist()


def build(shape, n, level, seed):
    """The table of the case (a list of rows), or None."""
    r, c = shape
    if r == 2:
        case = make_case("t2k", c, n, seed)
        t = [case["x"], case["y"]]
    else:
        case = make_case("rxc", (r, c), n, seed)
        t = case["table"]
    if level >= 0.5:
        return t
    df = (r - 1) * (c - 1)
    q = chi2.isf(level, df)
    x0 = _x2(t)
    if x0 <= 0:
        return None
    s = math.sqrt(q / x0)
    for _ in range(4):  # correct the rounding
        u = scale_table(t, s)
        while u is None and s > 1:
            s *= 0.95
            u = scale_table(t, s)
        if u is None:
            return None
        x2 = _x2(u)
        if x2 <= 0:
            break
        s *= math.sqrt(q / x2)
    u = scale_table(t, s)
    while u is None and s > 1:
        s *= 0.95
        u = scale_table(t, s)
    return u


def text(t):
    return f"{len(t)} {len(t[0])}\n" + "\n".join(" ".join(map(str, row)) for row in t) + "\n"


# ------------------------------------------------------------------ trace of rxc.hpp
def parse_trace(path):
    nodes, trans, fwd, bwd = [], [], [], []
    for line in open(path):
        w = line.replace(",", "").split()
        if line.startswith("discover stage"):
            nodes.append(int(w[4]))
            trans.append(int(w[9]))
        elif line.startswith("forward to"):
            fwd.append(int(w[4]))
        elif line.startswith("backward to"):
            bwd.append(int(w[4]))
    ent = fwd + bwd
    return dict(stage_nodes=nodes, stage_trans=trans, fwd=fwd, bwd=bwd, entries_total=sum(ent),
                entries_max=max(ent) if ent else 0)


def run_driver(args, txt):
    t0 = time.time()
    try:
        out = subprocess.run([DRIVER] + args, input=txt, capture_output=True, text=True, timeout=T_KILL)
    except subprocess.TimeoutExpired:
        return dict(status="killed", wall=time.time() - t0)
    d = json.loads(out.stdout) if out.stdout.strip() else dict(status="error", error=out.stderr[-300:])
    d["wall"] = time.time() - t0
    return d


# ------------------------------------------------------------------ results
def key_a(d):
    return f"{d['k']}|{d['stat']}|{d['level']}|{d['seed']}|{d['n']}|{d['method']}"


def key_b(d):
    return f"{json.dumps(d['shape'])}|{d['stat']}|{d['level']}|{d['seed']}|{d['bounds']}|{d['n']}"


def load(path, key):
    done = {}
    if os.path.exists(path):
        for line in open(path):
            d = json.loads(line)
            done[key(d)] = d
    return done


def write(path, d):
    with lock:
        with open(path, "a") as f:
            f.write(json.dumps(d) + "\n")


def next_ok(t, prev):
    """True if N can be doubled after a call of t s (prev: the time at N / 2)."""
    if t > T_STOP:
        return False
    ratio = max(2.0, t / prev) if prev and prev > 1e-3 else 2.0
    return t * ratio <= T_PRED


# ------------------------------------------------------------------ part a
def series_a(k, stat, level, seed, done):
    n, prev = N0, None
    while n <= NMAX:
        t = build((2, k), n, level, seed)
        if t is None:
            n *= 2
            continue
        ts = []
        for method in ("bypass", "mitm"):
            meta = dict(k=k, stat=stat, level=level, seed=seed, n=n, method=method)
            d = done.get(key_a(meta))
            if d is None:
                d = dict(meta, **run_driver(["pair", stat, method], text(t)))
                if d.get("status") == "ok" and not d.get("exact", True):
                    d["status"] = "inexact"
                if n <= 4096:
                    d["data"] = t
                write(OUT_A, d)
                print(f"a k={k} {stat} {level:g} seed={seed} n={n} {method}: {d['status']} t={d.get('t')} p={d.get('p')}",
                      flush=True)
            if d["status"] != "ok":
                return
            ts.append(d["t"])
        tm = max(ts)
        if not next_ok(tm, prev):
            return
        prev, n = tm, n * 2


# ------------------------------------------------------------------ part b
def series_b(shape, stat, level, seed, bounds, done):
    n, prev = N0, None
    while n <= NMAX:
        t = build(shape, n, level, seed)
        if t is None:
            n *= 2
            continue
        meta = dict(shape=list(shape), stat=stat, level=level, seed=seed, bounds=bounds, n=n)
        d = done.get(key_b(meta))
        if d is None:
            with tempfile.NamedTemporaryFile("r", suffix=".trace", delete=False) as tf:
                trace = tf.name
            d = dict(meta, **run_driver(["rxc", stat, str(bounds), trace, str(MAXSEC)], text(t)))
            if d.get("status") in ("ok", "time limit", "memory limit"):
                d.update(parse_trace(trace))
            os.unlink(trace)
            if n <= 4096:
                d["data"] = t
            write(OUT_B, d)
            print(f"b {shape} {stat} {level:g} seed={seed} bounds={bounds} n={n}: {d['status']} t={d.get('t')} "
                  f"p={d.get('p')}", flush=True)
        if d["status"] != "ok":
            return
        if not next_ok(d["t"], prev):
            return
        prev, n = d["t"], n * 2


SHAPES_B = [(2, 6), (3, 4), (3, 6), (4, 4)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="ab")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seeds", default="0,1,2")
    a = ap.parse_args()
    seeds = [int(s) for s in a.seeds.split(",")]
    jobs = []
    if "a" in a.part:
        done = load(OUT_A, key_a)
        jobs += [(series_a, (k, st, lv, sd, done)) for sd in seeds for k in (4, 5) for st in ("prob", "chisq")
                 for lv in (0.5, 1e-3, 1e-8)]
    if "b" in a.part:
        done = load(OUT_B, key_b)
        jobs += [(series_b, (sh, st, lv, sd, bo, done)) for sd in seeds for sh in SHAPES_B for st in ("prob", "chisq")
                 for lv in (0.5, 1e-3) for bo in (0, 1, 2, 3)]
    if "c" in a.part:  # does the upper bound act at small p? settings 0 and 2 only
        done = load(OUT_B, key_b)
        jobs += [(series_b, (sh, st, lv, sd, bo, done)) for sd in seeds for sh in SHAPES_B[:2]
                 for st in ("prob", "chisq") for lv in (1e-8, 1e-30) for bo in (0, 2)]
    with ThreadPoolExecutor(a.jobs) as ex:
        for f in [ex.submit(fn, *args) for fn, args in jobs]:
            f.result()


if __name__ == "__main__":
    main()
