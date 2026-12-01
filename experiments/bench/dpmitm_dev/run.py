"""Time and operation counts of the DP + MITM methods of exactcounts against n.

Series: (family, shape, stat, level). For each series, n doubles from N0
while the last call took at most 20 s and the next call is predicted to take
at most 30 s (prediction: last time x the last ratio of times). Each call is
one process of ./driver (one thread); up to --jobs series run in parallel.

Cases: experiments/bench/tools.py make_case (of 9 null draws, the median
statistic; column probabilities 1 + c/k; equal row totals). Level 0.5: that
case. Levels 1e-3 and 1e-8, tables: the deviation from the expected table is
scaled by s, so that the chi-square p-value with (r-1)(c-1) df is the level.
Rank sum: sample 1 is shifted by lam d, d_i = c_i (mid_i - (N+1)/2) / N (a
location shift; the noise of the null case stays), so that the normal
p-value is the level. The margins stay fixed; the p-value of the package is
recorded ("scale" = s or lam).

Every point is one line of results/series.jsonl; points already there are not
computed again.

usage: python3 run.py [--jobs 8] [--only t2k,rxc,ranks] [--psweep]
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
from scipy.stats import chi2, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from tools import make_case, _x2  # noqa: E402

DRIVER = os.path.join(HERE, "driver")
OUT = os.path.join(HERE, "results", "series.jsonl")
OUT_P = os.path.join(HERE, "results", "psweep.jsonl")
T_STOP, T_PRED, T_KILL = 20.0, 30.0, 150.0
LEVELS = [0.5, 1e-3, 1e-8]
SERIES = (
    [("t2k", k, st) for k in (4, 5, 6, 8, 10) for st in ("prob", "chisq")]
    + [("rxc", rc, st) for rc in ((3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (5, 5)) for st in ("prob", "chisq")]
    + [("ranks", k, "auto") for k in (3, 5, 7, 10, 20, 50)]
)
N0 = {"t2k": 64, "rxc": 32, "ranks": 32}
NMAX = 2**24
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


def rank_z(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    c = x + y
    n1, N = x.sum(), c.sum()
    mid = np.cumsum(c) - (c - 1) / 2
    W = (x * mid).sum()
    var = n1 * (N - n1) / 12 * ((N + 1) - (c**3 - c).sum() / (N * (N - 1)))
    return (W - n1 * (N + 1) / 2) / math.sqrt(var)


def shift_ranks(x, y, lam):
    """x + lam d, d_i = c_i (mid_i - mean mid) / N (a location shift of
    sample 1), rounded, with the same totals; None if out of range."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    c = x + y
    n1, N = x.sum(), c.sum()
    mid = np.cumsum(c) - (c - 1) / 2
    d = c * (mid - (N + 1) / 2) / N
    z = np.rint(x + lam * d)
    z[-1] = n1 - z[:-1].sum()
    if (z < 0).any() or (z > c).any():
        return None
    return z.astype(int).tolist(), (c - z).astype(int).tolist()


def build(fam, shape, n, level):
    """(case text for the driver, scale s, asymptotic p of the case)."""
    seed = 0
    if fam in ("t2k", "rxc"):
        case = make_case(fam, shape, n, seed)
        t = [case["x"], case["y"]] if fam == "t2k" else case["table"]
        r, c = len(t), len(t[0])
        df = (r - 1) * (c - 1)
        s = 1.0
        if level < 0.5:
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
            t = u
        txt = f"{r} {c}\n" + "\n".join(" ".join(map(str, row)) for row in t) + "\n"
        return txt, s, float(chi2.sf(_x2(t), df)), t
    case = make_case("ranks", shape, n, seed)
    x, y = case["x"], case["y"]
    s = 0.0
    if level < 0.5:
        # shift along the rank direction until the normal p-value is the level
        zt = norm.isf(level / 2)
        z0 = rank_z(x, y)
        sg = 1.0 if z0 >= 0 else -1.0
        # z is linear in lam (before rounding): slope from lam = 1 (no rounding)
        c = np.asarray(x, float) + np.asarray(y, float)
        N = c.sum()
        mid = np.cumsum(c) - (c - 1) / 2
        d = c * (mid - (N + 1) / 2) / N
        n1 = sum(x)
        var = n1 * (N - n1) / 12 * ((N + 1) - (c**3 - c).sum() / (N * (N - 1)))
        slope = float((d * mid).sum()) / math.sqrt(var)
        s = sg * (zt - abs(z0)) / slope
        u = None
        for _ in range(4):
            u = shift_ranks(x, y, s)
            while u is None and abs(s) > 1e-9:
                s *= 0.95
                u = shift_ranks(x, y, s)
            if u is None:
                return None
            s += sg * (zt - abs(rank_z(*u))) / slope
        u = shift_ranks(x, y, s)
        while u is None and abs(s) > 1e-9:
            s *= 0.95
            u = shift_ranks(x, y, s)
        if u is None:
            return None
        x, y = u
    txt = f"{len(x)}\n" + " ".join(map(str, x)) + "\n" + " ".join(map(str, y)) + "\n"
    return txt, s, float(2 * norm.sf(abs(rank_z(x, y)))), [x, y]


# ------------------------------------------------------------------ trace of rxc.hpp
def parse_trace(path):
    stages, fwd, bwd = [], [], []
    for line in open(path):
        w = line.replace(",", "").split()
        if line.startswith("discover stage"):
            # discover stage K: nodes A next nodes B transitions T t=...
            stages.append(dict(k=int(w[2].rstrip(":")), nodes=int(w[4]), next=int(w[7]), trans=int(w[9])))
        elif line.startswith("forward to"):
            fwd.append((int(w[2].rstrip(":")), int(w[4])))
        elif line.startswith("backward to"):
            bwd.append((int(w[2].rstrip(":")), int(w[4])))
    ent = [e for _, e in fwd] + [e for _, e in bwd]
    return dict(
        stage_nodes=[s["nodes"] for s in stages], stage_trans=[s["trans"] for s in stages],
        nodes_total=sum(s["nodes"] for s in stages) + (stages[-1]["next"] if stages else 0),
        trans_total=sum(s["trans"] for s in stages),
        fwd=fwd, bwd=bwd, entries_total=sum(ent), entries_max=max(ent) if ent else 0,
        join_searches=fwd[-1][1] if fwd else 1,
        join_list=bwd[-1][1] if bwd else 0,
    )


def call(fam, shape, stat, n, level):
    b = build(fam, shape, n, level)
    if b is None:
        return dict(status="nocase")
    txt, s, pasym, data = b
    with tempfile.NamedTemporaryFile("r", suffix=".trace", delete=False) as tf:
        trace = tf.name
    args = [DRIVER, "table", stat, trace] if fam != "ranks" else [DRIVER, "ranks", stat]
    t0 = time.time()
    try:
        out = subprocess.run(args, input=txt, capture_output=True, text=True, timeout=T_KILL)
    except subprocess.TimeoutExpired:
        os.unlink(trace)
        return dict(status="timeout", wall=time.time() - t0, scale=s, p_asym=pasym)
    d = json.loads(out.stdout) if out.stdout.strip() else dict(error=out.stderr[-300:])
    if fam != "ranks" and "error" not in d:
        d.update(parse_trace(trace))
    os.unlink(trace)
    d.update(status="ok" if "error" not in d else "error", wall=time.time() - t0, scale=s, p_asym=pasym)
    if n <= 4096:
        d["data"] = data
    return d


def key(d):
    return f"{d['family']}|{json.dumps(d['shape'])}|{d['stat']}|{d['level']}|{d['n']}"


def load(path):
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


def series(fam, shape, stat, level, done):
    n, prev = N0[fam], None
    while n <= NMAX:
        meta = dict(family=fam, shape=shape, stat=stat, level=level, n=n)
        d = done.get(key(meta))
        if d is None:
            d = dict(meta, **call(fam, shape, stat, n, level))
            write(OUT, d)
            print(f"{fam} {shape} {stat} {level:g} n={n}: {d['status']} t={d.get('t')} p={d.get('p')}", flush=True)
        if d["status"] == "nocase":
            n *= 2
            continue
        if d["status"] != "ok":
            return
        t = d["t"]
        if t > T_STOP:
            return
        ratio = max(2.0, t / prev) if prev and prev > 1e-3 else 2.0
        if t * ratio > T_PRED:
            return
        prev, n = t, n * 2


# p sweep at fixed n
PSWEEP = [("t2k", 6, "prob", 65536), ("t2k", 8, "prob", 4096), ("rxc", (3, 4), "prob", 1024),
          ("rxc", (3, 4), "chisq", 1024), ("rxc", (4, 4), "chisq", 128), ("rxc", (3, 3), "prob", 8192), ("ranks", 5, "auto", 2048),
          ("ranks", 20, "auto", 1024)]
PLEVELS = [0.5, 1e-1, 1e-2, 1e-3, 1e-5, 1e-8, 1e-12, 1e-16]


def psweep_one(fam, shape, stat, n, level, done):
    meta = dict(family=fam, shape=shape, stat=stat, level=level, n=n)
    if key(meta) in done:
        return
    d = dict(meta, **call(fam, shape, stat, n, level))
    write(OUT_P, d)
    print(f"psweep {fam} {shape} {stat} {level:g} n={n}: {d['status']} t={d.get('t')} p={d.get('p')}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--only", default="")
    ap.add_argument("--psweep", action="store_true")
    a = ap.parse_args()
    if a.psweep:
        done = load(OUT_P)
        jobs = [(f, list(s) if isinstance(s, tuple) else s, st, n, lv) for f, s, st, n in PSWEEP for lv in PLEVELS]
        with ThreadPoolExecutor(a.jobs) as ex:
            for f in [ex.submit(psweep_one, *j, done) for j in jobs]:
                f.result()
        return
    done = load(OUT)
    only = set(a.only.split(",")) if a.only else None
    jobs = [(f, list(s) if isinstance(s, tuple) else s, st, lv) for f, s, st in SERIES for lv in LEVELS
            if not only or f in only]
    with ThreadPoolExecutor(a.jobs) as ex:
        for f in [ex.submit(series, *j, done) for j in jobs]:
            f.result()


if __name__ == "__main__":
    main()
