"""Runs the ablation of Barnard's test; every measure is one line of results.jsonl.

usage: python3 experiments/bench/unconditional_ablation/run.py [time] [quality] [large]   (default: all three)

time     time per p-value against n for each cell, on the cases and with the timing of ../tools.py
quality  900 random tables (generator and seed of core/tests/compare_unconditional.py), all alternatives,
         both variances, and Boschloo's one-sided tests: p-value of each cell against the reference maximum
large    the cases of the benchmark at larger n, our sum: the two optimizers (and SciPy's with more points, ours with
         6 refined local maxima) against the reference maximum

A run of one part replaces the lines of this part in results.jsonl.
"""
import json
import math
import os
import platform
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")]
import cells as C  # noqa: E402
from tools import make_case, run_python  # noqa: E402

OUT = os.path.join(C.HERE, "results.jsonl")
ALL = {**C.CELLS, **C.EXTRA}
CASES = 5          # cases per n; the first 3 are those of the benchmark of the paper
BUDGET = 10.0      # a cell stops at the first n whose median time is above this
LIMIT = 30.0       # a call is stopped after this time
NMAX = 2 ** 22
TIME_JOBS, JOBS = 4, 8
G, SLACK = 20000, 1e-3   # reference: points per grid, local maxima that are refined
SHGO_N = [64, 128, 256, 512]   # SciPy's optimizer with more points than the 32 of barnard_exact


def package(name, table, test="pooled", alt="two-sided"):
    """The public functions of the two packages."""
    if name == "scipy":
        from scipy.stats import barnard_exact, boschloo_exact
        if test == "boschloo":
            return float(boschloo_exact(table, alternative=alt).pvalue)
        return float(barnard_exact(table, alternative=alt, pooled=test == "pooled").pvalue)
    import exactcounts as ec
    if test == "boschloo":
        return ec.boschloo_test(table, alt).pvalue
    return ec.barnard_test(table, alt, pooled=test == "pooled").pvalue


# ------------------------------------------------------------------ time
def profile(cell, table):
    """(time to build the sum, time inside the sum or None, number of values of theta), one call."""
    S, opt = ALL[cell]
    t0 = time.perf_counter()
    s = S(table)
    setup = time.perf_counter() - t0
    if opt is C.opt_core:
        opt(s)
        return setup, None, C.lib().sum_count(s.h)
    k = C.Counter(s)
    opt(s)
    return setup, k.seconds, k.calls


def time_one(a):
    name, n, seed = a
    table = make_case("barnard", 2, n, seed)["table"]
    if name.startswith("package:"):
        return dict(run_python(package, (name[8:], table), LIMIT), prof=None)
    r = run_python(C.run_cell, (name, table), LIMIT)
    r["prof"] = profile(name, table) if r["status"] == "ok" and r["t"] < BUDGET else None
    return r


def part_time(write):
    active = list(ALL) + ["package:scipy", "package:ours"]
    n = 64
    with ProcessPoolExecutor(TIME_JOBS) as ex:
        while active and n <= NMAX:
            # one case after the other, all the cells of a case together: they share the state of the machine
            jobs = [(c, n, s) for s in range(CASES) for c in active]
            res = dict(zip(jobs, ex.map(time_one, jobs)))
            for c in list(active):
                rs = [res[c, n, s] for s in range(CASES)]
                ok = all(r["status"] == "ok" for r in rs)
                t = statistics.median(r["t"] for r in rs) if ok else None
                pr = [r["prof"] for r in rs if r["prof"]]
                med = [None if not pr or pr[0][i] is None else statistics.median(p[i] for p in pr) for i in range(3)]
                write(dict(kind="time", cell=c, n=n, status="ok" if ok else "timeout", t=t, times=[r["t"] for r in rs],
                           p=[r["p"] for r in rs], setup=med[0], in_sum=med[1], calls=med[2]))
                if not ok or t > BUDGET:
                    active.remove(c)
            print(time.strftime("%H:%M:%S"), "n", n, "done; load", os.getloadavg()[0], flush=True)
            n *= 2


# ------------------------------------------------------------------ quality
def random_tables(m, seed=0):
    """The generator of compare_unconditional.compare: its 100 tables are the first 100 here."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(m):
        n1, n2 = (int(v) for v in rng.integers(5, 201, 2))
        p1 = rng.uniform(0.05, 0.95)
        p2 = p1 if rng.random() < 0.5 else rng.uniform(0.05, 0.95)
        x1, x2 = int(rng.binomial(n1, p1)), int(rng.binomial(n2, p2))
        out.append([[x1, x2], [n1 - x1, n2 - x2]])
    return out


def quality_one(a):
    i, table, test, alt = a
    p, calls = {}, {}
    for c in C.CELLS:
        S, opt = ALL[c]
        s = S(table, test, alt)
        if opt is C.opt_core:
            p[c] = C.pvalue(opt(s))
            calls[c] = C.lib().sum_count(s.h)
        else:
            k = C.Counter(s)
            p[c] = C.pvalue(opt(s))
            calls[c] = k.calls
    s = C.OurSum(table, test, alt)
    more = {}
    for n in SHGO_N:
        k = C.Counter(s1 := C.OurSum(table, test, alt))
        more[n] = [C.pvalue(C.opt_shgo(s1, n)), k.calls]
    ref, theta = s.reference(G, SLACK)
    return dict(kind="quality", i=i, table=table, test=test, alt=alt, ref=C.pvalue(ref), theta=theta, p=p, calls=calls,
                shgo=more, same_set=bool((s.index == C.SciPySum(table, test, alt).index).all()),
                p_scipy=package("scipy", table, test, alt), p_ours=package("ours", table, test, alt))


def part_quality(write):
    jobs = [(i, t, test, alt) for i, t in enumerate(random_tables(900)) for test, alts in
            (("pooled", C.ALTS), ("unpooled", C.ALTS), ("boschloo", ("less", "greater"))) for alt in alts]
    t0 = time.time()
    with ProcessPoolExecutor(JOBS) as ex:
        for j, r in enumerate(ex.map(quality_one, jobs, chunksize=8), 1):
            write(r)
            if j in (200, 1000, 3000, 5000):
                left = (time.time() - t0) * (len(jobs) - j) / j
                print(f"{j}/{len(jobs)} calls; {left:.0f} s left, end about",
                      time.strftime("%H:%M:%S", time.localtime(time.time() + left)), flush=True)


SHGO_LARGE = [128, 256, 512, 2048]
LARGE_CASES = 100


def large_one(a):
    n, seed = a
    table = make_case("barnard", 2, n, seed)["table"]
    s = C.OurSum(table)
    # all with our sum: the two optimizers, SciPy's with more points, ours with 6 refined local maxima, the old choice
    runs = {"shgo 32": C.opt_shgo, "ours": C.opt_core, "ours, 6 refined": lambda s: C.opt_grid(s, refined=6)}
    for m in SHGO_LARGE:
        runs[f"shgo {m}"] = lambda s, m=m: C.opt_shgo(s, m)
    p, calls = {}, {}
    for name, opt in runs.items():
        before = C.lib().sum_count(s.h)
        p[name] = C.pvalue(opt(s))
        calls[name] = C.lib().sum_count(s.h) - before
    ref, theta = s.reference(G, SLACK)
    return dict(kind="large", n=n, seed=seed, table=table, p=p, calls=calls, ref=C.pvalue(ref), theta=theta)


def part_large(write):
    jobs = [(n, s) for n in (64, 256, 1024, 4096, 16384, 65536) for s in range(LARGE_CASES)]
    with ProcessPoolExecutor(JOBS) as ex:
        for r in ex.map(large_one, jobs):
            write(r)


def main():
    parts = {"time": part_time, "quality": part_quality, "large": part_large}
    todo = sys.argv[1:] or list(parts)
    C.build()
    old = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
    import scipy
    for part in todo:
        t0, rows = time.time(), []
        print(time.strftime("%H:%M:%S"), part, "starts", flush=True)
        load = os.getloadavg()[0]
        parts[part](rows.append)
        meta = dict(kind="meta", part=part, scipy=scipy.__version__, numpy=np.__version__, python=platform.python_version(),
                    machine=platform.machine(), system=platform.platform(), date=time.strftime("%Y-%m-%d %H:%M"),
                    seconds=round(time.time() - t0), load_at_start=round(load, 1), load_at_end=round(os.getloadavg()[0], 1))
        old = [r for r in old if r["kind"] != part and not (r["kind"] == "meta" and r["part"] == part)] + [meta] + rows
        with open(OUT, "w") as f:
            f.writelines(json.dumps(r) + "\n" for r in old)
        print(time.strftime("%H:%M:%S"), part, "done in", meta["seconds"], "s", flush=True)


if __name__ == "__main__":
    main()
