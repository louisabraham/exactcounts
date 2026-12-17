"""Cases at small p for the benchmark, and their exact p-values.

For each shape and each target p (0.05, 1e-8, 1e-20), an observation with p
near the target (the p-values of the candidates come from our tool):
* multinomial tests: x = base + s1 A + s2 B, with base the counts nearest to
  n pi, A one count from each of the last k/2 categories to each of the
  first k/2, and B one count from the last category to the first (k = 3:
  to the second); the candidates are the pairs (s1, s2), |s2| <= 6;
* tables: a path from the table nearest to the expected one, where each step
  is the 2 x 2 move (+1, -1, -1, +1) that makes X^2 largest; the candidates
  are the tables of the path and their neighbours (one move away).
The candidate nearest to the target on the log scale is taken. The exact
p-value comes from build/enum_exact (full enumeration, exact integers). If
some outcome is a near tie (less extreme, but inside the margin of
common.py), the next candidate is taken. The exact p-values are kept in
results/enum_cache.json, so a second run takes a few seconds.

Multinomial tests: Pearson X^2, null probabilities a_i / 2^m (exact in
floating point), close to the probabilities 1 + c/k of the benchmark.
Tables: Fisher-Freeman-Halton (order by probability), equal row totals,
column totals in the proportions 1 + c/k.

Writes results/cases.json. usage: python3 make_cases.py [--jobs 4]   (about 3 min)
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ThreadPoolExecutor

import exactcounts as ec

from common import NEAR_REL, NEAR_TABLE, RESULTS, mult_spec, run_enum, table_spec

TARGETS = [0.05, 1e-8, 1e-20]
# k: (numerators a_i, m with sum a_i = 2^m, n). About 3e7 to 1e8 outcomes each.
MULT = {
    3: ([4, 5, 7], 4, 8192),
    4: ([6, 7, 9, 10], 5, 800),
    5: ([5, 6, 6, 7, 8], 5, 200),
    6: ([8, 9, 10, 11, 12, 14], 6, 100),
}
# (r, c): (row totals, column totals). About 1e8 to 2e8 tables each.
TABLES = {
    (2, 4): ([1000, 1000], [364, 455, 545, 636]),
    (3, 3): ([200, 200, 200], [150, 200, 250]),
    (3, 4): ([54, 53, 53], [29, 36, 44, 51]),
}


def nearest_counts(n, pi):
    x = [int(round(n * q)) for q in pi]
    x[-1] += n - sum(x)
    return x


def nearest_table(rs, cs):
    n = sum(rs)
    t = [[int(round(r * c / n)) for c in cs[:-1]] for r in rs[:-1]]
    for i, r in enumerate(rs[:-1]):
        t[i].append(r - sum(t[i]))
    t.append([c - sum(t[i][j] for i in range(len(rs) - 1)) for j, c in enumerate(cs)])
    assert all(v >= 0 for row in t for v in row)
    return t


def candidates(pvalue, base, moves, target, smax=10**6):
    """(distance on the log scale, s1, s2, observation) sorted by distance."""
    out = []
    A, B = moves
    for s2 in range(-6, 7):
        for s1 in range(0, smax):
            obs = [[b + s1 * a + s2 * c for b, a, c in zip(rb, ra, rc)] for rb, ra, rc in zip(base, A, B)]
            if any(v < 0 for row in obs for v in row):
                break
            p = pvalue(obs)
            out.append((abs(math.log10(p) - math.log10(target)), s1, s2, obs, p))
            if p < target * 1e-3:
                break
    out.sort(key=lambda c: c[0])
    return out


def mult_cases():
    cases = []
    for k, (a, m, n) in MULT.items():
        pi = [v / 2 ** m for v in a]
        base = [nearest_counts(n, pi)]
        h = k // 2  # A: one count from each of the last h categories to each of the first h
        A = [[1] * h + [0] * (k - 2 * h) + [-1] * h]
        B = [[0, 1, -1]] if k == 3 else [[1] + [0] * (k - 2) + [-1]]
        f = lambda obs: ec.multinomial_test(obs[0], pi, "chisq").pvalue  # noqa: E731
        for target in TARGETS:
            cand = candidates(f, base, (A, B), target)
            cases.append(dict(family="gof", shape=k, n=n, target=target, a=a, m=m, pi=pi,
                              cand=[c[3][0] for c in cand[:12]]))
    return cases


def x2(t):
    n = sum(map(sum, t))
    rs, cs = [sum(r) for r in t], [sum(c) for c in zip(*t)]
    return sum((t[i][j] - rs[i] * cs[j] / n) ** 2 / (rs[i] * cs[j] / n) for i in range(len(rs)) for j in range(len(cs)))


def moves(t):
    r, c = len(t), len(t[0])
    for i in range(r):
        for i2 in range(r):
            for j in range(c):
                for j2 in range(c):
                    if i != i2 and j != j2 and t[i][j2] > 0 and t[i2][j] > 0:
                        u = [row[:] for row in t]
                        u[i][j] += 1
                        u[i2][j2] += 1
                        u[i][j2] -= 1
                        u[i2][j] -= 1
                        yield u


def table_candidates(pvalue, base, target):
    path, t = [base], base
    while pvalue(t) > target * 1e-2:
        t = max(moves(t), key=x2)
        path.append(t)
    near = sorted(path, key=lambda u: abs(math.log10(pvalue(u)) - math.log10(target)))[:3]
    pool = {json.dumps(u): u for u in path}
    for u in near:
        for v in moves(u):
            pool[json.dumps(v)] = v
    out = sorted(pool.values(), key=lambda u: abs(math.log10(pvalue(u)) - math.log10(target)))
    return out


def table_cases():
    cases = []
    for (r, c), (rs, cs) in TABLES.items():
        base = nearest_table(rs, cs)
        f = lambda obs: ec.table_test(obs, "prob").pvalue  # noqa: E731
        for target in TARGETS:
            cand = table_candidates(f, base, target)
            cases.append(dict(family="rxc" if r > 2 else "t2k", shape=[r, c], n=sum(rs), target=target,
                              cand=cand[:12]))
    return cases


CACHE_FILE = os.path.join(RESULTS, "enum_cache.json")
CACHE = json.load(open(CACHE_FILE)) if os.path.exists(CACHE_FILE) else {}


def reference(case):
    """Exact p-value of the first candidate with no near tie."""
    tried = []
    for obs in case["cand"]:
        t0 = time.perf_counter()
        if case["family"] == "gof":
            stat = ec.multinomial_statistic(obs, case["pi"], "chisq")
            margin = NEAR_REL * max(abs(stat), 1.0)
            spec = mult_spec(case["a"], obs, "chisq", margin)
        else:
            margin = NEAR_TABLE
            spec = table_spec(obs, margin)
        if spec not in CACHE:
            r = run_enum(spec)
            r["seconds"] = time.perf_counter() - t0
            r["margin"] = margin
            CACHE[spec] = r
        r = CACHE[spec]
        tried.append(obs)
        if r["near"] == 0:
            out = {k: v for k, v in case.items() if k != "cand"}
            out.update(obs=obs, ref=r, skipped_near_ties=len(tried) - 1)
            return out
    raise RuntimeError(f"near ties in every candidate: {case}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()
    cases = mult_cases() + table_cases()
    print(f"{len(cases)} cases chosen in {time.time() - t0:.0f} s", flush=True)
    with ThreadPoolExecutor(args.jobs) as ex:
        out = []
        for c in ex.map(reference, cases):
            print(f"{c['family']} {c['shape']} n={c['n']} target={c['target']:g}: p={float(c['ref']['p']):.4g}, "
                  f"{c['ref']['count']:.3g} outcomes, gap {c['ref']['gap']:.2g}, {c['ref']['seconds']:.0f} s", flush=True)
            if not 0.1 < float(c["ref"]["p"]) / c["target"] < 10:
                print("  warning: p is not within a factor 10 of the target", flush=True)
            out.append(c)
    os.makedirs(RESULTS, exist_ok=True)
    with open(CACHE_FILE, "w") as f:
        json.dump(CACHE, f)
    with open(os.path.join(RESULTS, "cases.json"), "w") as f:
        json.dump(dict(cases=out, uptime=os.popen("uptime").read().strip(), seconds=time.time() - t0), f, indent=1)


if __name__ == "__main__":
    main()
