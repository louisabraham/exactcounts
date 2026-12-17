"""Correctness of every test of exactcounts against full enumeration in exact arithmetic.

For each family, random small cases; the reference p-value is a sum of exact
fractions (Python integers) over all outcomes; the statistic uses the same
tie rule as the package. Writes results/correctness.json: for each family,
the number of cases and the largest absolute error (for the tests with
bounds: the largest distance from the bounds to the exact value, 0 when the
exact value is inside, and the median width). Cramer-von Mises and Watson:
the default method (the lists, exact for these sizes; "exact" counts the
exact results) and, for CvM, the bounds of method="grid" ("cvm_grid").

usage: python3 experiments/bench/correctness.py   (about 30 s)
"""
import itertools
import json
import math
import os
import random
from fractions import Fraction

import numpy as np

import exactcounts as ec

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "correctness.json")
RNG = random.Random(2026)


def compositions(k, n):
    for bars in itertools.combinations(range(n + k - 1), k - 1):
        prev, x = -1, []
        for b in bars:
            x.append(b - prev - 1)
            prev = b
        x.append(n + k - 2 - prev)
        yield x


def rand_probs(k):
    w = [RNG.randint(1, 9) for _ in range(k)]
    return [Fraction(v, sum(w)) for v in w]


def mult_prob(x, p):
    n = sum(x)
    num = math.factorial(n)
    r = Fraction(num, math.prod(math.factorial(v) for v in x))
    for c, q in zip(x, p):
        r *= q ** c
    return r


def tail(stat, outcomes, prob, obs, rel=1e-9):
    return float(sum(prob(y) for y in outcomes if stat(y) >= obs - rel * max(abs(obs), 1)))


def x2(x, p):
    n = sum(x)
    return sum((c - n * float(q)) ** 2 / (n * float(q)) for c, q in zip(x, p))


def gof(stat):
    errs = []
    for _ in range(40):
        k, n = RNG.randint(2, 5), RNG.randint(3, 14)
        p = rand_probs(k)
        x = list(np.random.default_rng(RNG.randint(0, 10**6)).multinomial(n, [float(v) for v in p]))
        pf = [float(v) for v in p]
        s = lambda y: ec.multinomial_statistic(y, pf, stat)
        ref = tail(s, list(compositions(k, n)), lambda y: mult_prob(y, p), s(x), 1e-8)
        errs.append(abs(ec.multinomial_test(x, pf, stat, max_seconds=math.inf).pvalue - ref))
    return errs


def tables_2row(c, n1):
    def rec(i, left):
        if i == len(c) - 1:
            if 0 <= left <= c[i]:
                yield (left,)
            return
        for v in range(0, min(c[i], left) + 1):
            for rest in rec(i + 1, left - v):
                yield (v,) + rest
    return list(rec(0, n1))


def tables_rxc(R, C):
    if len(R) == 1:
        yield [list(C)]
        return
    for row in tables_2row(list(C), R[0]):
        for t in tables_rxc(R[1:], [c - v for c, v in zip(C, row)]):
            yield [list(row)] + t


def table_prob(t):
    R = [sum(r) for r in t]
    C = [sum(c) for c in zip(*t)]
    return Fraction(math.prod(math.factorial(v) for v in R + C),
                    math.factorial(sum(R)) * math.prod(math.factorial(v) for r in t for v in r))


def table_x2(t):
    R = [sum(r) for r in t]
    C = [sum(c) for c in zip(*t)]
    N = sum(R)
    return sum((v - R[i] * C[j] / N) ** 2 / (R[i] * C[j] / N) for i, r in enumerate(t) for j, v in enumerate(r)
               if R[i] * C[j] > 0)


def random_table(r, c, m):
    while True:
        t = [[RNG.randint(0, m) for _ in range(c)] for _ in range(r)]
        if all(sum(x) > 0 for x in t) and all(sum(x) > 0 for x in zip(*t)):
            return t


def tables(rows):
    errs = []
    for _ in range(30):
        r, c = (2, RNG.randint(2, 6)) if rows == 2 else (RNG.randint(3, 4), RNG.randint(3, 4))
        t = random_table(r, c, 5 if r * c <= 9 else 3)
        R = [sum(x) for x in t]
        C = [sum(x) for x in zip(*t)]
        all_t = list(tables_rxc(R, C))
        for stat in ("prob", "chisq"):
            if stat == "prob":
                p0 = table_prob(t)
                ref = float(sum(table_prob(u) for u in all_t if table_prob(u) <= p0 * Fraction(10**7 + 1, 10**7)))
            else:
                ref = tail(table_x2, all_t, table_prob, table_x2(t), 1e-8)
            errs.append(abs(ec.table_test(t, stat).pvalue - ref))
    return errs


def ranks():
    errs = []
    for _ in range(40):
        k = RNG.randint(2, 5)
        x = [RNG.randint(0, 6) for _ in range(k)]
        y = [RNG.randint(0, 6) for _ in range(k)]
        if sum(x) == 0 or sum(y) == 0:
            continue
        c = [a + b for a, b in zip(x, y)]
        n1 = sum(x)
        mid, acc = [], 0
        for ci in c:
            mid.append(Fraction(2 * acc + ci + 1, 2))
            acc += ci
        U = lambda z: sum(zi * m for zi, m in zip(z, mid))
        u0, tot = U(x), math.comb(sum(c), n1)
        ge = le = Fraction(0)
        for z in tables_2row(c, n1):
            w = Fraction(math.prod(math.comb(ci, zi) for ci, zi in zip(c, z)), tot)
            if U(z) >= u0:
                ge += w
            if U(z) <= u0:
                le += w
        errs.append(abs(ec.mann_whitney_test(x, y).pvalue - float(min(1, 2 * min(ge, le)))))
    return errs


def cum_stats(p):
    pf = np.array([float(v) for v in p])
    P = np.cumsum(pf)
    t = (pf + np.roll(pf, -1)) / 2
    def ks(y):
        y = np.array(y)
        return float(np.abs(np.cumsum(y)[:-1] - y.sum() * P[:-1]).max() / y.sum())
    def cvm(y):
        y = np.array(y)
        return float((t * (np.cumsum(y) - y.sum() * P) ** 2).sum() / y.sum())
    def watson(y):
        y = np.array(y)
        Z = np.cumsum(y) - y.sum() * P
        return float(((t * Z ** 2).sum() - (t * Z).sum() ** 2) / y.sum())
    return ks, cvm, watson


def ordered():
    ks_err, cvm_err, watson_err = [], [], []  # inf: a result with bounds
    grid_out, grid_w = [], []  # CvM, method="grid": distance outside the bounds, width
    for _ in range(40):
        k, n = RNG.randint(3, 6), RNG.randint(4, 14)
        p = rand_probs(k)
        pf = [float(v) for v in p]
        x = list(np.random.default_rng(RNG.randint(0, 10**6)).multinomial(n, pf))
        ks, cvm, watson = cum_stats(p)
        out = list(compositions(k, n))
        r = ec.ks_test(x, pf)
        ks_err.append(abs(r.pvalue - tail(ks, out, lambda y: mult_prob(y, p), r.statistic)))
        q = ec.cvm_test(x, pf)
        e = tail(cvm, out, lambda y: mult_prob(y, p), q.statistic)
        cvm_err.append(abs(q.pvalue - e) if q.exact else math.inf)
        g = ec.cvm_test(x, pf, method="binning")
        grid_out.append(max(0.0, g.p_lower - e, e - g.p_upper))
        grid_w.append(g.p_upper - g.p_lower)
        u = ec.watson_test(x, pf)
        e = tail(watson, out, lambda y: mult_prob(y, p), u.statistic)
        watson_err.append(abs(u.pvalue - e) if u.exact else math.inf)
    ks2_err = []
    for _ in range(30):
        k = RNG.randint(3, 5)
        x = [RNG.randint(0, 5) for _ in range(k)]
        y = [RNG.randint(0, 5) for _ in range(k)]
        if sum(x) == 0 or sum(y) == 0:
            continue
        c = [a + b for a, b in zip(x, y)]
        n1, n2 = sum(x), sum(y)
        D = lambda z: float(np.abs(np.cumsum(z) / n1 - np.cumsum([ci - zi for ci, zi in zip(c, z)]) / n2).max())
        r = ec.ks_test(x, y=y)
        tot = math.comb(n1 + n2, n1)
        ref = float(sum(Fraction(math.prod(math.comb(ci, zi) for ci, zi in zip(c, z)), tot)
                        for z in tables_2row(c, n1) if D(z) >= r.statistic * (1 - 1e-9)))
        ks2_err.append(abs(r.pvalue - ref))
    return ks_err, ks2_err, cvm_err, watson_err, grid_out, grid_w


def exact_entry(err):
    """Cases, number of exact results (inf in err: bounds) and their largest error."""
    ex = [v for v in err if v != math.inf]
    return dict(cases=len(err), exact=len(ex), max_abs_error=max(ex, default=0.0))


def main():
    res = {}
    for stat in ("chisq", "llr", "prob"):
        e = gof(stat)
        res[f"gof_{stat}"] = dict(cases=len(e), max_abs_error=max(e))
    e = tables(2)
    res["t2k"] = dict(cases=len(e), max_abs_error=max(e))
    e = tables(3)
    res["rxc"] = dict(cases=len(e), max_abs_error=max(e))
    e = ranks()
    res["ranks"] = dict(cases=len(e), max_abs_error=max(e))
    ks1, ks2, cvm_err, watson_err, out, w = ordered()
    res["ks1"] = dict(cases=len(ks1), max_abs_error=max(ks1))
    res["ks2"] = dict(cases=len(ks2), max_abs_error=max(ks2))
    res["cvm"] = exact_entry(cvm_err)
    res["watson"] = exact_entry(watson_err)
    res["cvm_grid"] = dict(cases=len(out), max_outside_bounds=max(out), median_width=float(np.median(w)))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
