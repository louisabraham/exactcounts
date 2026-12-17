"""Tests on ordered categories against full enumeration."""

import itertools
import math
import random

import numpy as np
import pytest

from exactcounts import cvm_test, ks_test, watson_test


def outcomes(k, n):
    for bars in itertools.combinations(range(n + k - 1), k - 1):
        prev, x = -1, []
        for b in bars:
            x.append(b - prev - 1)
            prev = b
        x.append(n + k - 2 - prev)
        yield np.array(x)


def mult_logp(x, p):
    n = int(x.sum())
    return math.lgamma(n + 1) + float(sum(c * math.log(q) - math.lgamma(c + 1) for c, q in zip(x, p)))


def enum_p(stat, k, n, p, obs, rel=1e-9):
    tot = 0.0
    for x in outcomes(k, n):
        if stat(x) >= obs * (1 - rel) - 1e-12:
            tot += math.exp(mult_logp(x, p))
    return tot


def ks_stat(x, p):
    n = x.sum()
    return float(np.abs(np.cumsum(x)[:-1] - n * np.cumsum(p)[:-1]).max() / n)


def cls(p, kind):
    t = (p + np.roll(p, -1)) / 2
    if kind == "cvm":
        return t
    P = np.cumsum(p)
    a = np.zeros_like(p)
    a[:-1] = t[:-1] / (P[:-1] * (1 - P[:-1]))
    return a


def quad(x, p, a):
    n = x.sum()
    Z = np.cumsum(x) - n * np.cumsum(p)
    return float((a * Z ** 2).sum() / n)


def watson(x, p):
    t = (p + np.roll(p, -1)) / 2
    n = x.sum()
    Z = np.cumsum(x) - n * np.cumsum(p)
    A = (t * Z).sum()
    return float(((t * Z ** 2).sum() - A ** 2) / n)


CASES = [(3, 12), (4, 15), (5, 10), (6, 8)]


def random_case(rng, k, n):
    p = np.array([rng.uniform(0.5, 2) for _ in range(k)])
    p /= p.sum()
    x = np.array(np.random.default_rng(rng.randint(0, 10**6)).multinomial(n, p))
    return x, p


@pytest.mark.parametrize("k,n", CASES)
def test_ks_one_sample(k, n):
    rng = random.Random(k * 100 + n)
    for _ in range(5):
        x, p = random_case(rng, k, n)
        r = ks_test(x.tolist(), p.tolist())
        assert r.statistic == pytest.approx(ks_stat(x, p), abs=1e-12)
        assert r.pvalue == pytest.approx(enum_p(lambda y: ks_stat(y, p), k, n, p, r.statistic), abs=1e-12)


@pytest.mark.parametrize("kind", ["cvm", "ad"])
@pytest.mark.parametrize("k,n", CASES[:3])
def test_cvm_bounds_contain_exact(kind, k, n):
    rng = random.Random(k + n)
    for _ in range(4):
        x, p = random_case(rng, k, n)
        a = cls(p, kind)
        r = cvm_test(x.tolist(), p.tolist(), stat=kind, method="grid")
        assert r.statistic == pytest.approx(quad(x, p, a), rel=1e-10, abs=1e-12)
        e = enum_p(lambda y: quad(y, p, a), k, n, p, r.statistic)
        assert r.p_lower - 1e-12 <= e <= r.p_upper + 1e-12
        assert r.p_upper - r.p_lower < 0.1   # small n: atoms of the statistic near w
        assert not r.exact and r.method == "markov-chain-grid-dp"
        # exact when the values fit in the lists, else bounds
        r = cvm_test(x.tolist(), p.tolist(), stat=kind)
        assert r.exact and r.p_lower == r.p_upper == r.pvalue
        assert r.pvalue == pytest.approx(e, rel=1e-11, abs=1e-13)
        for grid in (2, 9):
            r = cvm_test(x.tolist(), p.tolist(), stat=kind, grid=grid)
            assert r.p_lower - 1e-12 <= e <= r.p_upper + 1e-12


def test_watson_bounds_contain_exact():
    k, n = 4, 20
    p = np.full(k, 1 / k)
    for x in ([8, 2, 4, 6], [5, 5, 5, 5], [0, 3, 9, 8]):
        x = np.array(x)
        r = watson_test(x.tolist(), p.tolist(), cells=2e6, method="grid")
        assert r.statistic == pytest.approx(watson(x, p), rel=1e-10, abs=1e-12)
        e = enum_p(lambda y: watson(y, p), k, n, p, r.statistic)
        assert r.p_lower - 1e-12 <= e <= r.p_upper + 1e-12
        assert not r.exact and r.method == "markov-chain-grid-dp"
        # lists of pairs: exact
        r = watson_test(x.tolist(), p.tolist())
        assert r.exact and r.method == "markov-chain-list-dp"
        assert r.pvalue == pytest.approx(e, rel=1e-11, abs=1e-13)
    # too many pairs for the lists
    x, p = [12, 9, 25, 30, 14, 10], [0.1, 0.15, 0.2, 0.25, 0.2, 0.1]
    assert not watson_test(x, p, cells=1e4).exact
    with pytest.raises(ValueError):
        cvm_test(x, p, method="lists")
    g = watson_test(x, p, cells=1e6)
    assert not g.exact and g.method == "markov-chain-grid-dp"
    e = watson_test(x, p)
    assert e.exact and g.p_lower <= e.pvalue <= g.p_upper


def brown(x, p):
    """Brown's U_d^2, equations 4 and 5 of Humphreys and Ruxton (2017)."""
    n = x.sum()
    D = x - n * p
    Y = np.cumsum(D) - D / 2
    return float(((p * Y ** 2).sum() - (p * Y).sum() ** 2) / n + (p ** 2 * (1 - p / 2)).sum() / 6
                 + (p * D ** 2).sum() / (12 * n))


def test_brown_lists_exact_grid_upper():
    rng = random.Random(5)
    for k, n in [(3, 12), (4, 15), (5, 10)]:
        for _ in range(3):
            p = np.array([rng.uniform(0.5, 2) for _ in range(k)])
            p /= p.sum()
            x = np.array(rng.choice(list(outcomes(k, n))))
            r = watson_test(x.tolist(), p.tolist(), variant="brown")
            assert r.statistic == pytest.approx(brown(x, p), rel=1e-10, abs=1e-12)
            e = enum_p(lambda y: brown(y, p), k, n, p, r.statistic)
            assert r.exact and r.method == "brown-markov-chain-list-dp"
            assert r.pvalue == pytest.approx(e, rel=1e-11, abs=1e-13)
            g = watson_test(x.tolist(), p.tolist(), cells=2e6, method="grid", variant="brown")
            assert not g.exact and g.p_lower == 0 and e <= g.p_upper + 1e-12
    with pytest.raises(ValueError):
        watson_test([1, 2, 3], [0.2, 0.3, 0.5], variant="watson")


def tables_2row(c, n1):
    def rec(i, left):
        if i == len(c) - 1:
            if 0 <= left <= c[i]:
                yield (left,)
            return
        for v in range(0, min(c[i], left) + 1):
            for rest in rec(i + 1, left - v):
                yield (v,) + rest
    return rec(0, n1)


def test_ks_two_samples():
    rng = random.Random(5)
    for _ in range(15):
        k = rng.randint(3, 5)
        x = [rng.randint(0, 5) for _ in range(k)]
        y = [rng.randint(0, 5) for _ in range(k)]
        if sum(x) == 0 or sum(y) == 0:
            continue
        c = [a + b for a, b in zip(x, y)]
        n1, n2 = sum(x), sum(y)
        def D(z):
            w = [ci - zi for ci, zi in zip(c, z)]
            return float(np.abs(np.cumsum(z) / n1 - np.cumsum(w) / n2).max())
        d0 = D(x)
        tot = math.comb(n1 + n2, n1)
        e = sum(math.prod(math.comb(ci, zi) for ci, zi in zip(c, z)) for z in tables_2row(c, n1)
                if D(z) >= d0 * (1 - 1e-9) - 1e-12) / tot
        r = ks_test(x, y=y)
        assert r.statistic == pytest.approx(d0, abs=1e-12)
        assert r.pvalue == pytest.approx(e, abs=1e-12)


def test_one_or_two():
    with pytest.raises(ValueError):
        ks_test([1, 2, 3])
    with pytest.raises(ValueError):
        cvm_test([1, 2, 3], [0.3, 0.3, 0.4], y=[1, 2, 3])


def test_cvm_large_n_grid_with_fft():
    # n = 20000, k = 10: the grid of 2048 steps uses one FFT per step (automatic choice).
    # Its bounds must overlap those of smaller grids (direct sums), and be narrower.
    k, n = 10, 20000
    p = [0.1] * k
    x = [2000] * k
    x[0] += 70
    x[1] += 35
    x[8] -= 35
    x[9] -= 70
    big = cvm_test(x, p, grid=2048, method="grid")
    small = cvm_test(x, p, grid=256, method="grid")
    assert not big.exact and big.method == "markov-chain-grid-dp"
    assert big.p_lower <= small.p_upper and small.p_lower <= big.p_upper
    assert 0 < big.p_upper - big.p_lower < small.p_upper - small.p_lower
    assert 1e-4 < big.pvalue < 0.5
