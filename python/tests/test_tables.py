"""Tables, ranks and unconditional tests against full enumeration (exact fractions)."""

import itertools
import math
import random
from fractions import Fraction

import pytest

from exactcounts import barnard_test, boschloo_test, mann_whitney_test, table_test


def tables_2row(c, n1):
    """All x with 0 <= x_i <= c_i and sum x = n1."""
    def rec(i, left):
        if i == len(c) - 1:
            if 0 <= left <= c[i]:
                yield (left,)
            return
        for v in range(0, min(c[i], left) + 1):
            for rest in rec(i + 1, left - v):
                yield (v,) + rest
    return rec(0, n1)


def tables_rxc(R, C):
    """All r x c tables with row totals R and column totals C."""
    r = len(R)
    if r == 1:
        yield [list(C)]
        return
    for row in tables_2row(list(C), R[0]):
        rest = [c - v for c, v in zip(C, row)]
        for t in tables_rxc(R[1:], rest):
            yield [list(row)] + t


def prob_table(t):
    R = [sum(r) for r in t]
    C = [sum(col) for col in zip(*t)]
    N = sum(R)
    num = math.prod(math.factorial(v) for v in R + C)
    den = math.factorial(N) * math.prod(math.factorial(v) for row in t for v in row)
    return Fraction(num, den)


def x2(t):
    R = [sum(r) for r in t]
    C = [sum(col) for col in zip(*t)]
    N = sum(R)
    s = 0.0
    for i, row in enumerate(t):
        for j, v in enumerate(row):
            e = R[i] * C[j] / N
            if e > 0:
                s += (v - e) ** 2 / e
    return s


def exact_p(t, stat):
    R = [sum(r) for r in t]
    C = [sum(col) for col in zip(*t)]
    tabs = list(tables_rxc(R, C))
    if stat == "prob":
        p0 = prob_table(t)
        return float(sum(q for q in map(prob_table, tabs) if q <= p0 * Fraction(10**7 + 1, 10**7)))
    s0 = x2(t)
    return float(sum(prob_table(u) for u in tabs if x2(u) >= s0 - 1e-8 * max(abs(s0), 1)))


def random_table(rng, r, c, nmax):
    while True:
        t = [[rng.randint(0, nmax) for _ in range(c)] for _ in range(r)]
        if all(sum(row) > 0 for row in t) and all(sum(col) > 0 for col in zip(*t)):
            return t


@pytest.mark.parametrize("stat", ["prob", "chisq"])
@pytest.mark.parametrize("shape", [(2, 2), (2, 3), (2, 5), (3, 2), (3, 3), (3, 4), (4, 3)])
def test_table_enumeration(shape, stat):
    rng = random.Random(hash(shape) % 1000 + len(stat))
    for _ in range(8):
        t = random_table(rng, *shape, 4 if shape[0] * shape[1] > 9 else 6)
        assert table_test(t, stat).pvalue == pytest.approx(exact_p(t, stat), abs=1e-12)


def test_fisher_2x2():
    # P-value of R's fisher.test(matrix(c(3, 1, 1, 3), 2)): 0.4857143
    assert table_test([[3, 1], [1, 3]]).pvalue == pytest.approx(17 / 35, abs=1e-14)


def mwu_exact(x, y, alternative):
    k = len(x)
    c = [a + b for a, b in zip(x, y)]
    n1 = sum(x)
    mid, acc = [], 0
    for ci in c:
        mid.append(Fraction(2 * acc + ci + 1, 2))
        acc += ci
    def U(z):
        return sum(zi * m for zi, m in zip(z, mid)) - Fraction(n1 * (n1 + 1), 2)
    u0 = U(x)
    tot = Fraction(math.comb(sum(c), n1))
    ge = le = Fraction(0)
    for z in tables_2row(c, n1):
        w = Fraction(math.prod(math.comb(ci, zi) for ci, zi in zip(c, z))) / tot
        u = U(z)
        if u >= u0:
            ge += w
        if u <= u0:
            le += w
    if alternative == "greater":
        return float(ge), float(u0)
    if alternative == "less":
        return float(le), float(u0)
    return float(min(1, 2 * min(ge, le))), float(u0)


@pytest.mark.parametrize("alternative", ["two-sided", "less", "greater"])
def test_rank_enumeration(alternative):
    rng = random.Random(7)
    for _ in range(25):
        k = rng.randint(2, 5)
        x = [rng.randint(0, 6) for _ in range(k)]
        y = [rng.randint(0, 6) for _ in range(k)]
        if sum(x) == 0 or sum(y) == 0:
            continue
        r = mann_whitney_test(x, y, alternative)
        p, u = mwu_exact(x, y, alternative)
        assert r.pvalue == pytest.approx(p, abs=1e-12)
        assert r.statistic == pytest.approx(u, abs=1e-9)


def test_rank_matches_scipy_without_ties_direction():
    scipy = pytest.importorskip("scipy.stats")
    x, y = [3, 5, 2, 0], [0, 2, 4, 6]
    a = [i for i, v in enumerate(x) for _ in range(v)]
    b = [i for i, v in enumerate(y) for _ in range(v)]
    s = scipy.mannwhitneyu(a, b, alternative="less", method="asymptotic")
    assert mann_whitney_test(x, y, "less").statistic == pytest.approx(s.statistic)


@pytest.mark.parametrize("alternative", ["two-sided", "less", "greater"])
def test_unconditional_scipy(alternative):
    scipy = pytest.importorskip("scipy.stats")
    rng = random.Random(3)
    for _ in range(6):
        t = [[rng.randint(0, 12) for _ in range(2)] for _ in range(2)]
        if min(t[0][0] + t[1][0], t[0][1] + t[1][1]) == 0:
            continue
        # SciPy's shgo can miss the maximum over the nuisance parameter; ours
        # is then larger (and correct), never smaller.
        b = scipy.barnard_exact(t, alternative=alternative)
        r = barnard_test(t, alternative)
        assert r.pvalue >= b.pvalue - 1e-9
        assert r.statistic == pytest.approx(b.statistic, rel=1e-12, abs=1e-12)
        s = scipy.boschloo_exact(t, alternative=alternative)
        assert boschloo_test(t, alternative).pvalue >= s.pvalue - 1e-9


def test_bad_input():
    with pytest.raises(ValueError):
        table_test([[1, 2, 3], [1, -2, 3]])
    assert table_test([[1, 2, 3]]).pvalue == 1.0   # one row: p = 1
    with pytest.raises(ValueError):
        mann_whitney_test([1, 2], [1, 2], "both")
