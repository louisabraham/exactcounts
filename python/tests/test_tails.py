"""Both methods of the tail sums (direct and update, see tail_update.hpp)
against full enumeration with exact fractions: small p-values (down to
1e-40 and below) of the multinomial rows method (k = 3, 4) and of 2 x k
tables (k = 2, 3), with full relative precision."""

import itertools
import math
from fractions import Fraction

import pytest

from exactcounts import multinomial_statistic, multinomial_test, table_test
from exactcounts import _testing


@pytest.fixture(params=["direct", "update", "auto"])
def tail_method(request):
    _testing.set_tail_method(request.param)
    yield request.param
    _testing.set_tail_method("auto")


def outcomes(k, n):
    for bars in itertools.combinations(range(n + k - 1), k - 1):
        prev, x = -1, []
        for b in bars:
            x.append(b - prev - 1)
            prev = b
        x.append(n + k - 2 - prev)
        yield tuple(x)


def exact_gof_tail(x, p_int, stat):
    n, k = sum(x), len(x)
    P = [Fraction(v, sum(p_int)) for v in p_int]
    pf = [float(v) for v in P]
    t = multinomial_statistic(x, pf, stat)
    tau = 1e-8 * max(abs(t), 1.0)
    tot = Fraction(0)
    for y in outcomes(k, n):
        if multinomial_statistic(y, pf, stat) >= t - tau:
            w = Fraction(math.factorial(n))
            for yi, qi in zip(y, P):
                w *= qi ** yi / math.factorial(yi)
            tot += w
    return float(tot)


@pytest.mark.parametrize("x,p_int", [
    ([68, 25, 57], [1, 1, 1]),          # p near 1e-5
    ([20, 30, 100], [5, 3, 2]),         # p near 1e-36
    ([0, 10, 140], [5, 3, 2]),          # p near 1e-87
    ([120, 30, 0], [1, 2, 3]),          # p near 1e-70
    ([10, 9, 6, 15], [4, 3, 2, 1]),     # p near 1e-5
    ([0, 0, 5, 35], [4, 3, 2, 1]),      # p near 1e-32
    ([25, 0, 0, 15], [1, 1, 1, 1])])    # p near 1e-10
@pytest.mark.parametrize("stat", ["chisq", "llr", "prob"])
def test_gof_small_pvalues(tail_method, x, p_int, stat):
    ref = exact_gof_tail(x, p_int, stat)
    p = [v / sum(p_int) for v in p_int]
    assert multinomial_test(x, p, stat, method="bypass", max_seconds=None).pvalue == pytest.approx(ref, rel=1e-12)


def two_row_tables(c, n1):
    def rec(i, left):
        if i == len(c) - 1:
            if 0 <= left <= c[i]:
                yield (left,)
            return
        for v in range(0, min(c[i], left) + 1):
            for rest in rec(i + 1, left - v):
                yield (v,) + rest
    return rec(0, n1)


def exact_2xk(x, y, stat):
    c = [a + b for a, b in zip(x, y)]
    n1, N = sum(x), sum(c)
    n2 = N - n1

    def prob(z):
        return Fraction(math.prod(math.comb(cj, zj) for cj, zj in zip(c, z)), math.comb(N, n1))

    def x2(z):
        return N * N / (n1 * n2) * sum((zj - n1 * cj / N) ** 2 / cj for cj, zj in zip(c, z))

    if stat == "prob":
        p0 = prob(x)
        return float(sum(q for q in map(prob, two_row_tables(c, n1))
                         if q <= p0 * Fraction(10**7 + 1, 10**7)))
    s0 = x2(x)
    return float(sum(prob(z) for z in two_row_tables(c, n1)
                     if x2(z) >= s0 - 1e-8 * max(abs(s0), 1)))


@pytest.mark.parametrize("x,y", [
    ([300, 100], [100, 300]),           # p near 6e-47
    ([40, 10], [960, 990]),             # p near 2e-5
    ([150, 80, 20], [50, 120, 180]),    # p near 1e-40
    ([60, 50, 40], [40, 50, 60]),       # p near 0.02
    ([5, 30, 200], [25, 0, 140]),       # p near 1e-11
    ([0, 0, 90], [70, 50, 10])])        # p near 7e-51
@pytest.mark.parametrize("stat", ["chisq", "prob"])
def test_2xk_small_pvalues(tail_method, x, y, stat):
    ref = exact_2xk(x, y, stat)
    assert table_test([x, y], stat).pvalue == pytest.approx(ref, rel=1e-12)
