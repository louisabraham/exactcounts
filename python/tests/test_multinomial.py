"""Multinomial tests against full enumeration."""

import itertools
import math

import pytest

from exactcounts import (multinomial_cdf, multinomial_critical_value,
                         multinomial_expectation, multinomial_test, multinomial_outcomes,
                         multinomial_power, multinomial_statistic)


def pvalue(x, p, stat="chisq", lam=2 / 3, *, full=False, max_seconds=math.inf, **kw):
    """The p-value of multinomial_test with no time limit (full=True: the result)."""
    r = multinomial_test(x, p, stat, lam, max_seconds=max_seconds, **kw)
    return r if full else r.pvalue

CASES = [
    ([0.5, 0.5], 12),
    ([0.2, 0.3, 0.5], 15),
    ([0.6, 0.3, 0.1], 20),
    ([0.1, 0.2, 0.3, 0.4], 10),
    ([0.05, 0.15, 0.2, 0.25, 0.35], 7),
]
STATS = [("chisq", 2 / 3), ("llr", 2 / 3), ("prob", 2 / 3),
         ("cressie_read", -0.5), ("cressie_read", 2 / 3), ("cressie_read", 3.0)]


def outcomes(k, n):
    for bars in itertools.combinations(range(n + k - 1), k - 1):
        prev, x = -1, []
        for b in bars:
            x.append(b - prev - 1)
            prev = b
        x.append(n + k - 2 - prev)
        yield tuple(x)


def prob(x, p):
    n = sum(x)
    return math.exp(math.lgamma(n + 1) + sum(c * math.log(q) - math.lgamma(c + 1)
                                             for c, q in zip(x, p)))


all_outcomes = outcomes


def table(p, n, stat, lam):
    return [(x, multinomial_statistic(x, p, stat, lam), prob(x, p)) for x in outcomes(len(p), n)]


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("stat,lam", STATS)
def test_pvalue_matches_enumeration(p, n, stat, lam):
    tab = table(p, n, stat, lam)
    for x, t, _ in tab[:: max(1, len(tab) // 25)]:
        tau = 1e-8 * max(abs(t), 1.0)
        ref = sum(pr for _, ty, pr in tab if ty >= t - tau)
        assert pvalue(x, p, stat, lam) == pytest.approx(ref, abs=1e-12)
        assert pvalue(x, p, stat, lam, method="bypass") == pytest.approx(ref, abs=1e-12)
        assert pvalue(x, p, stat, lam, method="mitm") == pytest.approx(ref, abs=1e-12)


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("stat,lam", STATS)
def test_cdf_critical_value_power_match_enumeration(p, n, stat, lam):
    tab = table(p, n, stat, lam)
    q = [i + 1.0 for i in range(len(p))]
    q = [v / sum(q) for v in q]
    vals = sorted({t for _, t, _ in tab})
    mids = [(a + b) / 2 for a, b in zip(vals, vals[1:]) if b - a > 1e-9 * (1 + abs(b))]
    for t in mids[:: max(1, len(mids) // 6)]:
        ref_power = sum(prob(x, q) for x, ty, _ in tab if ty >= t)
        for m in ("bypass", "mitm"):
            assert multinomial_cdf(t, p, n, stat, lam, method=m) == pytest.approx(
                sum(pr for _, ty, pr in tab if ty < t), abs=1e-12)
            assert multinomial_power(q, p, n, stat=stat, lam=lam, t=t, method=m) == pytest.approx(
                ref_power, abs=1e-12)
    for alpha, m in itertools.product([0.2, 0.05, 0.01], ("bypass", "mitm")):
        c = multinomial_critical_value(alpha, p, n, stat, lam, method=m)
        size = sum(pr for _, ty, pr in tab if ty >= c)
        assert size <= alpha + 1e-12
        lower = [v for v in vals if v < c - 1e-7 * (1 + abs(c))]
        if lower:  # a smaller critical value would exceed alpha
            assert sum(pr for _, ty, pr in tab if ty >= lower[-1]) > alpha - 1e-12


def test_power_uses_the_critical_value():
    p, q, n = [0.25] * 4, [0.4, 0.2, 0.2, 0.2], 40
    c = multinomial_critical_value(0.05, p, n)
    assert multinomial_power(q, p, n, alpha=0.05) == multinomial_power(q, p, n, t=c)
    assert multinomial_power(p, p, n, alpha=0.05) <= 0.05 + 1e-12


def test_large_n_agrees_between_methods():
    p = [0.25] * 4
    x = [2600, 2400, 2550, 2450]
    a = pvalue(x, p)
    b = pvalue(x, p, method="mitm")
    assert a == pytest.approx(b, rel=1e-9, abs=1e-12)


@pytest.mark.parametrize("k,n", [(6, 300), (7, 120), (8, 60)])
@pytest.mark.parametrize("stat", ["chisq", "llr", "prob"])
def test_rows_and_mitm_agree(k, n, stat):
    import random
    rng = random.Random(k * 1000 + n)
    p = [rng.uniform(0.5, 2.0) for _ in range(k)]
    q = [rng.uniform(0.5, 2.0) for _ in range(k)]
    p, q = [v / sum(p) for v in p], [v / sum(q) for v in q]
    x = [n // k] * k
    x[0] += n - sum(x) + 3
    x[1] -= 3
    a = pvalue(x, p, stat, method="bypass")
    b = pvalue(x, p, stat, method="mitm")
    assert a == pytest.approx(b, rel=1e-9, abs=2e-12)  # p = 1 - P(S): absolute error
    t = multinomial_statistic(x, p, stat) + 0.0123
    assert multinomial_cdf(t, p, n, stat, method="bypass") == pytest.approx(
        multinomial_cdf(t, p, n, stat, method="mitm"), rel=1e-11, abs=1e-14)
    assert multinomial_power(q, p, n, stat=stat, t=t, method="bypass") == pytest.approx(
        multinomial_power(q, p, n, stat=stat, t=t, method="mitm"), rel=1e-11, abs=1e-14)
    c1 = multinomial_critical_value(0.05, p, n, stat, method="bypass")
    c2 = multinomial_critical_value(0.05, p, n, stat, method="mitm")
    assert c1 == pytest.approx(c2, rel=1e-9)


def _exact_x2_uniform(k, n, t):
    """Exact P(X^2 < t) for uniform p, with Python integers."""
    from fractions import Fraction
    smax = math.ceil(Fraction(n) * (Fraction(n) + Fraction(t)) / k) - 1  # sum x^2 <= smax
    states = {(0, 0): 1}
    for j in range(k):
        rest, new = k - j - 1, {}
        for (c, q), v in states.items():
            for s in range(n - c + 1):
                c2, q2 = c + s, q + s * s
                if q2 > smax:
                    if s * s > smax:
                        break
                    continue
                if rest == 0 and c2 != n:
                    continue
                if rest and q2 * rest + (n - c2) ** 2 > smax * rest:
                    continue
                new[c2, q2] = new.get((c2, q2), 0) + v * math.comb(c2, s)
        states = new
    return Fraction(sum(v for (c, _), v in states.items() if c == n), k ** n)


@pytest.mark.parametrize("k,n", [(3, 2000), (4, 400), (6, 150), (7, 80)])
def test_relative_accuracy_against_exact_integers(k, n):
    # t near the median of chi2(k-1), not on a value of X^2
    t = {3: 1.3986, 4: 2.3784, 6: 4.3638, 7: 5.3605}[k]
    ref = float(_exact_x2_uniform(k, n, t))
    for m in ("bypass", "mitm"):
        assert multinomial_cdf(t, [1 / k] * k, n, method=m) == pytest.approx(ref, rel=2e-14)


def _exact_tail(x, p_int, stat, q_int=None):
    """P(T(X) >= T(x)) with exact rational probabilities (by enumeration)."""
    from fractions import Fraction
    n, k = sum(x), len(x)
    P = [Fraction(v, sum(p_int)) for v in p_int]
    Q = P if q_int is None else [Fraction(v, sum(q_int)) for v in q_int]
    pf = [float(v) for v in P]
    t = multinomial_statistic(x, pf, stat)
    tau = 1e-8 * max(abs(t), 1.0)
    tot = Fraction(0)
    for y in outcomes(k, n):
        if multinomial_statistic(y, pf, stat) >= t - tau:
            w = Fraction(math.factorial(n))
            for yi, qi in zip(y, Q):
                w *= qi ** yi / math.factorial(yi)
            tot += w
    return float(tot)


@pytest.mark.parametrize("x,p_int", [
    ([0, 0, 120], [3, 2, 1]), ([90, 20, 10], [1, 1, 1]), ([0, 0, 50, 0], [1, 2, 3, 4]),
    ([30, 5, 5, 10], [1, 1, 1, 1]), ([0, 0, 0, 0, 30], [5, 4, 3, 2, 1]),
    ([18, 3, 3, 3, 3], [1, 1, 1, 1, 1]), ([0, 22, 0, 0, 0, 0], [1, 2, 3, 1, 2, 3]),
    ([1, 1, 1, 1, 1, 17], [1, 1, 1, 1, 1, 1])])
@pytest.mark.parametrize("stat", ["chisq", "llr", "prob"])
def test_small_pvalues_have_full_relative_precision(x, p_int, stat):
    ref = _exact_tail(x, p_int, stat)
    p = [v / sum(p_int) for v in p_int]
    for m in ("bypass", "mitm"):
        assert pvalue(x, p, stat, method=m) == pytest.approx(ref, rel=1e-12)


def test_small_power_has_full_relative_precision():
    p, q, n = [0.25] * 4, [0.4, 0.3, 0.2, 0.1], 24
    t = 40.0
    from fractions import Fraction
    ref = 0.0
    tab = table(p, n, "chisq", 2 / 3)
    ref = math.fsum(prob(x, q) for x, ty, _ in tab if ty >= t)
    for m in ("bypass", "mitm"):
        assert multinomial_power(q, p, n, t=t, method=m) == pytest.approx(ref, rel=1e-12)


def test_theta_bound_is_valid_and_fast():
    import random, time
    rng = random.Random(7)
    for _ in range(60):
        k = rng.choice([3, 4, 5]); n = rng.choice([30, 100])
        p = [rng.random() + 0.2 for _ in range(k)]
        p = [v / sum(p) for v in p]
        x = [0] * k
        for _ in range(n):
            x[rng.choices(range(k), p)[0]] += 1
        j = rng.randrange(k); d = min(x[(j + 1) % k], n // 3); x[j] += d; x[(j + 1) % k] -= d
        stat = rng.choice(["chisq", "llr", "prob"])
        exact = pvalue(x, p, stat)
        r = pvalue(x, p, stat, theta=1.0, full=True)
        if r.below_theta:
            assert r.pvalue >= exact * (1 - 1e-9)
    # an extreme table: a certified bound in well under a second
    t0 = time.perf_counter()
    r = pvalue([368, 29, 58, 37, 21, 231, 38, 45, 60, 17], [0.1] * 10, "prob", theta=1e-10, full=True)
    assert r.below_theta and r.pvalue < 1e-100 and time.perf_counter() - t0 < 5


def test_theta_stops_early():
    r = pvalue([40, 0, 0], [1 / 3] * 3, theta=1e-3, method="bypass", full=True)
    assert r.below_theta and r.pvalue < 1e-3


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("eps", [1e-2, 1e-6, 1e-12])
def test_high_mass_is_the_most_probable_outcomes(p, n, eps):
    listed, probs, mass = multinomial_outcomes(p, n, eps)
    full = {x: prob(x, p) for x in all_outcomes(len(p), n)}
    assert len(set(listed)) == len(listed)
    for x, w in zip(listed, probs):
        assert w == pytest.approx(full[x], rel=1e-10)
    assert mass == pytest.approx(sum(probs), abs=1e-12)
    assert 1 - eps - 1e-12 <= mass <= 1 - eps / 2 + 1e-12 or mass > 1 - 1e-12
    # a set of most probable outcomes: nothing outside is more probable
    inside = set(listed)
    lowest = min(probs)
    assert all(w <= lowest * (1 + 1e-9) for x, w in full.items() if x not in inside)


@pytest.mark.parametrize("p,n", CASES)
def test_expectation_brackets_non_convex_events(p, n):
    full = [(x, prob(x, p)) for x in outcomes(len(p), n)]
    events = [lambda x: x[0] > max(x[1:]),                     # plurality
              lambda x: max(x) - min(x) >= n // len(p),         # range
              lambda x: sum(c == 0 for c in x) / len(x),        # empty cells
              lambda x: max(abs(c - n * q) / math.sqrt(n * q)   # max-type test
                            for c, q in zip(x, p)) >= 1.5]
    for f in events:
        ref = sum(f(x) * w for x, w in full)
        lo, hi = multinomial_expectation(f, p, n, eps=1e-8)
        assert lo - 1e-12 <= ref <= hi + 1e-12
        assert hi - lo <= 1e-8 + 1e-15


def test_high_mass_large_n():
    p = [0.4, 0.3, 0.2, 0.1]
    outcomes_, probs, mass = multinomial_outcomes(p, 2000, 1e-9)
    assert 1 - 1e-9 <= mass <= 1 - 5e-10 + 1e-12
    assert len(outcomes_) < 0.01 * math.comb(2003, 3)


def test_errors():
    with pytest.raises(ValueError):
        pvalue([1, 2], [0.5, 0.5], stat="nope")
    with pytest.raises(Exception):
        pvalue([1, 2, 3], [0.5, 0.5])
    with pytest.raises(Exception):
        pvalue([1, -1], [0.5, 0.5])
    assert pvalue([1, 2], [1.0, 0.0]) == 0.0  # a count where p = 0
    assert pvalue([1, 0], [1.0, 0.0]) == 1.0
    with pytest.raises(Exception):
        pvalue([1, 2], [0.5, 0.5], method="bb")
    with pytest.raises(Exception):
        pvalue([1, 2], [0.5, 0.5], method="nope")
    with pytest.raises(Exception):
        multinomial_critical_value(1.5, [0.5, 0.5], 10)
    with pytest.raises(Exception):
        multinomial_outcomes([0.5, 0.5], 10, eps=0)
    with pytest.raises(ValueError):
        multinomial_expectation(lambda x: 2.0, [0.5, 0.5], 10)


# ---- certified bounds by the chain over the cells

BENFORD = [math.log10(1 + 1 / d) for d in range(1, 10)]


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("stat,lam", STATS)
def test_chain_bounds_contain_the_exact_pvalue(p, n, stat, lam):
    tab = table(p, n, stat, lam)
    for x, t, _ in tab[:: max(1, len(tab) // 10)]:
        tau = 1e-8 * max(abs(t), 1.0)
        ref = sum(pr for _, ty, pr in tab if ty >= t - tau)
        r = pvalue(x, p, stat, lam, method="dp", max_seconds=0.02, full=True)
        assert r.method == "dp"
        if r.exact:  # all values of the partial statistic were kept
            assert r.grid == 0 and r.p_lower == r.p_upper
        assert r.pvalue == r.p_upper
        assert r.p_lower <= ref * (1 + 1e-9) + 1e-15
        assert ref <= r.p_upper * (1 + 1e-9) + 1e-15


@pytest.mark.parametrize("stat,lam", STATS)
def test_chain_large_n_against_exact(stat, lam):
    import random
    rng = random.Random(3)
    p = [0.1, 0.15, 0.2, 0.25, 0.3]
    for n in (500, 2000):
        x = [0] * 5
        for _ in range(n):
            x[rng.choices(range(5), p)[0]] += 1
        exact = pvalue(x, p, stat, lam)
        r = pvalue(x, p, stat, lam, method="dp", full=True)
        assert r.p_lower <= exact * (1 + 1e-9) <= r.p_upper * (1 + 2e-9)
        assert r.p_upper - r.p_lower <= 1e-3 * r.p_upper


def test_chain_uniform_chisq_is_exact():
    # X^2 with a uniform p: the partial sums are on a lattice, the chain keeps them all
    x = [70, 41, 52, 48, 55, 39, 47, 50]
    p = [1 / 8] * 8
    r = pvalue(x, p, method="dp", full=True)
    ref = pvalue(x, p, method="mitm")
    assert r.exact and r.grid == 0 and r.p_lower == r.p_upper
    assert r.pvalue == pytest.approx(ref, rel=1e-9)
    # many cells: the exact methods are too slow, the chain is exact in 0.1 s
    x = [10, 6, 9, 12, 5, 8, 11, 7, 9, 13, 8, 6, 10, 9, 7, 12, 8, 9, 11, 6]
    r = multinomial_test(x, [1 / 20] * 20, method="dp")
    b = pvalue(x, [1 / 20] * 20, method="dp", max_seconds=math.inf, full=True)
    assert r.exact and r.method == "dp" and r.pvalue == b.pvalue
    assert 0 < r.pvalue < 1


def test_chain_benford_k9_large_n():
    import time
    x = [1146, 612, 457, 393, 274, 259, 216, 199, 175]
    t0 = time.perf_counter()
    r = multinomial_test(x, BENFORD, max_seconds=10)
    assert time.perf_counter() - t0 < 12
    assert not r.exact and r.method == "dp"
    assert 0.3 < r.p_lower <= r.p_upper < 0.4 and r.p_upper - r.p_lower < 1e-3
    assert r.pvalue == r.p_upper
    # a small p-value with full relative precision; the Chernoff bound is 0.05.
    # tol = 0.05: the grids stop at this width, not at the time limit, so the
    # result does not depend on the speed of the machine (about 1.4 s on an M4;
    # max_seconds = 10 alone stopped at a width of 6.6% on the CI runners)
    r = multinomial_test([1060, 596, 383, 257, 238, 199, 153, 138, 59], BENFORD,
                 method="dp", tol=0.05, max_seconds=120)
    assert r.note != "time limit"
    assert 1e-14 < r.p_lower <= r.p_upper < 1e-13
    assert r.p_upper - r.p_lower <= 0.05 * r.p_upper


def test_auto_stays_exact_when_fast():
    r = multinomial_test([3, 9, 8], [0.2, 0.3, 0.5], max_seconds=10)
    assert r.exact and r.method == "bypass" and r.p_lower == r.pvalue == r.p_upper
    r = multinomial_test([30, 41, 25, 22, 50, 32], [1 / 6] * 6, max_seconds=10)
    assert r.exact and r.method == "mitm"


def test_chain_errors():
    with pytest.raises(ValueError):
        pvalue([1, 2], [0.5, 0.5], max_seconds=-1)
    with pytest.raises(ValueError):
        pvalue([1, 2], [0.5, 0.5], method="dp", tol=0)


def test_rows_buffers_after_larger_k():
    """A rows call with a smaller k and a larger n after a call with a larger
    k (n + 1) must not read past the buffers of the first call (new process,
    so that no earlier call has made the buffers larger)."""
    import subprocess
    import sys
    code = (
        "from exactcounts import multinomial_test\n"
        "pvalue = lambda *a, **k: multinomial_test(*a, max_seconds=None, **k).pvalue\n"
        "p1 = [0.0050985368338073147, 0.33678225967701769, 0.21323680292988006, 0.25684416463039184, 0.18803823592890317]\n"
        "pvalue([1, 30, 21, 20, 17], p1, stat='cressie_read', method='bypass')\n"
        "p2 = [0.0012481432892214822, 0.67354355845800173, 0.32520829825277681]\n"
        "a = pvalue([0, 17, 96], p2, stat='prob', method='bypass')\n"
        "b = pvalue([0, 17, 96], p2, stat='prob', method='mitm')\n"
        "assert abs(a - b) <= 1e-9 * b, (a, b)\n"
    )
    for _ in range(3):
        subprocess.run([sys.executable, "-c", code], check=True)
