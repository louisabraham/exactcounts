"""Tests of the multinomial package against full enumeration."""

import itertools
import math

import pytest

from multinomial import (cdf, critical_value, expectation, high_mass_outcomes, power,
                         pvalue, statistic)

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
    return [(x, statistic(x, p, stat, lam), prob(x, p)) for x in outcomes(len(p), n)]


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("stat,lam", STATS)
def test_pvalue_matches_enumeration(p, n, stat, lam):
    tab = table(p, n, stat, lam)
    for x, t, _ in tab[:: max(1, len(tab) // 25)]:
        tau = 1e-8 * max(abs(t), 1.0)
        ref = sum(pr for _, ty, pr in tab if ty >= t - tau)
        assert pvalue(x, p, stat, lam) == pytest.approx(ref, abs=1e-12)
        if stat != "prob":
            assert pvalue(x, p, stat, lam, method="bb") == pytest.approx(ref, abs=1e-12)


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("stat,lam", STATS)
def test_cdf_critical_value_power_match_enumeration(p, n, stat, lam):
    tab = table(p, n, stat, lam)
    q = [i + 1.0 for i in range(len(p))]
    q = [v / sum(q) for v in q]
    vals = sorted({t for _, t, _ in tab})
    mids = [(a + b) / 2 for a, b in zip(vals, vals[1:]) if b - a > 1e-9 * (1 + abs(b))]
    for t in mids[:: max(1, len(mids) // 6)]:
        assert cdf(t, p, n, stat, lam) == pytest.approx(
            sum(pr for _, ty, pr in tab if ty < t), abs=1e-12)
        ref_power = sum(prob(x, q) for x, ty, _ in tab if ty >= t)
        assert power(q, p, n, stat=stat, lam=lam, t=t) == pytest.approx(ref_power, abs=1e-12)
    for alpha in [0.2, 0.05, 0.01]:
        c = critical_value(alpha, p, n, stat, lam)
        size = sum(pr for _, ty, pr in tab if ty >= c)
        assert size <= alpha + 1e-12
        lower = [v for v in vals if v < c - 1e-7 * (1 + abs(c))]
        if lower:  # a smaller critical value would exceed alpha
            assert sum(pr for _, ty, pr in tab if ty >= lower[-1]) > alpha - 1e-12


def test_power_uses_the_critical_value():
    p, q, n = [0.25] * 4, [0.4, 0.2, 0.2, 0.2], 40
    c = critical_value(0.05, p, n)
    assert power(q, p, n, alpha=0.05) == power(q, p, n, t=c)
    assert power(p, p, n, alpha=0.05) <= 0.05 + 1e-12


def test_large_n_agrees_between_methods():
    p = [0.25] * 4
    x = [2600, 2400, 2550, 2450]
    a = pvalue(x, p)
    b = pvalue(x, p, method="bb")
    assert a == pytest.approx(b, rel=1e-9, abs=1e-12)


def test_theta_stops_early():
    r = pvalue([40, 0, 0], [1 / 3] * 3, theta=1e-3, full=True)
    assert r["below_theta"] and r["pvalue"] < 1e-3


@pytest.mark.parametrize("p,n", CASES)
@pytest.mark.parametrize("eps", [1e-2, 1e-6, 1e-12])
def test_high_mass_is_the_most_probable_outcomes(p, n, eps):
    listed, probs, mass = high_mass_outcomes(p, n, eps)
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
        lo, hi = expectation(f, p, n, eps=1e-8)
        assert lo - 1e-12 <= ref <= hi + 1e-12
        assert hi - lo <= 1e-8 + 1e-15


def test_high_mass_large_n():
    p = [0.4, 0.3, 0.2, 0.1]
    outcomes_, probs, mass = high_mass_outcomes(p, 2000, 1e-9)
    assert 1 - 1e-9 <= mass <= 1 - 5e-10 + 1e-12
    assert len(outcomes_) < 0.01 * math.comb(2003, 3)


def test_errors():
    with pytest.raises(ValueError):
        pvalue([1, 2], [0.5, 0.5], stat="nope")
    with pytest.raises(Exception):
        pvalue([1, 2, 3], [0.5, 0.5])
    with pytest.raises(Exception):
        pvalue([1, -1], [0.5, 0.5])
    with pytest.raises(Exception):
        pvalue([1, 2], [0.5, 0.0])
    with pytest.raises(Exception):
        pvalue([1, 2], [0.5, 0.5], stat="prob", method="bb")
    with pytest.raises(Exception):
        critical_value(1.5, [0.5, 0.5], 10)
    with pytest.raises(Exception):
        high_mass_outcomes([0.5, 0.5], 10, eps=0)
    with pytest.raises(ValueError):
        expectation(lambda x: 2.0, [0.5, 0.5], 10)
