"""Goodness of fit for the multinomial distribution.

stat="chisq" (Pearson X^2), "llr" (log-likelihood ratio G), "cressie_read"
(power divergence with parameter lam) or "prob" (probability of the outcome:
the exact multinomial test). method="rows" sums one binomial probability per
row of outcomes, O(n^((k-2)/2)); "mitm" (meet in the middle) splits the
categories in two groups, O(n^(ceil(k/2)/2) log n); "auto" uses rows for
k < 6; "bb" is the branch and bound of Bejerano et al. (2004), for comparison.
"""

from __future__ import annotations

import math

from . import _core
from ._result import TestResult

_STATS = ("chisq", "llr", "cressie_read", "prob")


def _probs(p, name="p"):
    p = [float(v) for v in p]
    if len(p) < 2:
        raise ValueError(f"{name} must have at least 2 categories")
    return p


def _stat(stat):
    if stat not in _STATS:
        raise ValueError(f"stat must be one of {', '.join(_STATS)}")
    return stat


def statistic(x, p, stat="chisq", lam=2.0 / 3.0):
    """Value of the statistic for the counts x under the null p.

    For stat="prob", the value is -log P(X = x).
    """
    p = _probs(p)
    x = [int(v) for v in x]
    if len(x) != len(p):
        raise ValueError("x and p must have the same length")
    s = sum(p)
    p = [v / s for v in p]
    n = sum(x)
    m = [n * v for v in p]
    _stat(stat)
    if stat == "prob":
        return -(math.lgamma(n + 1) + sum(c * math.log(q) - math.lgamma(c + 1)
                                          for c, q in zip(x, p)))
    if stat == "chisq" or (stat == "cressie_read" and lam == 1.0):
        return sum((c - e) ** 2 / e for c, e in zip(x, m))
    if stat == "llr" or (stat == "cressie_read" and lam == 0.0):
        return 2.0 * sum(c * math.log(c / e) for c, e in zip(x, m) if c > 0)
    if lam <= -1.0:
        raise ValueError("cressie_read needs lam > -1")
    return 2.0 / (lam * (lam + 1.0)) * sum(c * ((c / e) ** lam - 1.0)
                                           for c, e in zip(x, m) if c > 0)


def pvalue(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
           rtol=1e-8, full=False):
    """Exact p-value of the counts x for the null hypothesis p.

    p(x) = P(T(X) >= T(x)) for X ~ Mult(n, p), n = sum(x). Outcomes whose
    statistic equals T(x) up to rtol * max(|T(x)|, 1) count as extreme.

    Parameters
    ----------
    x : sequence of int
        Observed counts.
    p : sequence of float
        Null probabilities (normalized to sum to 1).
    stat : {"chisq", "llr", "cressie_read", "prob"}
    lam : float
        Parameter of the Cressie-Read statistic (lam > -1).
    method : {"auto", "rows", "mitm", "bb"}
        "auto" (default) uses "rows" for k < 6 and "mitm" (meet in the
        middle) from k = 6. "bb" is the branch and bound of Bejerano,
        Friedman and Tishby (2004), for comparison (not for stat="prob").
    theta : float
        If > 0, only "p < theta" is needed: a certified upper bound on the
        p-value (Chernoff's inequality for the Poisson representation, cost
        O(k n)) is computed first, and if it is below theta it is returned
        (full=True reports it in "below_theta"); otherwise the computation
        may still stop as soon as p < theta is certain. Use it for very small
        p-values, whose exact value can be costly for large k.
    full : bool
        Return a dict with the p-value and counters instead of a float.
    """
    r = _core.pvalue(_probs(p), [int(v) for v in x], _stat(stat), float(lam),
                     method, float(theta), float(rtol))
    return r if full else r["pvalue"]


def gof_test(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
             rtol=1e-8):
    """Exact multinomial goodness-of-fit test of the counts x against p.

    Returns a TestResult (statistic, exact p-value). See pvalue for the
    parameters; with theta > 0 the p-value may be a certified upper bound
    below theta (then exact is False).
    """
    r = pvalue(x, p, stat, lam, method=method, theta=theta, rtol=rtol, full=True)
    st = statistic(x, p, stat, lam)
    m = method if method != "auto" else ("mitm" if len(p) >= 6 else "rows")
    if r["below_theta"]:
        return TestResult(st, r["pvalue"], 0.0, r["pvalue"], False, m)
    return TestResult(st, r["pvalue"], r["pvalue"], r["pvalue"], True, m)


def _method(method):
    if method not in ("auto", "rows", "mitm"):
        raise ValueError("method must be 'auto', 'rows' or 'mitm'")
    return method


def cdf(t, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """P(T(X) < t) for X ~ Mult(n, p)."""
    return _core.cdf(_probs(p), int(n), float(t), _stat(stat), float(lam),
                     _method(method))


def critical_value(alpha, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).

    The test that rejects when T(x) >= t has level alpha.
    """
    return _core.critical_value(_probs(p), int(n), float(alpha), _stat(stat),
                                float(lam), _method(method))


def power(q, p, n, alpha=0.05, stat="chisq", lam=2.0 / 3.0, *, t=None,
          method="auto"):
    """Exact power at the alternative q of the level-alpha test of p.

    P_q(T_p(X) >= t) for X ~ Mult(n, q), with t the critical value of level
    alpha under p (or the given t), and T computed with the null p.
    """
    p = _probs(p)
    if t is None:
        t = critical_value(alpha, p, n, stat, lam, method=method)
    return _core.power(p, _probs(q, "q"), int(n), float(t), _stat(stat),
                       float(lam), _method(method))


def high_mass_outcomes(p, n, eps=1e-10, *, max_outcomes=10_000_000):
    """The most probable outcomes of Mult(n, p), with total mass >= 1 - eps.

    Returns (outcomes, probs, mass): a list of count tuples, their
    probabilities, and their total mass, which is in [1 - eps, 1 - eps/2].
    The set is {y : P(X = y) > tau} for a level tau; it has
    O((n log(1/eps))^((k-1)/2)) outcomes.
    """
    p = _probs(p)
    r = _core.high_mass(p, int(n), float(eps), int(max_outcomes))
    k, x = len(p), r["x"]
    outcomes = [tuple(x[i:i + k]) for i in range(0, len(x), k)]
    return outcomes, r["prob"], r["mass"]


def expectation(f, p, n, eps=1e-10, *, max_outcomes=10_000_000):
    """E f(X) to within eps, for X ~ Mult(n, p) and any f with 0 <= f <= 1.

    f takes a tuple of counts. For an event A, f = indicator of A gives
    P(X in A). Returns (lower, upper) with lower <= E f(X) <= upper and
    upper - lower = 1 - mass <= eps: f is evaluated on the most probable
    outcomes only (high_mass_outcomes).

    >>> # probability that category 0 has the largest count (strictly)
    >>> lo, hi = expectation(lambda x: x[0] > max(x[1:]), [0.4, 0.35, 0.25], 50)
    """
    outcomes, probs, mass = high_mass_outcomes(p, n, eps, max_outcomes=max_outcomes)
    s = 0.0
    for x, w in zip(outcomes, probs):
        v = float(f(x))
        if not 0.0 <= v <= 1.0:
            raise ValueError("f must take values in [0, 1]")
        s += v * w
    return s, s + max(0.0, 1.0 - mass)
