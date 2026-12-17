"""Multinomial tests: counts against known probabilities.

stat="chisq" (Pearson X^2), "llr" (log-likelihood ratio G), "cressie_read"
(power divergence with parameter lam) or "prob" (probability of the outcome:
the exact multinomial test). method="bypass" (last-level bypass) sums one
binomial tail per row of outcomes, O(n^((k-2)/2)); "mitm" (meet in the middle) splits the
categories in two groups, O(n^(ceil(k/2)/2) log n); "auto" uses the bypass
for k < 5. Both sum the tail P(T >= t) directly, so a small p-value keeps its
relative precision.
method="dp" is dynamic programming over the categories for large n: exact when the partial
statistic of each state takes few values (X^2 with a uniform p), else
certified bounds p_lower <= p <= p_upper with the partial statistic in G bins
(cost about k n G with direct sums, or k sqrt(n) G log(n G) with one FFT per
step, chosen automatically); "auto" uses it when max_seconds > 0 and the exact
method is too slow.
"""

from __future__ import annotations

import math

from . import _core
from ._result import TestResult

_STATS = ("chisq", "llr", "cressie_read", "prob")
# the names of the methods (as in the paper) and those of the C++ core
_METHODS = {"auto": "auto", "bypass": "rows", "mitm": "mitm", "dp": "chain"}
_NAMES = {v: k for k, v in _METHODS.items()}


def _probs(p, name="p"):
    p = [float(v) for v in p]
    if len(p) < 2:
        raise ValueError(f"{name} must have at least 2 categories")
    return p


def _stat(stat):
    if stat not in _STATS:
        raise ValueError(f"stat must be one of {', '.join(_STATS)}")
    return stat


def multinomial_statistic(x, p, stat="chisq", lam=2.0 / 3.0):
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


def multinomial_pvalue(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
           rtol=1e-8, max_seconds=0.0, tol=1e-3, full=False):
    """P-value of the counts x for the null hypothesis p.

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
    method : {"auto", "bypass", "mitm", "dp"}
        "bypass" (last-level bypass) and "mitm" (meet in the middle) are
        exact. "dp" is dynamic programming over the
        categories whose state is the cumulative count and the partial statistic. It
        first keeps the values of the partial statistic of each state with
        no rounding, as long as a state has at most 8192 of them: this ends
        for X^2 with a uniform p (k = 37, n = 1000: 1 s), and the result is
        exact, or has a width equal to the probability of the outcomes tied
        with the observed statistic when the rounding bounds are above rtol.
        Else it gives certified bounds p_lower <= p <= p_upper (full=True;
        the float result is p_upper) with the partial statistic in G bins,
        refined (G = 256, then larger grids; the width is about proportional
        to 1 / G) until p_upper - p_lower <= tol * p_upper or until
        max_seconds. For k = 9 and n = 7683 this takes about 1 s. Each step
        is direct sums or one FFT (the law as independent Poisson counts
        conditioned on their sum), whichever needs fewer operations; the FFT
        is faster for large n (from about n = 3e5 for k = 9), and its rounding
        error has a certified bound, added to the bounds.
        "auto" (default) uses "bypass" for k < 5 and "mitm" from k = 5. With
        max_seconds > 0, if the predicted time of the exact method is above
        max_seconds, "auto" uses "dp"; else the exact method has
        max_seconds / 2, and if it does not end, "dp" has the time that
        is left. With max_seconds = 0 (default), "auto" is exact, with no
        time limit.
    theta : float
        If > 0, only "p < theta" is needed: a certified upper bound on the
        p-value (Chernoff's inequality for the Poisson representation, cost
        O(k n)) is computed first, and if it is below theta it is returned
        (full=True reports it in "below_theta"); otherwise the p-value is
        computed as with theta = 0. Use it for very small
        p-values, whose exact value can be costly for large k.
    max_seconds : float
        Time limit for "auto" and "dp" (0: no limit).
    tol : float
        Relative width at which "dp" stops: p_upper - p_lower <=
        tol * p_upper.
    full : bool
        Return a dict instead of a float: "pvalue", "exact", "p_lower",
        "p_upper", "method" (the method used: bypass, mitm, dp or
        chernoff), "grid" (dp: bins of the last run, 0 when the values were kept
        with no rounding), "below_theta" and counters.
    """
    if method not in _METHODS:
        raise ValueError("method must be 'auto', 'bypass', 'mitm' or 'dp'")
    if not max_seconds >= 0:
        raise ValueError("max_seconds must be >= 0")
    if not tol > 0:
        raise ValueError("tol must be > 0")
    r = _core.pvalue(_probs(p), [int(v) for v in x], _stat(stat), float(lam),
                     _METHODS[method], float(theta), float(rtol), float(max_seconds),
                     float(tol))
    r["method"] = _NAMES.get(r["method"], r["method"])
    return r if full else r["pvalue"]


def multinomial_test(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
             rtol=1e-8, max_seconds=0.0, tol=1e-3):
    """Multinomial test of the counts x against the null probabilities p.

    Returns a TestResult. With an exact method, exact is True and
    p_lower == p_upper == pvalue. With dynamic programming (method="dp", or "auto"
    with max_seconds > 0 when the exact method is too slow), exact is False
    unless it could keep all values of the partial statistic,
    p_lower <= p <= p_upper and pvalue == p_upper. With theta > 0 the p-value
    may be a certified upper bound below theta (exact is False, p_lower = 0).
    TestResult.method is the method used. See multinomial_pvalue for the parameters.
    """
    r = multinomial_pvalue(x, p, stat, lam, method=method, theta=theta, rtol=rtol,
               max_seconds=max_seconds, tol=tol, full=True)
    st = multinomial_statistic(x, p, stat, lam)
    return TestResult(st, r["pvalue"], r["p_lower"], r["p_upper"],
                      bool(r["exact"]), r["method"])


def _method(method):
    if method not in ("auto", "bypass", "mitm"):
        raise ValueError("method must be 'auto', 'bypass' or 'mitm'")
    return _METHODS[method]


def multinomial_cdf(t, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """P(T(X) < t) for X ~ Mult(n, p)."""
    return _core.cdf(_probs(p), int(n), float(t), _stat(stat), float(lam),
                     _method(method))


def multinomial_critical_value(alpha, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).

    The test that rejects when T(x) >= t has level alpha.
    """
    return _core.critical_value(_probs(p), int(n), float(alpha), _stat(stat),
                                float(lam), _method(method))


def multinomial_power(q, p, n, alpha=0.05, stat="chisq", lam=2.0 / 3.0, *, t=None,
          method="auto"):
    """Exact power at the alternative q of the level-alpha test of p.

    P_q(T_p(X) >= t) for X ~ Mult(n, q), with t the critical value of level
    alpha under p (or the given t), and T computed with the null p.
    """
    p = _probs(p)
    if t is None:
        t = multinomial_critical_value(alpha, p, n, stat, lam, method=method)
    return _core.power(p, _probs(q, "q"), int(n), float(t), _stat(stat),
                       float(lam), _method(method))


def multinomial_outcomes(p, n, eps=1e-10, *, max_outcomes=10_000_000):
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


def multinomial_expectation(f, p, n, eps=1e-10, *, max_outcomes=10_000_000):
    """E f(X) to within eps, for X ~ Mult(n, p) and any f with 0 <= f <= 1.

    f takes a tuple of counts. For an event A, f = indicator of A gives
    P(X in A). Returns (lower, upper) with lower <= E f(X) <= upper and
    upper - lower = 1 - mass <= eps: f is evaluated on the most probable
    outcomes only (multinomial_outcomes).

    >>> # probability that category 0 has the largest count (strictly)
    >>> lo, hi = multinomial_expectation(lambda x: x[0] > max(x[1:]), [0.4, 0.35, 0.25], 50)
    """
    outcomes, probs, mass = multinomial_outcomes(p, n, eps, max_outcomes=max_outcomes)
    s = 0.0
    for x, w in zip(outcomes, probs):
        v = float(f(x))
        if not 0.0 <= v <= 1.0:
            raise ValueError("f must take values in [0, 1]")
        s += v * w
    return s, s + max(0.0, 1.0 - mass)
