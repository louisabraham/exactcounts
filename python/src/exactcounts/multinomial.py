"""Multinomial tests: counts per category against known probabilities.

stat="chisq" (Pearson X^2), "llr" (log-likelihood ratio G), "cressie_read"
(power divergence with parameter lam) or "prob" (probability of the outcome:
the exact multinomial test).
"""

from __future__ import annotations

import math
import warnings

from . import _core
from ._result import TestResult, counts, max_seconds as _max_seconds, probs

_STATS = ("chisq", "llr", "cressie_read", "prob")
_METHODS = ("auto", "bypass", "mitm", "dp")


def _stat(stat):
    if stat not in _STATS:
        raise ValueError(f"stat must be one of {', '.join(_STATS)}")
    return stat


def multinomial_statistic(x, p, stat="chisq", lam=2.0 / 3.0):
    """Value of the statistic for the counts x under the null p.

    x: counts per category (integers >= 0), not observations.
    For stat="prob", the value is -log P(X = x).
    """
    x = counts(x)
    p = probs(p, k=len(x), normalize=True)
    n = sum(x)
    m = [n * v for v in p]
    _stat(stat)
    if any(e == 0 and c > 0 for c, e in zip(x, m)):
        return math.inf  # a category with p = 0 has a positive count
    if stat == "prob":
        return -(math.lgamma(n + 1) + sum(c * math.log(q) - math.lgamma(c + 1)
                                          for c, q in zip(x, p) if q > 0))
    if stat == "chisq" or (stat == "cressie_read" and lam == 1.0):
        return sum((c - e) ** 2 / e for c, e in zip(x, m) if e > 0)
    if stat == "llr" or (stat == "cressie_read" and lam == 0.0):
        return 2.0 * sum(c * math.log(c / e) for c, e in zip(x, m) if c > 0)
    if not lam > -1.0:
        raise ValueError("cressie_read needs lam > -1")
    return 2.0 / (lam * (lam + 1.0)) * sum(c * ((c / e) ** lam - 1.0)
                                           for c, e in zip(x, m) if c > 0)


def _run(x, p, stat, lam, method, theta, rtol, max_seconds, tol):
    if method not in _METHODS:
        raise ValueError("method must be 'auto', 'bypass', 'mitm' or 'dp'")
    if not tol > 0:
        raise ValueError("tol must be > 0")
    x = counts(x)
    p = probs(p, k=len(x), normalize=True)
    r = _core.multinomial_test(p, x, _stat(stat), float(lam), method, float(theta),
                               float(rtol), max_seconds, float(tol))
    return x, p, r


def multinomial_test(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
                     rtol=1e-8, max_seconds=60.0, tol=1e-3):
    """Exact multinomial test: do the counts x follow the probabilities p?

    The p-value is P(T(X) >= T(x)) for X ~ Mult(n, p), n = sum(x), with the
    statistic T of `stat`. Outcomes whose statistic equals T(x) up to
    rtol * max(|T(x)|, 1) count as extreme.

    Parameters
    ----------
    x : sequence of int
        Counts per category (integers >= 0), not observations. To test
        observations, tabulate them first (numpy.bincount).
    p : sequence of float
        Null probabilities, with a sum of 1. A category with p = 0 must have
        the count 0 (else the p-value is 0).
    stat : {"chisq", "llr", "cressie_read", "prob"}
        Pearson X^2, the log-likelihood ratio G, the Cressie-Read power
        divergence with parameter lam, or the probability of the outcome.
    lam : float
        Parameter of the Cressie-Read statistic (lam > -1).
    method : {"auto", "bypass", "mitm", "dp"}
        "bypass" (last-level bypass) and "mitm" (meet in the middle) are
        exact. "dp" (dynamic programming) gives the exact p-value when the
        partial statistic takes few values (X^2 with a uniform p), else
        certified bounds. "auto" uses "bypass" for k < 5 and "mitm" from
        k = 5, and "dp" when the exact method does not end in time.
    theta : float
        If > 0, only "p < theta" is needed: a certified upper bound of the
        p-value (Chernoff's inequality) is returned if it is below theta
        (below_theta is then True). Use it for very small p-values.
    max_seconds : float or None
        Time limit (default 60 s; math.inf or None: no limit). The p-value is
        exact if the computation ends in time; else the result has certified
        bounds p_lower <= p <= p_upper (exact is False, pvalue is p_upper).
        With an explicit exact method ("bypass", "mitm"), the time limit
        gives an error.
    tol : float
        "dp" refines its bounds until p_upper - p_lower <= tol * p_upper.
    rtol : float
        Relative tolerance for the ties with the observed statistic.

    Returns
    -------
    TestResult, with the diagnostics note, work, grid and below_theta.

    Notes
    -----
    Costs (k categories, n trials): "bypass" O(n^((k-2)/2)), "mitm"
    O(n^(ceil(k/2)/2) log n) and at most 2^24 listed points; "dp" about
    k n G operations with G bins (G = 256, then larger grids), and at most
    about 1.5 GB (n <= 3.7e7). With a time limit, "auto" gives the exact
    method half of max_seconds when its predicted time fits, and "dp" the
    rest. For p-values below about 1e-20, the cuts of "dp" put a floor
    under its upper bound (note "cut"): use theta or an exact method.
    """
    ms = _max_seconds(max_seconds)
    x, p, r = _run(x, p, stat, lam, method, theta, rtol, ms, tol)
    st = multinomial_statistic(x, p, stat, lam)
    res = TestResult(st, r["pvalue"], r["p_lower"], r["p_upper"], bool(r["exact"]), r["method"],
                     r["note"], int(r["evaluations"]), int(r["grid"]), bool(r["below_theta"]))
    res._warn_if_wide("multinomial_test")
    return res


def multinomial_pvalue(x, p, stat="chisq", lam=2.0 / 3.0, *, method="auto", theta=0.0,
                       rtol=1e-8, max_seconds=0.0, tol=1e-3, full=False):
    """Deprecated: use multinomial_test(...).pvalue.

    Returns the p-value (float), or with full=True a dict with "pvalue",
    "exact", "p_lower", "p_upper", "method", "grid", "below_theta",
    "outcomes" and "evaluations". max_seconds = 0 (the default here): no
    time limit.
    """
    warnings.warn("multinomial_pvalue is deprecated; use multinomial_test(...).pvalue "
                  "(the diagnostics are fields of its result)", DeprecationWarning, stacklevel=2)
    if max_seconds is not None and not float(max_seconds) >= 0:
        raise ValueError("max_seconds must be >= 0")
    ms = math.inf if max_seconds is None or float(max_seconds) == 0 else float(max_seconds)
    _, _, r = _run(x, p, stat, lam, method, theta, rtol, ms, tol)
    return r if full else r["pvalue"]


def _method(method):
    if method not in ("auto", "bypass", "mitm"):
        raise ValueError("method must be 'auto', 'bypass' or 'mitm'")
    return method


def multinomial_cdf(t, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """P(T(X) < t) for X ~ Mult(n, p)."""
    return _core.cdf(probs(p, normalize=True), int(n), float(t), _stat(stat), float(lam),
                     _method(method))


def multinomial_critical_value(alpha, p, n, stat="chisq", lam=2.0 / 3.0, *, method="auto"):
    """Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).

    The test that rejects when T(x) >= t has level alpha.
    """
    return _core.critical_value(probs(p, normalize=True), int(n), float(alpha), _stat(stat),
                                float(lam), _method(method))


def multinomial_power(q, p, n, alpha=0.05, stat="chisq", lam=2.0 / 3.0, *, t=None,
                      method="auto"):
    """Exact power at the alternative q of the level-alpha test of p.

    P_q(T_p(X) >= t) for X ~ Mult(n, q), with t the critical value of level
    alpha under p (or the given t), and T computed with the null p.
    """
    p = probs(p, normalize=True)
    if t is None:
        t = multinomial_critical_value(alpha, p, n, stat, lam, method=method)
    return _core.power(p, probs(q, "q", k=len(p), normalize=True), int(n), float(t),
                       _stat(stat), float(lam), _method(method))


def multinomial_outcomes(p, n, eps=1e-10, *, max_outcomes=10_000_000):
    """The most probable outcomes of Mult(n, p), with total mass >= 1 - eps.

    Returns (outcomes, probs, mass): a list of count tuples, their
    probabilities, and their total mass, which is in [1 - eps, 1 - eps/2].
    The set is {y : P(X = y) > tau} for a level tau; it has
    O((n log(1/eps))^((k-1)/2)) outcomes.
    """
    p = probs(p, normalize=True)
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
    outcomes, prob, mass = multinomial_outcomes(p, n, eps, max_outcomes=max_outcomes)
    s = 0.0
    for x, w in zip(outcomes, prob):
        v = float(f(x))
        if not 0.0 <= v <= 1.0:
            raise ValueError("f must take values in [0, 1]")
        s += v * w
    return s, s + max(0.0, 1.0 - mass)
