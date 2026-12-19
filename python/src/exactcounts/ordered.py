"""Tests on ordered categories.

The statistics depend on the counts through the cumulative counts, which
form a Markov chain; dynamic programming over this chain gives the exact
p-value of the Kolmogorov-Smirnov test, and the exact p-value or certified
bounds for the Cramer-von Mises, Anderson-Darling and Watson tests.
"""
from __future__ import annotations

from . import _core
from ._result import TestResult, counts, max_seconds as _max_seconds, method_alias, probs


def _one_or_two(p, y):
    if (p is None) == (y is None):
        raise ValueError("give either p (null probabilities) or y (second row of a 2 x k table)")


def _method(method, test):
    method = method_alias(method, "grid", "binning", test)
    if method not in ("auto", "dp", "binning"):
        raise ValueError("method must be 'auto', 'dp' or 'binning'")
    return method


def ks_test(x, p=None, *, y=None, max_seconds=60.0):
    """Exact discrete Kolmogorov-Smirnov test for ordered categories.

    x: counts per category (integers >= 0), in the natural order of the
    categories; not observations.
    With p (null probabilities, sum 1): the multinomial counts x against p.
    With y: x and y are the two rows of a 2 x k table, and the test is exact
    given the column totals (the permutation test with ties).
    max_seconds: time limit (default 60 s; math.inf or None: no limit); at the
    time limit, the test gives an error. For p below about 1e-300, the result
    is the certified interval [0, p_upper] (exact is False).
    """
    _one_or_two(p, y)
    ms = _max_seconds(max_seconds)
    x = counts(x)
    if y is None:
        return TestResult._from_core(_core.ks_counts(x, probs(p, k=len(x)), ms), "ks_test")
    return TestResult._from_core(_core.ks_table(x, counts(y, "y"), ms), "ks_test")


def cvm_test(x, p=None, *, y=None, stat="cvm", weights="t", grid=2000, method="auto",
             max_seconds=60.0):
    """Discrete Cramer-von Mises (stat="cvm") or Anderson-Darling ("ad") test.

    x: counts per category (integers >= 0), in the natural order; not
    observations. With p (null probabilities, sum 1): the multinomial counts
    x. With y: the Cramer-von Mises statistic of the 2 x k table with the
    rows x and y, exact given its column totals (with ties). Statistics of
    Choulakian, Lockhart and Stephens (1994), with the weights
    t_c = (p_c + p_{c+1}) / 2 (weights="t") or p_c ("p").

    The p-value is exact (exact is True) when the dynamic programming can
    keep the list of the values of the partial sum of each state (at most
    `grid` values). Else it gives certified bounds p_lower <= p <= p_upper,
    of width about (k - 2) p log(1 / p) / grid for a small p-value p.
    max_seconds: time limit (default 60 s; math.inf or None: no limit). The
    exact lists have half of it; binning, which follows, the rest; binning
    that does not end in time gives an error.

    Advanced options: grid (values of a state, and steps of the grid);
    method "auto" or "dp" (lists, then binning), "binning" (binning from the
    start; the old name "grid" is deprecated).

    Notes
    -----
    Each step of binning is direct sums, or one FFT in the cumulative count
    for each step of the grid (faster for large n: from about n = 5000 for
    k = 10); for grid >= 1024 the choice is automatic, and the rounding
    error of the FFT has a certified bound, added to the bounds.
    """
    _one_or_two(p, y)
    if stat not in ("cvm", "ad") or weights not in ("t", "p"):
        raise ValueError("stat must be 'cvm' or 'ad', weights 't' or 'p'")
    method = _method(method, "cvm_test")
    ms = _max_seconds(max_seconds)
    x = counts(x)
    if y is None:
        return TestResult._from_core(
            _core.cvm_counts(x, probs(p, k=len(x)), stat, weights, int(grid), method, ms), "cvm_test")
    if stat != "cvm":
        raise ValueError("y (2 x k table) is for stat='cvm' only")
    return TestResult._from_core(_core.cvm_table(x, counts(y, "y"), int(grid), method, ms), "cvm_test")


def watson_test(x, p, *, cells=1e7, method="auto", variant="choulakian", max_seconds=60.0):
    """Discrete Watson U^2 test for circular categories (months, directions).

    x: counts per category (integers >= 0), around the circle; not
    observations. p: null probabilities (sum 1).

    The p-value is exact when the dynamic programming can keep the pairs of
    partial sums of its paths (cost about that of a list of the outcomes:
    k = 6, n = 100: 0.4 s; less for a uniform p). Else a grid of `cells`
    cells gives certified bounds p_lower <= p <= p_upper; their width falls
    as 1 / cells. The default cells = 1e7 needs about 0.6 GB of memory (55
    bytes per cell); cells = 1e8 gives a 10 times narrower interval with
    5.5 GB.
    max_seconds: time limit (default 60 s; math.inf or None: no limit). The
    exact lists have half of it, the grid the rest; a grid that does not
    end in time gives an error.

    variant="choulakian" (default): U^2 of Choulakian, Lockhart and Stephens
    (1994). variant="brown": Brown's (1994) U_d^2 for grouped data
    (equations 4 and 5 of Humphreys and Ruxton 2017); the grid gives only an
    upper bound (U_d^2 <= U^2 + C0, so p_lower = 0).
    Advanced options: cells; method "auto" or "dp" (lists, then the grid),
    "binning" (the grid from the start; the old name "grid" is deprecated).
    """
    method = _method(method, "watson_test")
    if variant not in ("choulakian", "brown"):
        raise ValueError("variant must be 'choulakian' or 'brown'")
    ms = _max_seconds(max_seconds)
    x = counts(x)
    return TestResult._from_core(
        _core.watson_counts(x, probs(p, k=len(x)), float(cells), method, variant, ms), "watson_test")
