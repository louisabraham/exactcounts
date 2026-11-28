"""Tests on ordered categories.

The statistics depend on the counts through the cumulative counts, which
form a Markov chain; a dynamic program over this chain gives the exact
p-value of the Kolmogorov-Smirnov test, and the exact p-value or certified
bounds for the Cramer-von Mises, Anderson-Darling and Watson tests.
"""
from __future__ import annotations

from . import _core
from ._result import TestResult


def _ints(x, name="x"):
    x = [int(v) for v in x]
    if len(x) < 2:
        raise ValueError(f"{name} must have at least 2 categories")
    return x


def _probs(p):
    p = [float(v) for v in p]
    if len(p) < 2:
        raise ValueError("p must have at least 2 categories")
    return p


def _one_or_two(p, y):
    if (p is None) == (y is None):
        raise ValueError("give either p (one sample) or y (two samples)")


def ks_test(x, p=None, *, y=None):
    """Exact discrete Kolmogorov-Smirnov test for ordered categories.

    One sample: counts x against the null probabilities p (the categories in
    their natural order). Two samples: counts x and y, exact conditional test
    given the pooled counts (the permutation test with ties).
    """
    _one_or_two(p, y)
    if y is None:
        return TestResult._from_core(_core.ks_1sample(_ints(x), _probs(p)))
    return TestResult._from_core(_core.ks_2sample(_ints(x), _ints(y, "y")))


def cvm_test(x, p=None, *, y=None, stat="cvm", weights="t", grid=2000, method="auto"):
    """Discrete Cramer-von Mises (stat="cvm") or Anderson-Darling ("ad") test.

    Statistics of Choulakian, Lockhart and Stephens (1994), with the weights
    t_c = (p_c + p_{c+1}) / 2 (weights="t") or p_c ("p").
    Two samples (y given): the two-sample CvM statistic with ties.

    method="intervals": each state of the chain keeps the partial sums of
    the statistic as at most `grid` intervals. When the partial sums of each
    state take at most `grid` values, the p-value is exact (exact is True);
    else near values are merged and the result gives certified bounds
    p_lower <= p <= p_upper. method="grid": the partial sums are rounded down
    to `grid` steps; certified bounds. method="auto" (default): the intervals
    while they are exact; when values must be merged, the grid continues from
    the exact states of the intervals. For the same time, "intervals" has
    narrower bounds than the grid for few categories (k <= 6) and a p-value
    that is not small, and wider bounds otherwise. The width of the grid is
    about
    (k - 2) p log(1 / p) / grid for a small p-value p.
    """
    _one_or_two(p, y)
    if stat not in ("cvm", "ad") or weights not in ("t", "p"):
        raise ValueError("stat must be 'cvm' or 'ad', weights 't' or 'p'")
    if method not in ("auto", "intervals", "grid"):
        raise ValueError("method must be 'auto', 'intervals' or 'grid'")
    if y is None:
        return TestResult._from_core(
            _core.cvm_1sample(_ints(x), _probs(p), stat, weights, int(grid), method))
    if stat != "cvm":
        raise ValueError("the two-sample test is for stat='cvm' only")
    return TestResult._from_core(_core.cvm_2sample(_ints(x), _ints(y, "y"), int(grid), method))


def watson_test(x, p, *, cells=1e8, method="auto"):
    """Discrete Watson U^2 test for circular categories (months, directions).

    method="lists": each state of the chain keeps the pairs of partial sums
    of its paths; the p-value is exact. The cost is about that of a list of
    the outcomes (k = 6, n = 100: 0.4 s; less for a uniform p), and the lists
    stop (ValueError) above cells / 16 pairs in one step. method="grid":
    certified bounds; the width falls as 1 / cells (about 0.015 for k = 12,
    n = 73 with the default, which uses about 3 s and 5 GB of memory; use
    cells=2e7, 1 GB, for a quick, wider result). method="auto" (default):
    the lists, and the grid when they stop.
    """
    if method not in ("auto", "lists", "grid"):
        raise ValueError("method must be 'auto', 'lists' or 'grid'")
    try:
        return TestResult._from_core(
            _core.watson_1sample(_ints(x), _probs(p), float(cells), method))
    except RuntimeError as e:
        raise ValueError(str(e)) from None


def maxz_test(x, p, *, continuity=True):
    """Exact family-wise p-value of the largest |z| over the categories.

    z_i = (x_i - n p_i) / sqrt(n p_i (1 - p_i)), with a continuity correction
    by default (as in digit tests). This replaces Bonferroni's bound.
    """
    return TestResult._from_core(_core.maxz_1sample(_ints(x), _probs(p), bool(continuity)))


def box_probability(b, n, *, p=None, K=None):
    """P(X_i <= b_i for all i).

    X ~ Mult(n, p) (give p), or X multivariate hypergeometric: n draws from
    an urn with K_i items of color i (give K). Levin's representation.
    """
    if (p is None) == (K is None):
        raise ValueError("give either p (multinomial) or K (hypergeometric)")
    b = [int(v) for v in b]
    if p is not None:
        return _core.box_multinomial(b, _probs(p), int(n))
    return _core.box_hypergeometric(b, [int(v) for v in K], int(n))
