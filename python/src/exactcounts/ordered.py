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
        raise ValueError("give either p (null probabilities) or y (second row of a 2 x k table)")


def ks_test(x, p=None, *, y=None):
    """Exact discrete Kolmogorov-Smirnov test for ordered categories.

    With p, multinomial counts: the counts x against the null probabilities p
    (the categories in their natural order). With y, 2 x k table: x and y are
    its two rows, and the test is exact given the row and column totals (the
    permutation test with ties).
    """
    _one_or_two(p, y)
    if y is None:
        return TestResult._from_core(_core.ks_1sample(_ints(x), _probs(p)))
    return TestResult._from_core(_core.ks_2sample(_ints(x), _ints(y, "y")))


def _check_method(method):
    if method not in ("auto", "lists", "grid"):
        raise ValueError("method must be 'auto', 'lists' or 'grid'")


def cvm_test(x, p=None, *, y=None, stat="cvm", weights="t", grid=2000, method="auto"):
    """Discrete Cramer-von Mises (stat="cvm") or Anderson-Darling ("ad") test.

    Statistics of Choulakian, Lockhart and Stephens (1994), with the weights
    t_c = (p_c + p_{c+1}) / 2 (weights="t") or p_c ("p").
    With p: multinomial counts x. With y: the Cramer-von Mises statistic of the
    2 x k table with the rows x and y, exact given its totals (with ties).

    method="lists": each state of the chain keeps a list of at most `grid`
    intervals of the partial sum. When the partial sums of each state take
    at most `grid` values, the p-value is exact (exact is True); else near
    values are merged and the result gives certified bounds
    p_lower <= p <= p_upper. method="grid": the partial sums are rounded down
    to `grid` steps; certified bounds of width about
    (k - 2) p log(1 / p) / grid for a small p-value p. method="auto"
    (default): the lists while they are exact; when values must be merged,
    the grid continues from the exact states of the lists. For the same
    time, "lists" has narrower bounds than the grid for few categories
    (k <= 6) and a p-value that is not small, and wider bounds otherwise.
    """
    _one_or_two(p, y)
    if stat not in ("cvm", "ad") or weights not in ("t", "p"):
        raise ValueError("stat must be 'cvm' or 'ad', weights 't' or 'p'")
    _check_method(method)
    if y is None:
        return TestResult._from_core(
            _core.cvm_1sample(_ints(x), _probs(p), stat, weights, int(grid), method))
    if stat != "cvm":
        raise ValueError("y (2 x k table) is for stat='cvm' only")
    return TestResult._from_core(_core.cvm_2sample(_ints(x), _ints(y, "y"), int(grid), method))


def watson_test(x, p, *, cells=1e8, method="auto", variant="choulakian"):
    """Discrete Watson U^2 test for circular categories (months, directions).

    method="lists": each state of the chain keeps the pairs of partial sums
    of its paths; the p-value is exact. The cost is about that of a list of
    the outcomes (k = 6, n = 100: 0.4 s; less for a uniform p), and the lists
    stop (RuntimeError) above cells / 16 pairs in one step. method="grid":
    certified bounds; the width falls as 1 / cells (about 0.015 for k = 12,
    n = 73 with the default, which uses about 3 s and 5 GB of memory; use
    cells=2e7, 1 GB, for a quick, wider result). method="auto" (default):
    the lists, and the grid when they stop.

    variant="choulakian" (default): U^2 of Choulakian, Lockhart and Stephens
    (1994). variant="brown": Brown's (1994) U_d^2 for grouped data
    (equations 4 and 5 of Humphreys and Ruxton 2017); the lists give the
    exact p-value, the grid only an upper bound (U_d^2 <= U^2 + C0, so
    p_lower = 0).
    """
    _check_method(method)
    if variant not in ("choulakian", "brown"):
        raise ValueError("variant must be 'choulakian' or 'brown'")
    return TestResult._from_core(_core.watson_1sample(_ints(x), _probs(p), float(cells), method, variant))
