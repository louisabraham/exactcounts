"""Tests on contingency tables and ranks.

All are exact conditional or unconditional tests; the null law of a table
given its margins is a product of hypergeometric draws.
"""
from __future__ import annotations

from . import _core
from ._result import TestResult

_TABLE_STATS = ("prob", "chisq")
_ALT = ("two-sided", "less", "greater")


def _int_table(table):
    t = [[int(v) for v in row] for row in table]
    if len(t) < 2 or any(len(row) != len(t[0]) for row in t) or len(t[0]) < 2:
        raise ValueError("table must be a rectangular table with at least 2 rows and 2 columns")
    if any(v < 0 for row in t for v in row):
        raise ValueError("counts must be non-negative")
    return t


def table_test(table, stat="prob", *, threads=1, max_seconds=0.0):
    """Exact conditional test of independence for an r x c table.

    The p-value is P(T(X) >= T(x)) over the tables with the same row and
    column totals (multivariate hypergeometric law). stat="prob" orders the
    tables by probability (Fisher-Freeman-Halton, as R's fisher.test);
    stat="chisq" by Pearson's X^2. 2 x 2 and 2 x 3 tables use a closed form
    of the last two columns (sums of hypergeometric tails); larger tables use
    a network algorithm (threads > 1 splits the list steps).
    max_seconds > 0: the call stops after this time. For tables with 3 rows
    and 3 columns or more (also 2 x k with k >= 4): first Chernoff bounds of
    the conditional law (a few percent of the time), then the exact search
    until 0.45 max_seconds; when it does not finish, certified bounds from
    the conditional law of the statistic (Fourier method and Chernoff bounds
    on the lattice of partial sums) until 0.9 max_seconds, then a bound
    search. The result is then a certified bound: exact is False,
    p_lower <= p <= p_upper (the intersection of all the bounds), and pvalue
    is p_upper. When a certified upper bound below 1e-10 is known before the
    search, the search stops after 1 s.
    """
    if stat not in _TABLE_STATS:
        raise ValueError("stat must be 'prob' or 'chisq'")
    t = [[int(v) for v in row] for row in table]
    if any(v < 0 for row in t for v in row) or any(len(row) != len(t[0]) for row in t):
        raise ValueError("table must be rectangular, with non-negative counts")
    t = [row for row in t if sum(row) > 0]
    cols = [j for j in range(len(t[0]) if t else 0) if sum(row[j] for row in t) > 0]
    t = [[row[j] for j in cols] for row in t]
    if len(t) < 2 or len(cols) < 2:   # one row or one column left: every table has the same margins
        return TestResult(0.0, 1.0, 1.0, 1.0, True, "trivial")
    if len(t) == 2 or len(t[0]) == 2:
        if len(t) != 2:
            t = [list(col) for col in zip(*t)]
        return TestResult._from_core(_core.table_2xk(t[0], t[1], stat, float(max_seconds)))
    return TestResult._from_core(_core.table_rxc(t, stat, int(threads), float(max_seconds)))


def mann_whitney_test(x, y, alternative="two-sided"):
    """Exact Mann-Whitney / Wilcoxon rank-sum test with ties.

    x and y are the two rows of a 2 x k table: x[j] and y[j] are the counts at
    the j-th distinct value (values in increasing order), for example the
    answers of two groups on a 5-level scale. The p-value is exact given the
    ties. statistic is U of the row x (as scipy.stats.mannwhitneyu); two-sided is twice the
    smaller one-sided p-value, capped at 1.
    """
    if alternative not in _ALT:
        raise ValueError("alternative must be 'two-sided', 'less' or 'greater'")
    x = [int(v) for v in x]
    y = [int(v) for v in y]
    return TestResult._from_core(_core.rank_sum_ties(x, y, alternative))


def barnard_test(table, alternative="two-sided", *, pooled=True, n=32):
    """Barnard's unconditional exact test of a 2 x 2 table (layout of SciPy).

    Same statistic and p-value as scipy.stats.barnard_exact, with O(n1 + n2)
    terms per value of the nuisance parameter instead of O(n1 n2).
    """
    if alternative not in _ALT:
        raise ValueError("alternative must be 'two-sided', 'less' or 'greater'")
    return TestResult._from_core(_core.barnard(_int_table(table), alternative, bool(pooled), int(n)))


def boschloo_test(table, alternative="two-sided", *, n=32):
    """Boschloo's unconditional exact test of a 2 x 2 table (layout of SciPy)."""
    if alternative not in _ALT:
        raise ValueError("alternative must be 'two-sided', 'less' or 'greater'")
    return TestResult._from_core(_core.boschloo(_int_table(table), alternative, int(n)))
