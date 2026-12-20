"""Tests on contingency tables and ranks.

All are exact conditional or unconditional tests; the null law of a table
given its margins is a product of hypergeometric draws.
"""
from __future__ import annotations

from . import _core
from ._result import TestResult, counts, max_memory_gb as _max_memory_gb, max_seconds as _max_seconds

_TABLE_STATS = ("prob", "chisq", "llr")
_ALT = ("two-sided", "less", "greater")


def _table(table, name="table"):
    """The table as rows of int: a rectangular table of counts (integers >= 0)."""
    try:
        rows = [counts(row, name, kmin=1) for row in table]
    except TypeError:
        raise ValueError(f"{name} must be a table of counts (a list of rows)") from None
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError(f"{name} must be rectangular")
    return rows


def _alt(alternative):
    if alternative not in _ALT:
        raise ValueError("alternative must be 'two-sided', 'less' or 'greater'")
    return alternative


def table_test(table, stat="prob", *, alternative="two-sided", threads=1, max_seconds=60.0):
    """Exact conditional test of independence of an r x c table of counts.

    table: the counts of the cells (integers >= 0), as a list of rows; not
    observations (tabulate them first, for example with
    numpy.unique(..., return_counts=True) or pandas.crosstab).

    The p-value is P(T(X) >= T(x)) over the tables with the same row and
    column totals (multivariate hypergeometric law). stat="prob" orders the
    tables by probability (Fisher-Freeman-Halton, as R's fisher.test);
    stat="chisq" by Pearson's X^2; stat="llr" by the log-likelihood ratio G
    (the G-test). Rows and columns with total 0 are removed; a table with one
    row or one column left has p = 1.

    alternative: "two-sided" (default), or for a 2 x 2 table "less" or
    "greater": the one-sided test of Fisher, P(X_00 <= x_00) or
    P(X_00 >= x_00), as R's fisher.test and scipy.stats.fisher_exact. The
    statistic is then x_00, and stat is not used.

    max_seconds: time limit (default 60 s; math.inf or None: no limit). For
    tables with 3 rows and 3 columns or more (also 2 x k with k >= 4): first
    a Chernoff bound with Young's inequality (at most 0.1 max_seconds), then
    the exact search, then, if it does not end, the Fourier method until
    max_seconds. The result then has certified bounds: exact is False,
    p_lower <= p <= p_upper, pvalue is p_upper, and note gives the reason.
    The exact search also stops at its memory budget (about 2 GB).
    threads > 1 splits the list steps of the exact search.

    Notes
    -----
    2 x 2 and 2 x 3 tables use a closed form of the last two columns (sums
    of hypergeometric tails); larger tables use a network algorithm with
    meet in the middle.
    """
    if stat not in _TABLE_STATS:
        raise ValueError("stat must be 'prob', 'chisq' or 'llr'")
    alternative = _alt(alternative)
    ms = _max_seconds(max_seconds)
    t = _table(table)
    if alternative != "two-sided":
        if len(t) != 2 or len(t[0]) != 2:
            raise ValueError("alternative 'less' and 'greater' are for 2 x 2 tables only")
        return TestResult._from_core(_core.table_2xk(t[0], t[1], stat, ms, alternative), "table_test")
    t = [row for row in t if sum(row) > 0]
    cols = [j for j in range(len(t[0]) if t else 0) if sum(row[j] for row in t) > 0]
    t = [[row[j] for j in cols] for row in t]
    if len(t) < 2 or len(cols) < 2:   # one row or one column left: every table has the same margins
        return TestResult(0.0, 1.0, 1.0, 1.0, True, "trivial")
    if len(t) == 2 or len(t[0]) == 2:
        if len(t) != 2:
            t = [list(col) for col in zip(*t)]
        return TestResult._from_core(_core.table_2xk(t[0], t[1], stat, ms, "two-sided"), "table_test")
    return TestResult._from_core(_core.table_rxc(t, stat, int(threads), ms), "table_test")


def mann_whitney_test(x, y, alternative="two-sided", *, max_seconds=60.0, max_memory_gb=1.0):
    """Exact Mann-Whitney / Wilcoxon rank-sum test with ties, for counts.

    x and y are the counts of the two groups at each level of an ordered
    scale (integers >= 0), not observations: x[j] and y[j] are the numbers
    of answers of the two groups at the j-th level (levels in increasing
    order), the two rows of a 2 x k table. To test observations, tabulate
    them first, or use scipy.stats.mannwhitneyu.

    The p-value is exact given the ties. statistic is U of the row x (as
    scipy.stats.mannwhitneyu); two-sided is twice the smaller one-sided
    p-value, capped at 1.
    max_seconds: time limit (default 60 s; math.inf or None: no limit).
    max_memory_gb: memory budget in GB (default 1; math.inf or None: no
    limit). With 7 levels or more, 1 GB is enough up to about 1800
    observations (2000 with 30 levels). When the time or the memory is not enough, the result has
    certified bounds (exact is False).
    """
    alternative = _alt(alternative)
    ms = _max_seconds(max_seconds)
    mem = _max_memory_gb(max_memory_gb)
    return TestResult._from_core(
        _core.rank_sum_ties(counts(x, "x", kmin=1), counts(y, "y", kmin=1), alternative, ms, mem),
        "mann_whitney_test")


def _table22(table):
    t = _table(table)
    if len(t) != 2 or len(t[0]) != 2:
        raise ValueError("table must be 2 x 2")
    return t


def barnard_test(table, alternative="two-sided", *, pooled=True, n=32, max_seconds=60.0):
    """Barnard's unconditional exact test of a 2 x 2 table of counts.

    The two columns are the two binomial samples (layout of SciPy). Same
    statistic and p-value as scipy.stats.barnard_exact, with O(n1 + n2)
    terms per value of the nuisance parameter instead of O(n1 n2). As in
    SciPy, the maximum over the nuisance parameter is found on a grid of n
    points and refined; it is not certified (see note).
    max_seconds: time limit (default 60 s; math.inf or None: no limit); the
    time limit gives an error.
    """
    alternative = _alt(alternative)
    ms = _max_seconds(max_seconds)
    return TestResult._from_core(_core.barnard(_table22(table), alternative, bool(pooled), int(n), ms))


def boschloo_test(table, alternative="two-sided", *, n=32, max_seconds=60.0):
    """Boschloo's unconditional exact test of a 2 x 2 table of counts.

    The layout and the options are those of barnard_test (and of
    scipy.stats.boschloo_exact).
    """
    alternative = _alt(alternative)
    ms = _max_seconds(max_seconds)
    return TestResult._from_core(_core.boschloo(_table22(table), alternative, int(n), ms))
