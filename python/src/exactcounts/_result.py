"""The result of every test of exactcounts."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class TestResult:
    """Result of an exact test.

    pvalue: the p-value. For an exact method p_lower == p_upper == pvalue.
    When a method gives certified bounds (CvM, Anderson-Darling and Watson
    for large cases, dynamic programming for the multinomial tests, tables with a
    time limit), p_lower <= true p-value <= p_upper and pvalue == p_upper,
    which is a valid (conservative) p-value; exact is then False.
    """

    statistic: float
    pvalue: float
    p_lower: float
    p_upper: float
    exact: bool
    method: str

    @classmethod
    def _from_core(cls, d):
        return cls(d["statistic"], d["pvalue"], d["p_lower"], d["p_upper"],
                   bool(d["exact"]), d["method"])
