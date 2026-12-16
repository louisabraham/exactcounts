"""exactcounts: exact p-values for tests on counts.

Every test returns a TestResult (statistic, pvalue, p_lower, p_upper, exact,
method).

One function per test, with the same name in R (package ExactCounts):
    multinomial_test     counts against known probabilities
                         (Pearson X^2, G, Cressie-Read, probability)
    table_test           2 x k and r x c contingency tables
    ks_test              Kolmogorov-Smirnov, ordered categories
                         (multinomial counts or 2 x k table)
    cvm_test             Cramer-von Mises and Anderson-Darling, ordered categories
    watson_test          Watson, categories on a circle
    mann_whitney_test    Mann-Whitney with ties
    barnard_test, boschloo_test    unconditional tests of a 2 x 2 table
Functions of the multinomial law:
    multinomial_pvalue, multinomial_statistic, multinomial_cdf,
    multinomial_critical_value, multinomial_power, multinomial_outcomes,
    multinomial_expectation

See the paper "Computing p-values for count data: fast exact algorithms and
a review of current practice" (paper/ in
https://github.com/louisabraham/fast-multinomial).

>>> from exactcounts import multinomial_test, table_test
>>> multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue           # Pearson X^2
0.3512...
"""
from ._result import TestResult
from .multinomial import (multinomial_cdf, multinomial_critical_value,
                          multinomial_expectation, multinomial_outcomes,
                          multinomial_power, multinomial_pvalue,
                          multinomial_statistic, multinomial_test)
from .ordered import cvm_test, ks_test, watson_test
from .tables import barnard_test, boschloo_test, mann_whitney_test, table_test

__version__ = "0.2.0"
__all__ = ["TestResult", "multinomial_test", "table_test", "ks_test", "cvm_test", "watson_test",
           "mann_whitney_test", "barnard_test", "boschloo_test", "multinomial_pvalue",
           "multinomial_statistic", "multinomial_cdf", "multinomial_critical_value",
           "multinomial_power", "multinomial_outcomes", "multinomial_expectation"]
