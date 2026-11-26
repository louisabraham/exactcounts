"""exactcounts: exact p-values for tests on counts.

Every test returns a TestResult (statistic, pvalue, p_lower, p_upper, exact,
method).

Goodness of fit (multinomial):
    gof_test, pvalue, statistic, cdf, critical_value, power,
    high_mass_outcomes, expectation
Tables and ranks:
    table_test (2 x c and r x c), rank_test (Mann-Whitney with ties),
    barnard_test, boschloo_test (2 x 2, unconditional)
Ordered categories:
    ks_test (one or two samples), cvm_test (Cramer-von Mises,
    Anderson-Darling), watson_test, maxz_test, box_probability

See the paper "Computing p-values for count data: fast exact algorithms and
a review of current practice" (paper/ in
https://github.com/louisabraham/fast-multinomial).

>>> from exactcounts import gof_test, table_test
>>> gof_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue           # Pearson X^2
0.3512...
"""
from ._result import TestResult
from .gof import (cdf, critical_value, expectation, gof_test, high_mass_outcomes,
                  power, pvalue, statistic)
from .ordered import box_probability, cvm_test, ks_test, maxz_test, watson_test
from .tables import barnard_test, boschloo_test, rank_test, table_test

__version__ = "0.2.0"
__all__ = ["TestResult", "gof_test", "pvalue", "statistic", "cdf", "critical_value",
           "power", "high_mass_outcomes", "expectation", "table_test", "rank_test",
           "barnard_test", "boschloo_test", "ks_test", "cvm_test", "watson_test",
           "maxz_test", "box_probability"]
