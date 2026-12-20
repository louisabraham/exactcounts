# exactcounts

Exact p-values for tests on counts: multinomial tests, contingency tables
(Fisher-Freeman-Halton, X², G, one-sided Fisher), tests on ordered categories
(Kolmogorov-Smirnov, Cramér-von Mises, Anderson-Darling, Watson), Mann-Whitney
with ties, Barnard and Boschloo. The same functions are in the R package
`ExactCounts`. See https://github.com/louisabraham/exactcounts.

```
pip install exactcounts
```

```python
from exactcounts import multinomial_test, table_test
multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue    # counts per category, not observations
table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]]).pvalue
```

Every test has `max_seconds` (default 60 s): the p-value is exact if the
computation ends in time; else the result has certified bounds
`p_lower <= p <= p_upper`, or the call stops with a clear error.

The algorithms, their costs and a benchmark are in the paper *Fast exact
p-values for tests on counts* (Louis Abraham, 2026), in the repository. The
same tests run in the web browser at https://louisabraham.github.io/exactcounts/.
