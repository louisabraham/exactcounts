# fast-multinomial

**Faster exact multinomial tests.** Exact p-values, distribution function,
critical values and power of goodness-of-fit tests for the multinomial
distribution, for Pearson's X², the log-likelihood ratio G, the Cressie-Read
power divergence and the probability of the outcome.

The p-value of a multinomial test is a sum over the outcomes at least as
extreme as the observation. Each line of the lattice of outcomes meets the
other outcomes in an interval, and the probabilities along a line are
binomial, so the sum needs one binomial probability per line: order
n^((k-2)/2) operations at a fixed level for n trials and k categories,
against n^((k-1)/2) for methods that add the outcomes one at a time. The
result is exact (no chi-square approximation), to the precision of double
arithmetic.

## Python: `multinomial`

```
pip install multinomial
```

```python
from multinomial import pvalue, critical_value, power

pvalue([3, 9, 8], [0.2, 0.3, 0.5])                 # Pearson X^2
# 0.3512014050379375
pvalue([3, 9, 8], [0.2, 0.3, 0.5], stat="prob")    # exact multinomial test
# 0.38211209999593765
critical_value(0.05, [0.2, 0.3, 0.5], 20)          # level-5% test, n = 20
# 5.6000000...
power([0.3, 0.3, 0.4], [0.2, 0.3, 0.5], 50)        # power at q, n = 50
# 0.3888711109907813
```

`stat` is `"chisq"`, `"llr"`, `"cressie_read"` (with `lam`) or `"prob"`.
`cdf(t, p, n)` gives P(T < t), and `statistic(x, p)` the value of the statistic.

For other quantities (statistics that are not separable, risks of
estimators, coverage, ranks), `expectation(f, p, n, eps)` gives E f(X) to
within `eps` for any f with values in [0, 1], from the most probable outcomes
(`high_mass_outcomes`):

```python
from multinomial import expectation
# probability that category 0 has the largest count
expectation(lambda x: x[0] > max(x[1:]), [0.4, 0.35, 0.25], 50, eps=1e-10)
# (0.6002677105558422, 0.6002677106127757)
```

## R: `FastMultinomial`

```r
install.packages("FastMultinomial")
library(FastMultinomial)
multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
#   Exact multinomial test, Pearson's chi-square statistic
#   X-squared = 2.15, p-value = 0.3512
multinomial_power(c(0.3, 0.3, 0.4), c(0.2, 0.3, 0.5), 50)
#   0.3888711
```

The functions are `multinomial_pvalue`, `multinomial_test`,
`multinomial_statistic`, `multinomial_cdf`, `multinomial_critical_value`,
`multinomial_power`, `multinomial_high_mass` and `multinomial_expectation`.

## Contents

| Folder | Content |
|---|---|
| `core/` | `fastmultinomial.hpp`: the method, header-only C++17 |
| `python/` | Python package `multinomial` (nanobind) and its tests |
| `R/FastMultinomial/` | R package `FastMultinomial` (`.Call`, no dependencies) and its tests |
| `paper/` | "Faster exact multinomial tests": method, proofs, benchmarks |
| `experiments/` | Benchmarks against ExactMultinom and the branch and bound of Bejerano et al. |
| `tools/` | `sync_core.sh` copies `core/` into both packages |

Both packages contain a copy of `core/fastmultinomial.hpp`, so that each
builds from its own source archive. After a change to `core/`, run
`tools/sync_core.sh`; `tools/sync_core.sh --check` fails if a copy differs.

## License

MIT
