# exactcounts

Exact p-values for tests on counts, in Python and R, and the paper
**"Computing p-values for count data: fast exact algorithms and a review of
current practice"** (`paper/main.pdf`).

| Test | Python | R |
|---|---|---|
| Multinomial goodness of fit (X², G, Cressie-Read, probability; for large n, certified bounds, or exact when the lists of the chain fit, as for X² with a uniform p) | `gof_test`, `pvalue`, `cdf`, `critical_value`, `power` | `gof_test`, `gof_pvalue`, `gof_cdf`, `gof_critical_value`, `gof_power` |
| 2 x k and r x c tables (Fisher-Freeman-Halton, X²; certified bounds after a time limit) | `table_test` | `table_test` |
| Mann-Whitney with ties | `rank_test` | `rank_test` |
| Barnard, Boschloo (2 x 2) | `barnard_test`, `boschloo_test` | `barnard_test`, `boschloo_test` |
| Ordered categories: KS (exact), Cramér-von Mises, Anderson-Darling, Watson (exact, or certified bounds for large cases) | `ks_test`, `cvm_test`, `watson_test` | `ks_test`, `cvm_test`, `watson_test` |
| Largest standardized count, box probability | `maxz_test`, `box_probability` | `maxz_test`, `box_probability` |
| Any bounded function, to within eps | `expectation`, `high_mass_outcomes` | `gof_expectation`, `gof_high_mass` |

Every test returns the statistic and the p-value; the tests with certified
bounds also return `p_lower` and `p_upper` (R: `p.bounds`). In the benchmark,
the package solves larger n than the exact tool in use today (ExactMultinom,
`fisher.test`, `wilcox.test`, KSgeneral) for every shape, in 1 s and in 10 s.

```python
from exactcounts import gof_test, table_test, ks_test
gof_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue           # 0.3512...
table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]]).pvalue   # Fisher-Freeman-Halton, 0.1174...
ks_test([12, 20, 25, 18, 5], [0.2] * 5).pvalue         # exact discrete KS, 0.0329...
```

```r
library(ExactCounts)
table_test(matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3))
ks_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
```

## How it works

Under the null hypothesis, the counts of all these tests are independent
cells conditioned on their total (Poisson cells: multinomial; binomial
cells: multivariate hypergeometric). Merging cells keeps this structure, and
gives three ways to sum over the outcomes: **rows** (one binomial or
hypergeometric term per line of outcomes, O(n^((k-2)/2)); also 2 x 2 and
2 x 3 tables), **two groups** (meet in the middle, O(n^(ceil(k/2)/2) log n))
and a **chain** over the cumulative counts (KS, boxes; Cramér-von Mises,
Watson and goodness of fit for large n, where the state also holds the
partial statistic: its values are kept in a list while a state has few of
them, which gives the exact p-value, and are rounded to bins otherwise,
which gives certified bounds; `method="chain"`, or `max_seconds` with
`method="auto"`, for goodness of fit).
r x c tables and rank tests with ties use the chain from both ends, joined in
the middle (rank tests: about n^3, against n^4 for `wilcox.test`).

## Contents

| Folder | Content |
|---|---|
| `core/exactcounts/` | the C++17 library, header-only, one header per family of tests; `core/tests/` |
| `python/` | Python package `exactcounts` (nanobind) and its tests |
| `R/ExactCounts/` | R package `ExactCounts` (`.Call`) and its tests |
| `experiments/bench/` | one benchmark protocol for all tests: correctness against enumeration, time against n, largest n in 1 s and in 10 s |
| `data/published_tests/` | 2 637 published tests from 678 papers (2 109 with their counts), recomputed (CC BY 4.0): a random sample of open-access papers, field audits and targeted searches, with the protocol and the script |
| `paper/` | the paper; `paper/scripts/make_all.py` writes every figure, table and number |
| `tools/` | `sync_core.sh` copies `core/exactcounts/` into both packages |

## Reproduce the paper

```
pip install -e python matplotlib scipy
python3 paper/scripts/make_all.py                  # from the stored results, about 15 s
cd paper && latexmk -pdf main.tex
```

To run the experiments again: `python3 experiments/bench/correctness.py`
(30 s), `python3 experiments/bench/frontier.py --jobs 6 --budget 1` and `--budget 10`
(about 15 min at 1 s, more at 10 s; they need R with ExactMultinom and KSgeneral), and
`python3 data/published_tests/recompute.py --jobs 6` (about 45 min).

## License

Code: MIT. Dataset (`data/published_tests/`): CC BY 4.0.
