# exactcounts

Exact p-values for tests on counts, in Python and R, and two papers:
**"Fast exact p-values for tests on counts"** (`paper/methods.pdf`), and
**"Approximate p-values hurt published results; exact ones are fast enough"**
(`paper/review.pdf`).

Each test has one function, with the same name in Python and in R. A web page
(`web/`) runs the same tests in the browser, with no installation.

## Install

The packages are not yet on PyPI or CRAN. Install them from GitHub (a C++17
compiler is needed):

```
pip install "git+https://github.com/louisabraham/exactcounts#subdirectory=python"
```

```r
remotes::install_github("louisabraham/exactcounts", subdir = "R/ExactCounts")
```

## Quick start

Every test takes **counts**, not observations: `x[i]` is the number of
observations in category `i`. Tabulate the observations first
(`numpy.bincount`, `numpy.unique(..., return_counts=True)`, R `table()`).

```python
from exactcounts import multinomial_test, table_test, ks_test
multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue    # Pearson X², 0.3512...
table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]]).pvalue    # Fisher-Freeman-Halton, 0.1174...
table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]], "llr")    # the G-test
table_test([[7, 2], [3, 9]], alternative="greater")     # one-sided test of Fisher
ks_test([12, 20, 25, 18, 5], [0.2] * 5).pvalue          # exact discrete KS, 0.0329...
ks_test([5, 10, 12, 8, 3], y=[2, 6, 10, 12, 9])         # KS of a 2 x k table
```

```r
library(ExactCounts)
multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
table_test(matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3))
ks_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
```

Each test returns the statistic, the p-value, and the certified bounds
`p_lower <= p <= p_upper` (R: `p.bounds`), with `exact`, `method` (the
algorithm, with the names of the paper: `"bypass"`, `"mitm"`, `"dp"`,
`"fourier"`, `"chernoff"`) and `note` (why the p-value is not exact).

**Time limit.** Every test has `max_seconds` (default 60 s; `math.inf` or
`None` in Python, `Inf` in R: no limit). The p-value is exact if the
computation ends in time. Else the result has certified bounds (`exact` is
false, and `pvalue` is the upper bound, a valid but conservative p-value),
or, for a test with no bounds (KS, Barnard, Boschloo), the call stops with an
error that names the option to change. A wide interval gives a warning.
Ctrl-C stops a computation.

| Test | Function |
|---|---|
| Multinomial tests: counts against known probabilities (X², G, Cressie-Read, probability) | `multinomial_test` |
| 2 x k and r x c contingency tables (Fisher-Freeman-Halton, X², G; one-sided Fisher for 2 x 2) | `table_test` |
| Ordered categories: Kolmogorov-Smirnov (multinomial counts or 2 x k table) | `ks_test` |
| Ordered categories: Cramér-von Mises, Anderson-Darling | `cvm_test` |
| Categories on a circle: Watson | `watson_test` |
| Mann-Whitney with ties | `mann_whitney_test` |
| Barnard, Boschloo (2 x 2) | `barnard_test`, `boschloo_test` |

| For the multinomial law | Function |
|---|---|
| statistic | `multinomial_statistic` |
| distribution function; critical value; power | `multinomial_cdf`, `multinomial_critical_value`, `multinomial_power` |
| most probable outcomes; expectation of any bounded function, to within eps | `multinomial_outcomes`, `multinomial_expectation` |

`multinomial_pvalue` is deprecated: use `multinomial_test(...).pvalue`.

In the benchmark, the package solves larger n than the exact tool in use
today (ExactMultinom, `fisher.test`, `wilcox.test`, coin, KSgeneral) for every
shape, in 1 s and in 10 s.

## How it works

The null law of every test, except Barnard's and Boschloo's, is a multinomial
law or the law of a table with fixed totals (2 x k or r x c). In both, two
groups of categories are independent given their totals. This gives three techniques:

- **last-level bypass** (`method="bypass"`): the last two counts have a closed
  form, so the innermost loop is one term; O(n^((k-2)/2)) for a multinomial
  test. Also for 2 x 3 tables (O(N^(1/2))) and 3 x 3 tables (O(N^(3/2)));
- **meet in the middle** (`method="mitm"`): the outcomes of two groups are
  listed apart and joined; O(n^(ceil(k/2)/2) log n). Also for the larger
  tables, and for Mann-Whitney with few levels;
- **dynamic programming** (`method="dp"`): one probability per cumulative
  count. Exact for KS; for Cramér-von Mises, Watson and multinomial tests
  with many categories, exact when the partial sums take few values, and
  certified bounds otherwise. For Mann-Whitney with many levels: about n^3,
  against n^4 for `wilcox.test` and coin.

## Contents

| Folder | Content |
|---|---|
| `core/exactcounts/` | the C++17 library, header-only, one header per family of tests; `core/tests/` |
| `python/` | Python package `exactcounts` (nanobind) and its tests |
| `R/ExactCounts/` | R package `ExactCounts` (`.Call`) and its tests |
| `web/` | the same tests in the browser: the core in WebAssembly, and a page to enter data and get every exact p-value next to its approximation (`web/README.md`) |
| `experiments/bench/` | one benchmark protocol for all tests: correctness against enumeration, time against n, largest n in 1 s and in 10 s |
| `data/published_tests/` | 10 121 published tests from 1 015 papers (9 396 with their counts), recomputed (CC BY 4.0): a random sample of open-access papers, field audits and targeted searches, with the protocol and the script |
| `paper/` | the paper; `paper/scripts/make_all.py` writes every figure, table and number |
| `tools/` | `sync_core.sh` copies `core/exactcounts/` and the shared reference cases into both packages; `make_reference_cases.py` writes these cases |

## Reproduce the paper

```
pip install -e python matplotlib scipy
python3 paper/scripts/make_all.py                  # from the stored results, about 15 s
cd paper && latexmk -pdf methods.tex && latexmk -pdf review.tex
```

To run the experiments again: `python3 experiments/bench/correctness.py`
(30 s), `python3 experiments/bench/frontier.py --jobs 6 --budget 1` and `--budget 10`
(about 15 min at 1 s, more at 10 s; they need R with ExactMultinom and KSgeneral), and
`python3 data/published_tests/recompute.py --jobs 6` (about 45 min).

## License

Code: MIT. Dataset (`data/published_tests/`): CC BY 4.0.
