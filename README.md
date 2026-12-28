# exactcounts

Fast exact p-values for tests on counts: a C++ library with bindings for
Python and R, and a web page (`web/`) that runs the same tests in the browser,
with no installation.

Software for tests on counts usually gives an approximate p-value, from a limit
law or from Monte Carlo samples. The approximation can be poor when expected
counts or p-values are small. `exactcounts` computes exact p-values, with
algorithms that have a proved cost. When the computation is too long, it gives
certified bounds: an interval that contains the p-value with certainty.

The paper **"Fast exact p-values for tests on counts"**
([arXiv:2612.32871](https://arxiv.org/abs/2612.32871); source in `paper/`)
gives the algorithms, their costs and the benchmark. This README follows its
order.

## Install

Python (wheels for Linux, macOS and Windows, Python 3.10 and later):

```
pip install exactcounts
```

R: the package is not yet on CRAN. Install it from GitHub (a C++17 compiler
is needed):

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

## The tests

One function per test, with the same name in Python and in R. The tests are in
the order of the methods paper. Costs: for one p-value, n observations (N for
a table) and a fixed p-value; Table 2 of the methods paper gives the
conditions and the costs of the existing methods.

| Test | Function | Our cost | Result |
|---|---|---|---|
| Multinomial tests: counts against known probabilities (X², G, Cressie-Read, probability), k categories | `multinomial_test` | O(n^((k-2)/2)) (last-level bypass); O(n^(⌈k/2⌉/2) log n) (meet in the middle) | exact; numerically exact for many categories (dynamic programming) |
| 2 x k and r x c contingency tables (Fisher-Freeman-Halton, X², G; one-sided Fisher for 2 x 2) | `table_test` | O(N^(1/2)) for 2 x 3; O(N^(3/2)) for 3 x 3; O(N^((r-1)⌈c/2⌉/2) log N) for X² on r x c, r ≤ c, c ≥ 4 | exact |
| Ordered categories: Kolmogorov-Smirnov (multinomial counts or 2 x k table) | `ks_test` | O(kn); O(kN log k) for a 2 x k table | exact |
| Ordered categories: Cramér-von Mises, Anderson-Darling | `cvm_test` | | numerically exact, or certified bounds |
| Categories on a circle: Watson | `watson_test` | | numerically exact, or certified bounds |
| Mann-Whitney with ties | `mann_whitney_test` | O(N^3 log N) | numerically exact |
| Barnard, Boschloo (2 x 2) | `barnard_test`, `boschloo_test` | O(n) for one value of the unknown parameter | exact for each value; the maximum is a search |

| For the multinomial law | Function |
|---|---|
| statistic | `multinomial_statistic` |
| distribution function; critical value; power | `multinomial_cdf`, `multinomial_critical_value`, `multinomial_power` |
| most probable outcomes; expectation of any bounded function, to within eps | `multinomial_outcomes`, `multinomial_expectation` |

`multinomial_pvalue` is deprecated: use `multinomial_test(...).pvalue`.

## Exact results, numerically exact results and certified bounds

Each result has one of three kinds (methods paper, Section 2.6):

- **exact**: exact in exact arithmetic; an outcome is left out only because of
  its statistic;
- **numerically exact**: exact up to an error of the size of the rounding
  errors of floating-point arithmetic; the algorithm leaves out outcomes of
  very small probability, and the error that they cause is certified;
- **certified bounds**: an interval `p_lower <= p <= p_upper` that contains
  the p-value with certainty.

Each test returns the statistic, the p-value, and the bounds
`p_lower <= p <= p_upper` (R: `p.bounds`), with `exact`, `method` (the
algorithm, with the names of the paper: `"bypass"`, `"mitm"`, `"dp"`,
`"fourier"`, `"chernoff"`) and `note` (why the p-value is not exact).

**Time limit.** Every test has `max_seconds` (default 60 s; `math.inf` or
`None` in Python, `Inf` in R: no limit). The p-value is exact if the
computation ends in time. Else the result has certified bounds (`exact` is
false, and `pvalue` is the upper bound, a valid but conservative p-value),
or, for a test with no bounds (KS, Barnard, Boschloo), the call stops with an
error that names the option to change. A wide interval gives a warning.
Ctrl-C stops a computation. `mann_whitney_test` also has `max_memory_gb`
(default 1 GB), with the same rule.

## How it works

**One framework** (Section 2). The null law of every test, except Barnard's
and Boschloo's, is a multinomial law or the law of a table with fixed totals
(2 x k or r x c). In both, two groups of categories are independent given
their totals.

**Three techniques** (Section 3):

- **last-level bypass** (`method="bypass"`): the last two counts have a closed
  form, so the innermost loop is one term. Multinomial tests with few
  categories, 2 x 3 and 3 x 3 tables, and the unconditional tests of a 2 x 2
  table;
- **meet in the middle** (`method="mitm"`): the outcomes of two groups of
  categories are listed apart and joined. Multinomial tests with more
  categories, the other tables, and the Mann-Whitney test with few levels.
  For general separable statistics and an even k, its exponent is optimal
  under the k-SUM hypothesis;
- **dynamic programming** (`method="dp"`): one probability per cumulative
  count. Multinomial tests with many categories, the tests on ordered
  categories, and the Mann-Whitney test with many levels.

**Other results** (Section 4): small p-values with their full relative
precision; certified bounds for the tests that are too large (binning,
Chernoff and Young bounds, a Fourier method), the first ones for tables larger
than 2 x 2 and for ordered categories; faster unconditional tests of a 2 x 2
table.

## Benchmark

In the benchmark of the methods paper (Section 5), our implementation is
faster than the existing exact tools (ExactMultinom, `fisher.test`,
`ks.test`, KSgeneral, `wilcox.test`, coin, SciPy's `barnard_exact`) for every
test and shape, and it solves larger n in 10 s. Its results agree
with full enumeration in exact rational arithmetic on small cases.

## Contents

| Folder | Content |
|---|---|
| `core/exactcounts/` | the C++17 library, header-only, one header per family of tests; `core/tests/`: its tests |
| `python/` | the Python package `exactcounts` (nanobind) and its tests |
| `R/ExactCounts/` | the R package `ExactCounts` (`.Call`) and its tests |
| `web/` | the same tests in the browser: the core in WebAssembly, and a page to enter data and get the exact p-value of each test (`web/README.md`) |
| `tools/` | `sync_core.sh` copies `core/exactcounts/` and the shared reference cases into both packages; `make_reference_cases.py` writes these cases |
| `benchmarks/` | the measurements of the methods paper: the protocol of Section 5 (correctness against enumeration, time against n, largest n in 10 s), and one folder per subject (`benchmarks/README.md`) |
| `paper/` | the methods paper; `paper/scripts/` has one script per folder of `benchmarks/`, and `make_all.py` writes every figure, table and number |
| `data/published_tests/` | a dataset of published tests on counts, recomputed with exact p-values (CC BY 4.0) |

## Reproduce the paper

```
pip install -e python matplotlib scipy
python3 paper/scripts/make_all.py                  # from the stored results, about 1 min
cd paper && latexmk -pdf methods.tex
```

To run the benchmarks again: `python3 benchmarks/correctness.py`
(30 s), `python3 benchmarks/frontier.py --jobs 6 --budget 1` and `--budget 10`
(about 15 min at 1 s, more at 10 s; they need R with ExactMultinom and
KSgeneral), then the `run.py` of each folder
of `benchmarks/` (its README gives the time).

## Citing

If you use `exactcounts` or `ExactCounts`, please cite the paper:

> Louis Abraham (2026). Fast exact p-values for tests on counts.
> arXiv:2612.32871. https://doi.org/10.48550/arXiv.2612.32871

```bibtex
@misc{abraham2026fast,
  title         = {Fast exact p-values for tests on counts},
  author        = {Abraham, Louis},
  year          = {2026},
  eprint        = {2612.32871},
  archivePrefix = {arXiv},
  primaryClass  = {stat.CO},
  doi           = {10.48550/arXiv.2612.32871},
  url           = {https://arxiv.org/abs/2612.32871}
}
```

In R, `citation("ExactCounts")` gives the same reference.

## License

Code: MIT. Dataset (`data/published_tests/`): CC BY 4.0.
