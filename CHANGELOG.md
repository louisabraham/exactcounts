# Changelog

## Unreleased

- r x c tables, meet in the middle: the lists are sorted with a radix sort
  on the integer key of the hash table (T on the grid of the merge
  tolerance) in place of `std::sort`. The lists and the p-values do not
  change. Measured on the cases of the benchmark protocol (12 shapes, at the
  n reached in 1 s and in 10 s): 1.3 times faster in geometric mean, up to
  2.2 times (3 x 5 and 3 x 6 tables); 1.01 to 1.09 times for 4 x 4, 5 x 6
  and 6 x 6; no change for 3 x 3 (closed form, no lists).

## 0.3.0 (2026-12-20)

- Mann-Whitney test, dynamic programming: the threshold of the improbable
  states is 1e-25 / D, with D the number of states and steps that can be
  dropped, so one pass gives an error of at most 1e-25 for each tail. The cost
  is O(N^3 log N) (it was O(N^3) only for a fixed threshold, and a second pass
  ran when the error was too large). Measured: 2 % to 11 % more work for N =
  512 to 2048.
- Multinomial tests with a time limit: the prediction of the time of the exact
  method is capped by the number of all the outcomes. With a tiny p_i and a
  large count (X^2 near 1e14), the prediction was far too large, and "auto"
  returned loose bounds (for example [0, 2e-16] for p = 2e-311, k = 8, n = 24)
  in place of the exact p-value, which takes 2 ms.
- Mann-Whitney test: the option `max_memory_gb` (Python and R; default 1 GB,
  infinite: no limit) replaces the fixed memory limit of about 3 GB. The
  dynamic programming now keeps its memory within the budget: its buffers
  grow by doubling up to 64 MB and then take their half of the budget at once
  (before, freed buffers could make the peak 2.4 times the limit). With 1 GB,
  7 to 10 levels fit up to about 1 800 observations.

Changes after a review of the library.

- Tables with a time limit: the exact search runs first for at most 1 s (or
  a tenth of the limit). Only a search that does not end in this time
  computes Young's bound and the plan of the Fourier method, and starts
  again. With the new default limit of 60 s, every call computed Young's
  bound first, and small tables were up to 24 times slower (2 x 6 table,
  N = 2048: 1.1 ms before, 27 ms with the bound, 1.1 ms now).

- Time limit for every test: each test has `max_seconds`, with the default
  60 s and one meaning: the p-value is exact if the computation ends in time;
  otherwise the result has certified bounds (`exact` is false, `pvalue` is
  `p_upper`), or, for a test with no bounds, the call stops with an error
  that names the option to change. No limit: `math.inf` or `None` (Python),
  `Inf` (R). The old value 0 for no limit still works, with a deprecation
  warning. The fallbacks: multinomial tests, dynamic programming ("dp");
  r x c tables, the Fourier method and Young's bound; Mann-Whitney, the
  states of the dynamic programming that are decided; Cramér-von Mises,
  Anderson-Darling and Watson, binning after the exact lists (half of the
  time each). KS, Barnard and Boschloo give an error.
- Memory budgets: meet in the middle lists at most 2^24 points of one group
  (about 0.8 GB); the exact search of r x c tables keeps at most 3e7
  transitions, 0.5 GB of nodes and 3e7 list entries (about 2 GB); the dynamic
  programming of Mann-Whitney keeps at most 2e8 states per step (about 3 GB);
  `method = "dp"` of multinomial tests counts all its large arrays (about
  1.5 GB; n <= 3.7e7; it used 74 GB at n = 1e8); the transition rows of a step
  of the chain are at most 400 MB. A budget gives the same fallback as the
  time limit.
- `watson_test`: the default grid is `cells = 1e7` (about 0.6 GB; it was 1e8,
  5.5 GB). The exact lists keep the budget of the old default.
- Ctrl-C (Esc in R) stops every computation within about 0.1 s: the core
  checks for an interrupt (`PyErr_CheckSignals`, `R_CheckUserInterrupt`)
  through a callback. Every Python call releases the GIL.
- One rule for the counts in both languages: each count must be an integer
  >= 0 and <= 2^31 - 1 (3.0 is accepted; 2.7, NaN, NA, Inf, -1 are not). The
  message says that x holds counts per category, and to tabulate
  observations first. Python truncated and R rounded non-integer counts, and
  R computed the statistic on other numbers than the p-value.
- `p` must sum to 1 (within 1e-6). For `ks_test`, `cvm_test` and
  `watson_test` another sum is an error: `ks_test(x, y)` with `y` by position
  tested against the probabilities `y / sum(y)`. For the multinomial
  functions, another sum gives a deprecation warning and is normalized, as
  before.
- A category with `p = 0`: with the count 0 it is removed; with a positive
  count the p-value is 0. It was an error.
- `multinomial_test` has the diagnostics of `multinomial_pvalue` as fields of
  its result (`note`, `work`, `grid`, `below_theta`), and R
  `multinomial_test` has `rtol`. `multinomial_pvalue` is deprecated: it still
  works, with a deprecation warning.
- The result names the method as the paper does, for every test: `"bypass"`,
  `"mitm"`, `"dp"`, `"fourier"`, `"chernoff"`, `"trivial"`. The reason for a
  stop and other details are in a new field `note`. In R, the result has
  class `c("ectest", "htest")`, with `p.bounds` (always), `exact`,
  `algorithm` and `note`; `print` shows the bounds when the p-value is not
  exact, and the method text says "Exact" only when it is exact.
- `cvm_test` and `watson_test`: `method = "binning"` (binning from the start)
  replaces `"grid"`, which still works with a deprecation warning; `"dp"` is
  the same as `"auto"`.
- A warning (`WideIntervalWarning`; R: class `wideIntervalWarning`) when the
  p-value is not exact and its interval is wider than 10% of `p_upper`, with
  the bounds and the reason.
- New: `table_test(..., alternative = "less" | "greater")`, the one-sided
  test of Fisher for 2 x 2 tables (as `fisher.test` and
  `scipy.stats.fisher_exact`).
- New: `table_test(..., stat = "llr")`, the G-test, for all tables. G is a sum
  of x log x over the cells (given the totals), so it uses the same
  algorithms as X² and the probability statistic. The C++ tests check it
  against full enumeration.
- Certified bounds: the bound of the rounding of the probabilities is
  computed (the error of the transition rows and gam(m) = m u / (1 - m u) for
  the sums of m terms >= 0, Higham 2002), and the long sums are compensated.
  It replaces the fixed relative margin 1e-10 of binning, and the bounds of
  the grids of Cramér-von Mises, Anderson-Darling and Watson, which had no
  margin.
- `method = "dp"` for very small p-values: when the mass cut by a run is
  above `tol * p_lower`, the refinement stops (larger grids cannot reach the
  tolerance), and `note` is `"cut"`. The docs point to `theta` and to the
  exact methods.
- Multinomial tests with k = 3: the first call with a given n no longer fills
  tables of log factorials of size n + 1. The values of log v! and of
  Loader's h(v) are computed when they are needed, in the windows of the
  counts, so the cost is O(sqrt n) as Theorem 1 of the paper states. Measured
  (Apple M4 Max, n = 2^23, k = 3, X²): a cold call takes 0.8 ms (it took 86
  ms); a warm call 0.71 ms (0.65 ms).
- Input errors are `ValueError` in Python (`std::invalid_argument` in C++),
  with the public names of the functions in the messages (`ks_test`, not
  `ks_1sample`); a time limit or a memory budget is a `RuntimeError`.
- Barnard and Boschloo: the totals are summed in 64 bits (an overflow gave
  "ValueError: vector"), the total count must be at most 1e8, and `note`
  says that the maximum over the nuisance parameter is not certified.
- The hooks for the tests and the benchmarks are no longer in the public
  bindings: Python has a private module `exactcounts._testing`
  (`set_tail_method`, `maxz_counts`, `box_multinomial`,
  `box_hypergeometric`); R compiles them only with `-DEXACTCOUNTS_TESTING`.
  In C++, `ks_1sample`, `ks_2sample`, `cvm_1sample`, `cvm_2sample`,
  `watson_1sample` and `maxz_1sample` are now `ks_counts`, `ks_table`,
  `cvm_counts`, `cvm_table`, `watson_counts` and `maxz_counts`, and the
  multinomial methods are `"bypass"` and `"dp"` (the old names `"rows"` and
  `"chain"` still work).
- `stirlerr` and `bd0` are in one header, `lpmf.hpp`, for all the tests (there
  were 4 copies). Time limits and interrupts are in `control.hpp`.
- R `table_test` of a table with one row or one column left gives p = 1, as
  Python does. R `DESCRIPTION`: `Depends: R (>= 4.0.0)` (for `deparse1`), the
  thread flags in `Makevars`, and no sentence on the branch and bound that
  was removed. New: `NEWS.md` and `inst/CITATION` (R), `CITATION.cff`.
- Python: `TestResult.__test__ = False` (no pytest warning in user test
  files); the sdist excludes `.DS_Store` files.
- Shared reference cases (`core/tests/reference_cases.json`, written by
  `tools/make_reference_cases.py`): both test suites check that Python and R
  give the same results.
- CI: the C++ tests include `test_ranks` and `test_rxc`; a job with
  AddressSanitizer and UndefinedBehaviorSanitizer; a test of the Python sdist;
  wheels built with cibuildwheel (no upload).
- Docs: an install and quick-start section in the README; `CONTRIBUTING.md`
  is about exactcounts; the docstrings and help pages start with what each
  test does and say that x holds counts, not observations; the stale text
  (the title and URL of the paper, `prototypes/`, "one-sample") is fixed.

## 0.2.0 (unreleased)

- Binning of multinomial tests: the refinement no longer stops at the first
  grid that does not fit in memory. Each run records the fraction of the
  memory limit that it used (the cells grow about as the number of bins), and
  the next grid is at most what fits; if a run still stops at the limit, the
  grid is made 30% smaller and the run starts again. Example (Benford's law,
  k = 9, X², p near 0.05, tolerance 1e-3): at n = 1e5 the relative width goes
  from 1% (stop at 4096 bins) to 0.16% (26 856 bins, 13 s); at n = 3e5, from
  1% to 0.28%. `chain_bounds` (C++) has a new last argument, `max_cells`, for
  tests.

- Binning with the FFT. Binning (the certified bounds of `method = "dp"` for
  multinomial tests, and the grid of `cvm_test`) can do each step with one
  FFT in place of a loop over the next count. The law is written as a
  product over the categories (independent Poisson counts conditioned on
  their sum; binomial counts for the first row of a 2 x k table), so each
  step is a convolution: in two dimensions (cumulative count and binned
  statistic) for multinomial tests, and in the cumulative count for each bin
  for Cramér-von Mises and Anderson-Darling (multinomial counts and 2 x k
  tables). A step costs O(sqrt(n) G log(n G)) operations in place of O(n G).
  The rounding error of the FFT has a certified bound (Higham 2002, Theorem
  24.2), which is added to the bounds. This bound is an absolute error (3e-12
  to 9e-11 in the measurements), so the FFT is not used for small p-values.
  The FFT is in a new header, `fft.hpp`, shared with the Fourier method of
  r x c tables (two radix-2 stages in one pass, with the same operations as
  before). The choice is automatic, from counts of operations (not from
  times, so the result does not depend on the load of the computer):
  multinomial tests do one run with the FFT after the first grid (256 bins),
  and the larger grids use the FFT if it needs fewer operations and if its
  error bound stays below 5% of the requested width (the grids are then
  powers of 2); CvM and AD with `grid >= 1024` run both methods with
  `grid / 16` bins first. Measured (Apple M4 Max, one thread, G = 2048,
  `benchmarks/binning`): for Benford's law (k = 9, X²) and p near
  0.05, the direct sums are faster up to n = 3e5 (16 times faster at
  n = 1e3), and the FFT is 1.5 times faster at n = 1e6 (2.2 times for p near
  1e-6); for CvM with k = 10, the FFT is faster from n = 5000 (3.7 times at
  n = 5e4). No change of the interface. The bounds can change a little: when
  the FFT is used, its error bound is added and the grids are powers of 2,
  and the first run with the FFT can make the interval of a multinomial test
  smaller. Watson's test keeps the direct sums.
- One interface in Python and R. Each test has one function, named as in the
  paper: `multinomial_test` (was `gof_test`), `table_test`, `ks_test`,
  `cvm_test`, `watson_test`, `mann_whitney_test` (was `rank_test`),
  `barnard_test`, `boschloo_test`. The functions of the multinomial law have
  the prefix `multinomial_`: `multinomial_pvalue`, `_statistic`, `_cdf`,
  `_critical_value`, `_power`, `_outcomes` (was `high_mass_outcomes`),
  `_expectation` (Python: no prefix before; R: prefix `gof_` before). Their
  methods have the names of the paper: `"bypass"` (was `"rows"`), `"mitm"`,
  `"dp"` (was `"chain"`). The old names are removed.
- Updates of the tails (`tail_update.hpp`): the numbers are pairs of doubles
  (about 32 digits), with a bound of the rounding error. Before, with one
  double, a tail was summed again every 100 to 400 steps, and these sums took
  most of the time for large n. Now only the first tails of a loop are summed
  from their end: the tail pass grows as n^0.50 (k = 3) and n^1.00 (k = 4), as
  the first pass (before: n^0.68 and n^1.15). k = 3, n = 1e7: 2.4 times
  faster; n = 1000: 6 microseconds slower; the same speed near n = 1e5.
- 3 x 3 tables: the two tails are updated from one value of the loop to the
  next, and three rows with equal totals are listed one at a time when this is
  cheaper: O(N^1.5) instead of O(N^2) (9 to 18 times faster for N from 65536
  to 524288).
- Multinomial tests: one pass that sums the tail P(T >= t) directly, for
  every p, with both exact methods. The second pass (the "tail pass" for
  p < 1e-3), its listing with a limit that depended on p, and the tables of
  the distribution function per M are removed (`multinomial.hpp`: 3162 to
  2147 lines). Meet in the middle is used from k = 5 (was 6). The branch and
  bound of Bejerano et al. (`method = "bb"`) is removed. Time: 1.3 to 2.3
  times the old time at p near 0.5, faster for small p (0.04 to 0.8 times at
  p near 1e-6). Fixed: meet in the middle lost a relative 1e-7 when one group
  had a very small probability. The time model of `"auto"` with a time limit
  has its own fit for k = 5 (1.1 N^0.75 / 5e7 s).
- Fixed: `theta` did not end for Cressie-Read with lambda < 0 (the Newton step
  of the Chernoff bound was infinite; it is now limited to 50).
- Fixed: `multinomial_critical_value` failed ("no level found") when a
  category probability was 1e-5 or less and alpha was small: the search of
  the level now doubles its step when the tail does not fall.
- Tables with a time limit: two certified bounds in place of four. First a
  Chernoff bound with Young's inequality, then the exact search, then the
  Fourier method. The Chernoff bound on the lattice and the second pass of the
  stopped search ("bound search") are removed (about 440 lines). The 79
  published tables without an exact p-value are all decided, in 60 s and in
  10 s (before: two were not decided in 10 s). The `method` text says `young`
  in place of `chernoff-hoelder`. Fixed: an overflow of the size of the
  lattice for tables with many rows.
- The Lagrange bound of the probability statistic uses its start point, with
  no bisection: the proof needs no condition on the bisection steps. Time of
  the exact search: 0.93 to 1.21 times the time before.
- Cramer-von Mises, Anderson-Darling and Watson: `method` is `"auto"` or
  `"grid"`; `"lists"` is removed. The exact lists no longer merge values: when
  a state has more than `grid` values, the grid continues from the exact
  states.
- Mann-Whitney: a simpler algorithm. At most 6 levels: listing by meet in the
  middle; more levels: dynamic programming in one pass. The two passes joined
  in the middle, the cost model that chose the method, and the limit on the
  steps of the listing are removed. New pruning: a state is removed when all
  its completions are in the tail, or none is. Against the old version, with 7
  levels or more: up to 2 times faster for N below about 700, up to 1.9 times
  slower at N = 3000 (7 levels). The p-values do not change.
- Barnard and Boschloo: 12 local maxima of the grid are refined instead of 6.
  For equal group sizes and a two-sided test, the old choice missed 11 of 300
  maxima for n >= 4096 (by at most 0.0014).
- Tables with a time limit (`table_rxc`, `table_test(max_seconds > 0)`): new
  certified bounds from the conditional law of the statistic
  (`rxc_bounds.hpp`; proofs in `benchmarks/table_bounds/note/README.md`). (1) Chernoff
  bounds with an upper bound of the conditional moment generating function
  by Young's inequality over the rows (or columns): 1-D convolutions only.
  (2) The same with the exact conditional law: the convolution of the
  columns on the lattice of the partial row sums, periodized, by FFT (the
  aliased terms are >= 0; the rounding of the FFT is bounded). (3) A Fourier
  method: the characteristic function of the statistic from the same
  lattice, and the trigonometric polynomials of Vaaler (1985) above and
  below the indicator of the tail, for two-sided bounds. Cells outside a
  window of their hypergeometric law are bounded separately. The time
  limit now goes: Chernoff bounds (up to 5 %), the exact search (to 45 %;
  1 s when the upper bound is below 1e-10, as before), the new bounds (to
  90 %), the old bound search (rest); the result is the intersection. On
  the 29 r x c tables of the dataset that had no decision, the 60 s limit
  now gives a certified decision for all (for example X^2 of a 4 x 4
  table, N = 1449: [0.00596, 0.00611]; N = 34104, p near 0.13:
  [0.109, 0.165]). The old a priori bound (`log_bound`) stays as one more
  upper bound. Memory: up to 1 GB for the lattice.
- Watson test: `variant = "brown"` gives Brown's (1994) U_d^2 for grouped
  circular data (Humphreys and Ruxton 2017, eq. 4 and 5). U_d^2 = U^2 -
  sum p_j D_j^2 / (6 n) + C0: the lists of the Watson chain give the exact
  p-value (a term of each step); when they stop, the grid of U^2 gives a
  certified upper bound (p_lower = 0).
- 3 x 3 tables (`rxc.hpp`, closed form of the last two columns): the listing
  of the first count of the second column also stops when the rest of its
  mass is below 1e-300 of the mass listed. Before, when the tail found was
  still 0, it ran over the whole range of the count. Results do not change;
  the cost of 3 x 3 tables now has a proved bound (Theorem 3 of the paper).
- Tables (`rxc.hpp`, `Draw::tail`): a hypergeometric tail sum stops at its
  first term that underflows to 0 after the mode. Before, it ran to the end
  of the range (O(N) terms) for p far below 1e-100. Results do not change.
- Removed from the public interface (Python and R): `maxz_test` and
  `box_probability`. The paper no longer uses them; the C++ functions
  (`maxz_1sample`, the box probabilities) stay in the core, with their tests.
- Small p-values: the binomial tails of the tail pass of the rows method
  (k <= 4, p < 1e-3) and the hypergeometric tails of the 2 x 3 tables change
  from one row to the next by a few terms (`tail_update.hpp`), with a bound
  of the rounding error (a new sum from the end when the bound is above
  1e-13 of the tail). k = 3: O(sqrt n) instead of O(n) (n = 1e7, p = 1e-8:
  3.9 ms instead of 222 ms); k = 4: O(n) instead of O(n^1.5); 2 x 3 tables:
  O(sqrt N) instead of O(N), at any p. 2 x 2 tables keep the direct sums.
- One package for all tests on counts: Python `exactcounts` (was `multinomial`),
  R `ExactCounts` (was `FastMultinomial`), one C++ core in `core/exactcounts/`.
- New tests: 2 x k and r x c tables, Mann-Whitney with ties, Barnard and
  Boschloo, KS (multinomial counts and 2 x k tables), Cramér-von Mises, Anderson-Darling,
  Watson, largest |z|, box probability. One result type for all.
- Tables: 2 x 2 and 2 x 3 use a closed form of the last two columns (sums
  of hypergeometric tails, O(1) set-up for any n); r x 3 tables use the same
  closed form for the last two columns of the network; 2 x 4 and 2 x 5 use
  the network. A time limit (`max_seconds`) now gives a certified bound
  (`exact = False`, `p_lower <= p <= p_upper`) instead of an error; when a
  bound below 1e-10 is known before the search, the search stops after 1 s.
  For r x c tables, the exact search has 0.7 of the time; then a forward
  bound search gives p_lower (mass found in the tail) and p_upper (1 - mass
  found out of the tail), valid at each stop.
- Goodness of fit: certified bounds for large n (`method="chain"`), for X²,
  G, Cressie-Read and the probability statistic. A Markov chain over the
  cells; the state is the cumulative count and the partial statistic in G
  bins, with the mass split into "surely in the tail", "surely below" and
  "uncertain"; a lower bound of the terms of the other cells moves states
  into the tail early. The grid grows until `p_upper - p_lower <= tol *
p_upper` (`tol = 1e-3`) or until `max_seconds`. k = 9, n = 7683: width
  below 1e-4 in about 1 s. New `max_seconds` for `method="auto"`: if the
  predicted time of the exact method is above `max_seconds`, the chain has
  all the time; else the exact method has `max_seconds / 2`, then the chain
  the time that is left. `max_seconds = 0` (default) keeps the exact
  methods with no time limit. Python: `pvalue(..., full=True)` and
  `gof_test` give `exact`, `p_lower`, `p_upper` and the method used; R:
  `gof_pvalue` gives the attribute `p.bounds` and `gof_test` the element
  `p.bounds` when the p-value is not exact.
- KS: the mass that leaves the band is summed directly, so small p-values have
  full relative precision.
- Chain with lists before the bins (Cramér-von Mises, Anderson-Darling,
  Watson, goodness of fit). Each state of the chain keeps the values of
  the partial statistic of its paths, with their mass and no rounding,
  while it has few of them; the p-value is then exact (`exact = True`).
  A state has few values when the problem is small, or when the terms are
  on a lattice (uniform p). When the lists are full, the bins (the grid)
  are used as before. New argument `method = "auto"` (default), `"lists"`
  or `"grid"` for `cvm_test` and `watson_test`.
  - Cramér-von Mises and Anderson-Darling (Cramér-von Mises also for 2 x k tables): a list
    of at most `grid` intervals (two ends and a mass) per state. It is
    exact while each state has at most `grid` values: with `grid = 2000`,
    for example 5 categories with n = 200, 4 categories with n = 3000,
    or a 2 x 5 table with rows of 500, in a few ms. With more
    values, near values are merged: certified bounds. `"auto"` uses the
    lists while they are exact, and merges at the last lists only; else
    the grid continues from the exact states of the lists. For the same
    time, lists with merges at all steps (`"lists"`) give narrower bounds
    than the grid for few categories (k <= 6) and a p-value that is not
    small, and wider bounds for more categories or a small p-value: a
    value of a list costs about 2 ns, a cell of the grid about 0.3 ns.
  - The grid of these tests does one run in place of two: the sums
    rounded down give both bounds (an outcome in the tail ends in the
    last k - 2 cells below the threshold). Half the time, and a width of
    about (k - 2) p log(1 / p) / grid for a small p-value p. The grid
    counts the outcomes tied with the observed statistic in the upper
    bound only, so its width is at least their probability.
  - Watson: the lists keep the pairs (A, B) of partial sums of each
    state; equal pairs are united by a hash. The p-value is exact, at
    about the cost of a list of the outcomes (k = 6, n = 100: 0.1 to
    0.4 s), less for a uniform p. `"auto"` uses the grid when a step has
    more than `cells / 16` pairs; `"lists"` then stops with an error.
  - Goodness of fit, `method = "chain"`: the lists run first, with at
    most 8192 values per state, 40% of `max_seconds` (2e8 operations
    with no time limit), and stop at the first merge; then the bins as
    before. The lists end for X² with a uniform p: k = 10, n = 1000 in
    0.1 s; k = 37, n = 1000 in 1 s. The result is exact when the outcomes
    tied with the observed statistic are farther from the threshold
    (`rtol`) than the rounding bounds; else its width is their
    probability. The margin of the threshold is now 1e-15 (k + 4) times
    the size of its parts (was 1e-12 (k + 4)): for X², the ties are
    uncertain only when n is above about 1e4 X².
- Barnard / Boschloo: maximization on a grid with golden-section refinement;
  SciPy's shgo can miss the maximum.
- R: `multinomial_*` functions are now `gof_*`; `high_mass` and `expectation`
  are `gof_high_mass` and `gof_expectation`.
- One paper replaces the paper and the two notes; one benchmark protocol
  (`benchmarks/`); the dataset is recomputed with the package.

## 0.1.0 (unreleased)

- First version: C++ core, Python package `multinomial`, R package
  `FastMultinomial`, paper and benchmarks.
- Second algorithm, meet in the middle (`method="mitm"`), used by default
  from k = 6; `method` argument for cdf, critical value and power.
- Compensated summation of the row probabilities (absolute error 5e-12 to
  5e-15 at k = 6, n = 300).
- Most probable outcomes and E f(X) to within eps for any bounded f
  (`high_mass_outcomes`, `expectation`; R: `multinomial_high_mass`,
  `multinomial_expectation`).
