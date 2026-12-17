# Changelog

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
  `experiments/bench/fft_binning`): for Benford's law (k = 9, X²) and p near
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
  (`rxc_bounds.hpp`; proofs in `experiments/bounds/README.md`). (1) Chernoff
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
  (`experiments/bench/`); the dataset is recomputed with the package.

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
