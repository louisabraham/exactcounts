# Changelog

## 0.2.0 (unreleased)

- One package for all tests on counts: Python `exactcounts` (was `multinomial`),
  R `ExactCounts` (was `FastMultinomial`), one C++ core in `core/exactcounts/`.
- New tests: 2 x k and r x c tables, Mann-Whitney with ties, Barnard and
  Boschloo, KS (one and two samples), Cramér-von Mises, Anderson-Darling,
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
- Chain with lists in place of bins (Cramér-von Mises, Anderson-Darling,
  Watson, goodness of fit). Each state of the chain keeps the values of
  the partial statistic of its paths with their mass, with no rounding,
  while it has few of them; the p-value is then exact. A state has few
  values when the problem is small, or when the terms are on a lattice
  (uniform p, two samples). The bins are used when the lists are full.
  - Cramér-von Mises and Anderson-Darling (one and two samples): a list of
    at most `grid` intervals (two endpoints and a mass) per state, exact
    while a state has at most `grid` values (`exact = True`): with `grid =
    2000`, 5 categories with n = 200, 4 categories with n = 3000, two
    samples of 500 with 7 categories, in 1 to 3 ms. With more values, near
    values are merged (buckets between the smallest and largest value of
    the state): certified bounds. New argument `method`: `"intervals"`,
    `"grid"` or `"auto"` (default): the intervals while they are exact,
    and with merges at the last lists only; else the grid continues from
    the exact states of the intervals. For the same time, intervals with
    merges at the last lists have narrower bounds than the grid (9 to 50
    times for k = 5, n = 1000). With merges at all steps (`"intervals"`),
    they are narrower than the grid for few categories and a p-value that
    is not small (up to 10 times for k <= 6) and wider for many categories
    or a small p-value (2 to 20 times: the inner loop of the grid is a sum
    of aligned rows); `"auto"` costs at most 1.3 times the grid and, in
    the cases tried, at most 3.3 times the better of the two.
  - The grid of these tests does one run in place of two: the sums
    rounded down give both bounds, because an outcome in the tail ends in
    the last k - 2 cells below the threshold (the last term is not
    rounded). Half the time, and a width of k - 2 cells in place of k - 1:
    about (k - 2) w f(w) / grid, with f the density of the statistic at
    the observed value w (w f(w) is about p log(1 / p) for a small
    p-value). The grid counts the outcomes tied with the observed
    statistic in the upper bound only, so its width is at least their
    probability (0.03 in a case with k = 5, n = 50).
  - Watson: `method = "lists"` keeps the pairs of partial sums (A, B) of
    each state, united by a hash; the p-value is exact, at about the cost
    of a list of the outcomes (k = 6, n = 100: 0.4 s; k = 5, n = 200:
    0.1 s; k = 12, n = 40, uniform: 3 s), where the grid has a width of
    0.02 to 0.08 in 5 to 7 s. `"auto"` (default) uses the lists and, when a
    step has more than `cells / 16` pairs, the grid as before.
  - Goodness of fit, `method = "chain"`: the lists run first, with at most
    8192 values per state, 40% of `max_seconds` (2e8 operations with no
    time limit), and stop at the first merge; then the bins as before.
    They end for X² with a uniform p (the partial sums are on a lattice):
    k = 10, n = 1000 in 0.1 s; k = 37, n = 1000 in 0.9 s; k = 49, n = 300
    in 0.1 s. The result is exact when the rounding bound of the threshold
    is below `rtol`; else its width is the probability of the outcomes
    tied with the observed statistic, which the bins cannot reduce (they
    ran for seconds on these cases). For other statistics and p (Benford,
    k = 9, n = 7683) the lists stop after 0.04 s of 1 s.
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
