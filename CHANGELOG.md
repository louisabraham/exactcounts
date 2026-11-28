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
- Cramér-von Mises and Anderson-Darling (one and two samples): new method
  `"intervals"`. Each state of the chain keeps the partial sums of the
  statistic as a list of at most `grid` intervals (two endpoints and a
  mass), in place of `grid` bins of equal width over the whole range. The
  term of a step is added to the endpoints with no rounding, and the last
  step builds no list. When the partial sums of each state take at most
  `grid` values, no value is merged and the p-value is exact (`exact =
  True`): with `grid = 2000`, 5 categories with n = 1000 (17 ms), 4
  categories with n = 3000 (3 ms), two samples of 500 with 7 categories
  (3 ms). Else the values of a state go to buckets between its smallest
  and largest value, and near buckets form one interval: certified bounds.
  For the same `grid`, they are 1.3 to 3.3 times narrower than those of
  the grid and take 2 to 5 times longer; for the same time, the intervals
  are narrower up to 7 categories and the grid from 8. The grid counts the
  outcomes tied with the observed statistic in the upper bound only, so
  its width is at least their probability for any `grid` (0.03 in a case
  with k = 5, n = 50). New argument `method`: `"intervals"`, `"grid"` (the
  method of before) or `"auto"` (default): the intervals; from 8
  categories, the grid when the intervals are not exact.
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
