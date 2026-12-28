# ExactCounts (development version)

* `table_test` for r x c tables: the lists of the meet in the middle are
  sorted with a radix sort. Same p-values, 1.3 times faster in geometric mean
  on the cases of the benchmark protocol (up to 2.2 times).

# ExactCounts 0.3.0

* `mann_whitney_test` has `max_memory_gb` (default 1 GB; `Inf`: no limit). Its
  dynamic programming has a cost of O(N^3 log N) and an error of at most 1e-25
  for each tail, in one pass.

* Every test has `max_seconds` (default 60): the p-value is exact if the
  computation ends in time; otherwise the result has certified bounds, or the
  call stops with an error that names the option to change. `max_seconds = Inf`:
  no limit (`0` still works, with a deprecation warning).
* Memory budgets for meet in the middle, the exact search of tables, the
  Mann-Whitney dynamic programming and `method = "dp"`; `watson_test` has the
  default `cells = 1e7` (about 0.6 GB).
* Esc / Ctrl-C stops a computation within about 0.1 s.
* One rule for the counts: integers >= 0 and <= 2^31 - 1. Non-integer counts,
  `NA`, `NaN` and negative counts are errors (they were rounded or truncated).
* `p` must sum to 1 for `ks_test`, `cvm_test` and `watson_test` (a second
  argument by position is `p`; give `y = ` by name). The multinomial functions
  normalize another sum, with a deprecation warning.
* The result has class `c("ectest", "htest")`, with `p.bounds`, `exact`,
  `algorithm` (the names of the paper: "bypass", "mitm", "dp", "fourier",
  "chernoff") and `note`; `print` shows the bounds when the p-value is not
  exact. A wide interval gives a warning of class `wideIntervalWarning`.
* `multinomial_test` has `rtol`, `grid` and `below_theta`;
  `multinomial_pvalue` is deprecated.
* New: `table_test(stat = "llr")` (the G-test), and
  `table_test(alternative = "less" | "greater")` for 2 x 2 tables.
* `cvm_test` and `watson_test`: `method = "binning"` replaces `"grid"`
  (deprecated).
* `table_test` of a table with one row or one column left gives p = 1.
* `Depends: R (>= 4.0.0)`; thread flags in `Makevars`.

The full list is in `CHANGELOG.md` of https://github.com/louisabraham/exactcounts.
