# Tests on tables, ranks and ordered categories. Each returns an object of
# class c("ectest", "htest") (checks.R): p.bounds = c(lower, upper), exact,
# algorithm (the method of the paper) and note; when the p-value is not exact,
# p.value is the upper bound.

.alt <- function(alternative) match.arg(alternative, c("two.sided", "less", "greater"))
.alt_c <- function(a) c(two.sided = "two-sided", less = "less", greater = "greater")[[a]]

#' Exact conditional test of independence for an r x c table
#'
#' The p-value is \eqn{P(T(X) \ge T(x))} over the tables with the same row
#' and column totals (product of hypergeometric draws). \code{stat = "prob"}
#' orders the tables by probability (Fisher-Freeman-Halton, as
#' \code{fisher.test}); \code{stat = "chisq"} by Pearson's chi-square;
#' \code{stat = "llr"} by the log-likelihood ratio G (the G-test). Rows and
#' columns with total 0 are removed; a table with one row or one column left
#' has p = 1. 2 x 2 and 2 x 3 tables use a closed form of the last two columns
#' (sums of hypergeometric tails); larger tables use a network algorithm with
#' meet in the middle.
#'
#' @param table A matrix of counts (integers >= 0), not observations
#'   (tabulate them first with \code{table()}).
#' @param stat \code{"prob"}, \code{"chisq"} or \code{"llr"}.
#' @param alternative \code{"two.sided"}, or for a 2 x 2 table \code{"less"}
#'   or \code{"greater"}: the one-sided test of Fisher, \eqn{P(X_{11} \le
#'   x_{11})} or \eqn{P(X_{11} \ge x_{11})}, as \code{fisher.test}. The
#'   statistic is then \eqn{x_{11}}, and \code{stat} is not used.
#' @param threads Threads for tables with at least 3 rows and 3 columns.
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit). For tables with 3 rows and 3 columns or more (also 2 x k with
#'   \eqn{k \ge 4}): first a Chernoff bound with Young's inequality, then the
#'   exact search, then, if it does not end, the Fourier method until
#'   \code{max_seconds}. The result then has certified bounds
#'   \code{p.bounds}; \code{p.value} is the upper bound. The exact search also
#'   stops at its memory budget (about 2 GB).
#' @return An object of class \code{c("ectest", "htest")}.
#' @examples
#' table_test(matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3))
#' table_test(matrix(c(3, 1, 1, 3), 2), alternative = "greater")
#' table_test(matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3), stat = "llr")
#' @export
table_test <- function(table, stat = c("prob", "chisq", "llr"),
                       alternative = c("two.sided", "less", "greater"), threads = 1,
                       max_seconds = 60) {
  stat <- match.arg(stat)
  a <- .alt(alternative)
  dname <- deparse1(substitute(table))
  t <- .count_table(table)
  ms <- .max_seconds(max_seconds)
  label <- c(prob = "probability ordering (Fisher-Freeman-Halton)",
             chisq = "Pearson's chi-square ordering", llr = "log-likelihood ratio ordering (G-test)")
  sname <- c(prob = "-log P", chisq = "X-squared", llr = "G")[[stat]]
  if (a != "two.sided") {
    if (nrow(t) != 2 || ncol(t) != 2) stop("alternative 'less' and 'greater' are for 2 x 2 tables only")
    r <- .Call(ec_table_2xk, t[1, ], t[2, ], stat, ms, .alt_c(a))
    return(.result(r, "x[1, 1]", "one-sided test of Fisher for a 2 x 2 table", dname, "table_test",
                   list(alternative = a)))
  }
  t <- t[rowSums(t) > 0, colSums(t) > 0, drop = FALSE]
  if (nrow(t) < 2 || ncol(t) < 2)  # one row or one column left: every table has the same margins
    return(.result(list(0, 1, 1, 1, TRUE, 0, "trivial", ""), sname,
                   paste("conditional test for a", nrow(t), "x", ncol(t), "table"), dname, "table_test"))
  r <- if (nrow(t) == 2 || ncol(t) == 2) {
    if (nrow(t) != 2) t <- t(t)
    .Call(ec_table_2xk, t[1, ], t[2, ], stat, ms, "two-sided")
  } else {
    .Call(ec_table_rxc, t, stat, as.integer(threads), ms)
  }
  .result(r, sname, paste("conditional test for a", nrow(t), "x", ncol(t), "table,", label[[stat]]),
          dname, "table_test")
}

#' Exact Mann-Whitney test with ties, for counts
#'
#' \code{x} and \code{y} are the counts of the two groups at each level of an
#' ordered scale (integers >= 0), not observations: \code{x[j]} and
#' \code{y[j]} are the numbers of answers of the two groups at the j-th level,
#' in increasing order (the two rows of a 2 x k table). To test observations,
#' tabulate them first, or use \code{wilcox.test}. The p-value is exact given
#' the ties.
#'
#' @param x,y Counts per level.
#' @param alternative \code{"two.sided"}, \code{"less"} or \code{"greater"}.
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit).
#' @param max_memory_gb Memory budget in GB (default 1; \code{Inf}: no limit).
#'   With 7 levels or more, 1 GB is enough up to about 1800 observations
#'   (2000 with 30 levels). When the time or the memory is not enough, the result has
#'   certified bounds.
#' @return An object of class \code{c("ectest", "htest")}; the statistic is U
#'   of \code{x}.
#' @examples
#' mann_whitney_test(c(5, 10, 12, 8, 3), c(2, 6, 10, 12, 9))
#' @export
mann_whitney_test <- function(x, y, alternative = c("two.sided", "less", "greater"),
                              max_seconds = 60, max_memory_gb = 1) {
  a <- .alt(alternative)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(y)))
  if (!is.numeric(max_memory_gb) || length(max_memory_gb) != 1L || is.na(max_memory_gb) ||
      !(max_memory_gb > 0))
    stop("max_memory_gb must be > 0 (Inf: no limit)", call. = FALSE)
  r <- .Call(ec_rank_sum_ties, .counts(x, "x", 1L), .counts(y, "y", 1L), .alt_c(a),
             .max_seconds(max_seconds), as.double(max_memory_gb))
  .result(r, "U", "Mann-Whitney test with ties", dname, "mann_whitney_test", list(alternative = a))
}

#' Barnard's and Boschloo's unconditional tests for a 2 x 2 table
#'
#' Same statistics and p-values as SciPy's \code{barnard_exact} and
#' \code{boschloo_exact}, with O(n) terms per value of the nuisance
#' parameter. The two columns are the independent binomial counts, as in SciPy.
#'
#' @param table A 2 x 2 matrix of counts.
#' @param alternative \code{"two.sided"}, \code{"less"} or \code{"greater"}.
#' @param pooled Pooled variance in Barnard's Wald statistic.
#' @param n Number of starting points of the maximization over the nuisance
#'   parameter. As in SciPy, the maximum is not certified (see \code{note}).
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit); the time limit gives an error.
#' @return An object of class \code{c("ectest", "htest")}.
#' @examples
#' barnard_test(matrix(c(7, 12, 8, 3), 2))
#' boschloo_test(matrix(c(7, 12, 8, 3), 2))
#' @export
barnard_test <- function(table, alternative = c("two.sided", "less", "greater"),
                         pooled = TRUE, n = 32, max_seconds = 60) {
  a <- .alt(alternative)
  dname <- deparse1(substitute(table))
  t <- .table22(table)
  r <- .Call(ec_barnard, t, .alt_c(a), as.logical(pooled), as.integer(n), .max_seconds(max_seconds))
  .result(r, "Wald", "Barnard's unconditional test", dname, "barnard_test", list(alternative = a))
}

.table22 <- function(table) {
  t <- .count_table(table)
  if (nrow(t) != 2 || ncol(t) != 2) stop("table must be 2 x 2")
  t
}

#' @rdname barnard_test
#' @export
boschloo_test <- function(table, alternative = c("two.sided", "less", "greater"), n = 32,
                          max_seconds = 60) {
  a <- .alt(alternative)
  dname <- deparse1(substitute(table))
  t <- .table22(table)
  r <- .Call(ec_boschloo, t, .alt_c(a), as.integer(n), .max_seconds(max_seconds))
  .result(r, "Fisher p", "Boschloo's unconditional test", dname, "boschloo_test", list(alternative = a))
}

#' Exact discrete Kolmogorov-Smirnov test for ordered categories
#'
#' With \code{p}, multinomial counts: the counts \code{x} against the null
#' probabilities \code{p}. With \code{y}, 2 x k table: \code{x} and \code{y}
#' are its two rows, and the test is exact given the column totals (the
#' permutation test with ties). Give \code{y} by name: a second argument
#' by position is \code{p}, which must sum to 1.
#'
#' @param x Counts per category (integers >= 0), in the natural order of the
#'   categories; not observations.
#' @param p Null probabilities (multinomial counts), with a sum of 1.
#' @param y Second row of a 2 x k table; \code{x} is the first row.
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit); at the time limit, the test gives an error. For a p-value below
#'   about 1e-300, the result is the certified interval [0, p_upper].
#' @return An object of class \code{c("ectest", "htest")}.
#' @examples
#' ks_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' ks_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
#' @export
ks_test <- function(x, p = NULL, y = NULL, max_seconds = 60) {
  if (is.null(p) == is.null(y)) stop("give either p (null probabilities) or y (second row of a 2 x k table)")
  dname <- deparse1(substitute(x))
  x <- .counts(x)
  ms <- .max_seconds(max_seconds)
  if (is.null(y)) {
    r <- .Call(ec_ks_counts, x, .probs(p, k = length(x)), ms)
    .result(r, "D", "discrete Kolmogorov-Smirnov test, multinomial counts", dname, "ks_test")
  } else {
    r <- .Call(ec_ks_table, x, .counts(y, "y"), ms)
    .result(r, "D", "discrete Kolmogorov-Smirnov test, 2 x k table", dname, "ks_test")
  }
}

.chain_method <- function(method, test) {
  method <- .method_alias(method, "grid", "binning", test)
  match.arg(method, c("auto", "dp", "binning"))
}

#' Discrete Cramer-von Mises and Anderson-Darling tests
#'
#' Statistics of Choulakian, Lockhart and Stephens (1994), with the weights
#' \eqn{t_c = (p_c + p_{c+1})/2} (\code{weights = "t"}) or \eqn{p_c}
#' (\code{"p"}). With \code{y}: the Cramer-von Mises test of the 2 x k
#' table with the rows \code{x} and \code{y}, with ties.
#'
#' The p-value is exact when the dynamic programming can keep the list of
#' the values of the partial sum of each state (at most \code{grid} values).
#' Else it gives certified bounds (\code{p.bounds}) of width about
#' \eqn{(k - 2) p \log(1/p) / } \code{grid} for a small p-value \eqn{p};
#' \code{p.value} is the upper bound. The exact lists have half of
#' \code{max_seconds}, binning the rest; binning that does not end in time
#' gives an error. Each step of binning is direct sums, or one FFT in the
#' cumulative count for each step of the grid (faster for large \eqn{n}); the
#' rounding error of the FFT has a certified bound, added to the bounds.
#'
#' @inheritParams ks_test
#' @param stat \code{"cvm"} or \code{"ad"}.
#' @param weights \code{"t"} or \code{"p"}.
#' @param grid Advanced: the largest number of values in the list of a state,
#'   and the number of grid steps of the statistic.
#' @param method Advanced: \code{"auto"} or \code{"dp"} (lists, then
#'   binning), \code{"binning"} (binning from the start; the old name
#'   \code{"grid"} is deprecated).
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit).
#' @return An object of class \code{c("ectest", "htest")}.
#' @examples
#' cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' @export
cvm_test <- function(x, p = NULL, y = NULL, stat = c("cvm", "ad"),
                     weights = c("t", "p"), grid = 2000,
                     method = c("auto", "dp", "binning", "grid"), max_seconds = 60) {
  stat <- match.arg(stat)
  weights <- match.arg(weights)
  method <- .chain_method(if (missing(method)) "auto" else method, "cvm_test")
  if (is.null(p) == is.null(y)) stop("give either p (null probabilities) or y (second row of a 2 x k table)")
  dname <- deparse1(substitute(x))
  x <- .counts(x)
  ms <- .max_seconds(max_seconds)
  if (is.null(y)) {
    r <- .Call(ec_cvm_counts, x, .probs(p, k = length(x)), stat, weights, as.integer(grid), method, ms)
    .result(r, if (stat == "cvm") "W2" else "A2",
            paste("discrete", if (stat == "cvm") "Cramer-von Mises" else "Anderson-Darling",
                  "test, multinomial counts"), dname, "cvm_test")
  } else {
    if (stat != "cvm") stop("y (2 x k table) is for stat = 'cvm' only")
    r <- .Call(ec_cvm_table, x, .counts(y, "y"), as.integer(grid), method, ms)
    .result(r, "W2", "Cramer-von Mises test with ties, 2 x k table", dname, "cvm_test")
  }
}

#' Discrete Watson test for circular categories
#'
#' The p-value is exact when the dynamic programming can keep the pairs of
#' partial sums of its paths (cost about that of a list of the outcomes:
#' k = 6, n = 100: 0.4 s; less for a uniform \code{p}). Else a grid of
#' \code{cells} cells gives certified bounds (\code{p.bounds}); their width
#' falls as 1/cells. The exact lists have half of \code{max_seconds}, the
#' grid the rest; a grid that does not end in time gives an error.
#'
#' @inheritParams ks_test
#' @param cells Advanced: the size of the grid. The default 1e7 needs about
#'   0.6 GB of memory (55 bytes per cell); 1e8 gives a 10 times narrower
#'   interval with 5.5 GB.
#' @param method Advanced: \code{"auto"} or \code{"dp"} (lists, then the
#'   grid), \code{"binning"} (the grid from the start; the old name
#'   \code{"grid"} is deprecated).
#' @param variant \code{"choulakian"} (default): \eqn{U^2} of Choulakian,
#'   Lockhart and Stephens (1994). \code{"brown"}: Brown's (1994)
#'   \eqn{U_d^2} for grouped data (equations 4 and 5 of Humphreys and
#'   Ruxton 2017). For \code{"brown"} the grid gives only an upper bound,
#'   from \eqn{U_d^2 \le U^2 + C_0} (lower bound 0).
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit).
#' @return An object of class \code{c("ectest", "htest")}.
#' @examples
#' watson_test(c(4, 3, 2, 3, 6, 4, 3), rep(1 / 7, 7))
#' watson_test(c(16, 25, 22, 37), rep(1 / 4, 4), variant = "brown")
#' @export
watson_test <- function(x, p, cells = 1e7, method = c("auto", "dp", "binning", "grid"),
                        variant = c("choulakian", "brown"), max_seconds = 60) {
  method <- .chain_method(if (missing(method)) "auto" else method, "watson_test")
  variant <- match.arg(variant)
  dname <- deparse1(substitute(x))
  x <- .counts(x)
  r <- .Call(ec_watson_counts, x, .probs(p, k = length(x)), as.numeric(cells), method, variant,
             .max_seconds(max_seconds))
  .result(r, if (variant == "brown") "Ud2" else "U2",
          if (variant == "brown") "Brown's grouped Watson test" else "discrete Watson test",
          dname, "watson_test")
}
