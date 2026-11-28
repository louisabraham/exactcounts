# Tests on tables, ranks and ordered categories. Each returns an object of
# class "htest"; tests with certified bounds (Cramer-von Mises,
# Anderson-Darling, Watson) also return p.bounds = c(lower, upper), and
# p.value is the upper bound.

.htest <- function(r, name, method, dname, extra = list()) {
  st <- r[[1]]
  names(st) <- name
  out <- list(statistic = st, p.value = r[[2]], method = method, data.name = dname)
  if (r[[5]] == 0) out$p.bounds <- c(lower = r[[3]], upper = r[[4]])
  structure(c(out, extra), class = "htest")
}

.table <- function(table) {
  t <- as.matrix(table)
  if (nrow(t) < 2 || ncol(t) < 2) stop("table must have at least 2 rows and 2 columns")
  if (any(t < 0) || any(t != round(t))) stop("counts must be non-negative integers")
  storage.mode(t) <- "integer"
  t
}

.alt <- function(alternative) match.arg(alternative, c("two.sided", "less", "greater"))
.alt_c <- function(a) c(two.sided = "two-sided", less = "less", greater = "greater")[[a]]

#' Exact conditional test of independence for an r x c table
#'
#' The p-value is \eqn{P(T(X) \ge T(x))} over the tables with the same row
#' and column totals (product of hypergeometric draws). \code{stat = "prob"}
#' orders the tables by probability (Fisher-Freeman-Halton, as
#' \code{fisher.test}); \code{stat = "chisq"} by Pearson's chi-square.
#' 2 x 2 and 2 x 3 tables use a closed form of the last two columns (sums of
#' hypergeometric tails); larger tables use a network algorithm.
#'
#' @param table A matrix of counts.
#' @param stat \code{"prob"} or \code{"chisq"}.
#' @param threads Threads for tables with at least 3 rows and 3 columns.
#' @param max_seconds If positive, the call stops after this time. The
#'   exact search has 0.7 \code{max_seconds}; when it does not finish, a
#'   bound search uses the rest of the time (after 1 s when a certified bound
#'   below 1e-10 is known), and the result gives certified bounds
#'   \code{p.bounds} (lower, upper); \code{p.value} is the upper bound.
#' @return An object of class \code{"htest"}.
#' @examples
#' table_test(matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3))
#' @export
table_test <- function(table, stat = c("prob", "chisq"), threads = 1, max_seconds = 0) {
  stat <- match.arg(stat)
  dname <- deparse1(substitute(table))
  t <- .table(table)
  r <- if (nrow(t) == 2 || ncol(t) == 2) {
    if (nrow(t) != 2) t <- t(t)
    .Call(ec_table_2xk, t[1, ], t[2, ], stat, as.numeric(max_seconds))
  } else {
    .Call(ec_table_rxc, t, stat, as.integer(threads), as.numeric(max_seconds))
  }
  .htest(r, if (stat == "prob") "-log P" else "X-squared",
         paste("Exact conditional test for a", nrow(t), "x", ncol(t), "table,",
               if (stat == "prob") "probability ordering (Fisher-Freeman-Halton)" else "Pearson's chi-square ordering"),
         dname)
}

#' Exact Mann-Whitney test with ties
#'
#' \code{x[j]} and \code{y[j]} are the counts of the two samples at the j-th
#' distinct value, in increasing order (for example the answers of two groups
#' on a five-level scale). The p-value is exact given the ties.
#'
#' @param x,y Counts per level.
#' @param alternative \code{"two.sided"}, \code{"less"} or \code{"greater"}.
#' @return An object of class \code{"htest"}; the statistic is U of \code{x}.
#' @examples
#' rank_test(c(5, 10, 12, 8, 3), c(2, 6, 10, 12, 9))
#' @export
rank_test <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  a <- .alt(alternative)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(y)))
  r <- .Call(ec_rank_sum_ties, as.integer(x), as.integer(y), .alt_c(a))
  .htest(r, "U", "Exact Mann-Whitney test with ties", dname, list(alternative = a))
}

#' Barnard's and Boschloo's unconditional tests for a 2 x 2 table
#'
#' Same statistics and p-values as SciPy's \code{barnard_exact} and
#' \code{boschloo_exact}, with O(n) terms per value of the nuisance
#' parameter. The table has the two samples in its columns, as in SciPy.
#'
#' @param table A 2 x 2 matrix of counts.
#' @param alternative \code{"two.sided"}, \code{"less"} or \code{"greater"}.
#' @param pooled Pooled variance in Barnard's Wald statistic.
#' @param n Number of starting points of the maximization over the nuisance
#'   parameter.
#' @return An object of class \code{"htest"}.
#' @examples
#' barnard_test(matrix(c(7, 12, 8, 3), 2))
#' boschloo_test(matrix(c(7, 12, 8, 3), 2))
#' @export
barnard_test <- function(table, alternative = c("two.sided", "less", "greater"),
                         pooled = TRUE, n = 32) {
  a <- .alt(alternative)
  dname <- deparse1(substitute(table))
  t <- .table(table)
  r <- .Call(ec_barnard, t, .alt_c(a), as.logical(pooled), as.integer(n))
  .htest(r, "Wald", "Barnard's unconditional exact test", dname, list(alternative = a))
}

#' @rdname barnard_test
#' @export
boschloo_test <- function(table, alternative = c("two.sided", "less", "greater"), n = 32) {
  a <- .alt(alternative)
  dname <- deparse1(substitute(table))
  t <- .table(table)
  r <- .Call(ec_boschloo, t, .alt_c(a), as.integer(n))
  .htest(r, "Fisher p", "Boschloo's unconditional exact test", dname, list(alternative = a))
}

#' Exact discrete Kolmogorov-Smirnov test for ordered categories
#'
#' One sample: counts \code{x} against the null probabilities \code{p}.
#' Two samples: counts \code{x} and \code{y}, exact conditional test given
#' the pooled counts (the permutation test with ties).
#'
#' @param x Counts per category, in the natural order.
#' @param p Null probabilities (one sample).
#' @param y Counts of the second sample.
#' @return An object of class \code{"htest"}.
#' @examples
#' ks_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' ks_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
#' @export
ks_test <- function(x, p = NULL, y = NULL) {
  if (is.null(p) == is.null(y)) stop("give either p (one sample) or y (two samples)")
  dname <- deparse1(substitute(x))
  if (is.null(y)) {
    r <- .Call(ec_ks_1sample, as.integer(x), as.numeric(p))
    .htest(r, "D", "Exact discrete Kolmogorov-Smirnov test, one sample", dname)
  } else {
    r <- .Call(ec_ks_2sample, as.integer(x), as.integer(y))
    .htest(r, "D", "Exact discrete Kolmogorov-Smirnov test, two samples", dname)
  }
}

#' Discrete Cramer-von Mises and Anderson-Darling tests
#'
#' Statistics of Choulakian, Lockhart and Stephens (1994), with the weights
#' \eqn{t_c = (p_c + p_{c+1})/2} (\code{weights = "t"}) or \eqn{p_c}
#' (\code{"p"}). With \code{y}: the two-sample Cramer-von Mises test with
#' ties.
#'
#' With \code{method = "intervals"}, each state of the chain keeps the
#' partial sums of the statistic as at most \code{grid} intervals. When the
#' partial sums of each state take at most \code{grid} values, the p-value
#' is exact. Else near values are merged, and the p-value has certified
#' bounds (\code{p.bounds}); \code{p.value} is the upper bound. With
#' \code{method = "grid"}, the partial sums are rounded down to
#' \code{grid} steps (certified bounds). \code{"auto"} uses the intervals
#' while they are exact; when values must be merged, the grid continues from
#' the exact states of the intervals. For the same time, \code{"intervals"}
#' has narrower bounds than the grid for few categories (\eqn{k \le 6}) and a
#' p-value that is not small, and wider bounds otherwise. The width of the
#' grid is about
#' \eqn{(k - 2) p \log(1/p) / } \code{grid} for a small p-value \eqn{p}.
#'
#' @inheritParams ks_test
#' @param stat \code{"cvm"} or \code{"ad"}.
#' @param weights \code{"t"} or \code{"p"}.
#' @param grid Largest number of intervals of a state, or number of grid
#'   steps of the statistic.
#' @param method \code{"auto"}, \code{"intervals"} or \code{"grid"}.
#' @return An object of class \code{"htest"}; \code{p.bounds} is present
#'   when the p-value is not exact.
#' @examples
#' cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' @export
cvm_test <- function(x, p = NULL, y = NULL, stat = c("cvm", "ad"),
                     weights = c("t", "p"), grid = 2000,
                     method = c("auto", "intervals", "grid")) {
  stat <- match.arg(stat)
  weights <- match.arg(weights)
  method <- match.arg(method)
  if (is.null(p) == is.null(y)) stop("give either p (one sample) or y (two samples)")
  dname <- deparse1(substitute(x))
  kind <- function(r) if (r[[5]] != 0) "exact" else "certified bounds"
  if (is.null(y)) {
    r <- .Call(ec_cvm_1sample, as.integer(x), as.numeric(p), stat, weights, as.integer(grid), method)
    .htest(r, if (stat == "cvm") "W2" else "A2",
           paste0("Discrete ", if (stat == "cvm") "Cramer-von Mises" else "Anderson-Darling",
                  " test, ", kind(r)), dname)
  } else {
    if (stat != "cvm") stop("the two-sample test is for stat = 'cvm' only")
    r <- .Call(ec_cvm_2sample, as.integer(x), as.integer(y), as.integer(grid), method)
    .htest(r, "W2", paste0("Two-sample Cramer-von Mises test with ties, ", kind(r)), dname)
  }
}

#' Discrete Watson test for circular categories
#'
#' With \code{method = "lists"}, each state of the chain keeps the pairs of
#' partial sums of its paths, and the p-value is exact. The cost is about
#' that of a list of the outcomes (k = 6, n = 100: 0.4 s; less for a uniform
#' \code{p}), and the lists stop with an error above \code{cells / 16}
#' pairs in one step. With \code{method = "grid"}, the p-value has
#' certified bounds (\code{p.bounds}). \code{"auto"} uses the lists, and
#' the grid when they stop.
#'
#' @inheritParams ks_test
#' @param cells Size of the grid of states. The width of the bounds falls
#'   as 1/cells; the default uses about 3 s and 5 GB of memory.
#' @param method \code{"auto"}, \code{"lists"} or \code{"grid"}.
#' @return An object of class \code{"htest"}; \code{p.bounds} is present
#'   when the p-value is not exact.
#' @examples
#' watson_test(c(4, 3, 2, 3, 6, 4, 3), rep(1 / 7, 7))
#' @export
watson_test <- function(x, p, cells = 1e8, method = c("auto", "lists", "grid")) {
  method <- match.arg(method)
  dname <- deparse1(substitute(x))
  r <- .Call(ec_watson_1sample, as.integer(x), as.numeric(p), as.numeric(cells), method)
  .htest(r, "U2", paste0("Discrete Watson test, ",
                         if (r[[5]] != 0) "exact" else "certified bounds"), dname)
}

#' Exact test of the largest standardized count
#'
#' Family-wise p-value of \eqn{\max_i |z_i|}, \eqn{z_i = (x_i - n p_i) /
#' \sqrt{n p_i (1 - p_i)}} (with a continuity correction by default), as in
#' digit tests; it replaces Bonferroni's bound.
#'
#' @inheritParams ks_test
#' @param continuity Continuity correction.
#' @return An object of class \code{"htest"}.
#' @examples
#' maxz_test(c(30, 18, 12, 10, 8, 7, 6, 5, 4), log10(1 + 1 / (1:9)))
#' @export
maxz_test <- function(x, p, continuity = TRUE) {
  dname <- deparse1(substitute(x))
  r <- .Call(ec_maxz_1sample, as.integer(x), as.numeric(p), as.logical(continuity))
  .htest(r, "max |z|", "Exact test of the largest standardized count", dname)
}

#' Probability of a box
#'
#' \eqn{P(X_i \le b_i} for all \eqn{i)}, for \eqn{X} multinomial (give
#' \code{p}) or multivariate hypergeometric (\code{n} draws from an urn with
#' \code{K[i]} items of color \code{i}; give \code{K}).
#'
#' @param b Upper bounds.
#' @param n Number of trials or draws.
#' @param p Probabilities (multinomial).
#' @param K Items of each color (hypergeometric).
#' @return The probability.
#' @examples
#' box_probability(c(4, 5, 6), 12, p = c(0.3, 0.3, 0.4))
#' @export
box_probability <- function(b, n, p = NULL, K = NULL) {
  if (is.null(p) == is.null(K)) stop("give either p (multinomial) or K (hypergeometric)")
  if (!is.null(p)) .Call(ec_box_multinomial, as.integer(b), as.numeric(p), as.integer(n))
  else .Call(ec_box_hypergeometric, as.integer(b), as.integer(K), as.integer(n))
}
