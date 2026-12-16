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

.kind <- function(r) if (r[[5]] != 0) "exact" else "certified bounds"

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
#' @param max_seconds If positive, the call stops after this time. First
#'   Chernoff bounds of the conditional law, then the exact search until
#'   0.45 \code{max_seconds} (1 s when a certified bound below 1e-10 is
#'   known); when it does not finish, certified bounds from the conditional
#'   law of the statistic (Fourier method, Chernoff bounds on the lattice of
#'   partial sums) and a bound search use the rest of the time. The result
#'   then gives certified bounds \code{p.bounds} (lower, upper);
#'   \code{p.value} is the upper bound.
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
#' \code{x} and \code{y} are the two rows of a 2 x k table: \code{x[j]} and
#' \code{y[j]} are the counts at the j-th distinct value, in increasing order (for example the answers of two groups
#' on a five-level scale). The p-value is exact given the ties.
#'
#' @param x,y Counts per level.
#' @param alternative \code{"two.sided"}, \code{"less"} or \code{"greater"}.
#' @return An object of class \code{"htest"}; the statistic is U of \code{x}.
#' @examples
#' mann_whitney_test(c(5, 10, 12, 8, 3), c(2, 6, 10, 12, 9))
#' @export
mann_whitney_test <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  a <- .alt(alternative)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(y)))
  r <- .Call(ec_rank_sum_ties, as.integer(x), as.integer(y), .alt_c(a))
  .htest(r, "U", "Exact Mann-Whitney test with ties", dname, list(alternative = a))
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
#' With \code{p}, multinomial counts: the counts \code{x} against the null
#' probabilities \code{p}. With \code{y}, 2 x k table: \code{x} and \code{y}
#' are its two rows, and the test is exact given the row and column totals
#' (the permutation test with ties).
#'
#' @param x Counts per category, in the natural order.
#' @param p Null probabilities (multinomial counts).
#' @param y Second row of a 2 x k table; \code{x} is the first row.
#' @return An object of class \code{"htest"}.
#' @examples
#' ks_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' ks_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
#' @export
ks_test <- function(x, p = NULL, y = NULL) {
  if (is.null(p) == is.null(y)) stop("give either p (null probabilities) or y (second row of a 2 x k table)")
  dname <- deparse1(substitute(x))
  if (is.null(y)) {
    r <- .Call(ec_ks_1sample, as.integer(x), as.numeric(p))
    .htest(r, "D", "Exact discrete Kolmogorov-Smirnov test, multinomial counts", dname)
  } else {
    r <- .Call(ec_ks_2sample, as.integer(x), as.integer(y))
    .htest(r, "D", "Exact discrete Kolmogorov-Smirnov test, 2 x k table", dname)
  }
}

#' Discrete Cramer-von Mises and Anderson-Darling tests
#'
#' Statistics of Choulakian, Lockhart and Stephens (1994), with the weights
#' \eqn{t_c = (p_c + p_{c+1})/2} (\code{weights = "t"}) or \eqn{p_c}
#' (\code{"p"}). With \code{y}: the Cramer-von Mises test of the 2 x k
#' table with the rows \code{x} and \code{y}, with ties.
#'
#' With \code{method = "lists"}, each state of the chain keeps a list of at
#' most \code{grid} intervals of the partial sum. When the partial sums of
#' each state take at most \code{grid} values, the p-value is exact. Else
#' near values are merged, and the p-value has certified bounds
#' (\code{p.bounds}); \code{p.value} is the upper bound. With
#' \code{method = "grid"}, the partial sums are rounded down to \code{grid}
#' steps: certified bounds of width about
#' \eqn{(k - 2) p \log(1/p) / } \code{grid} for a small p-value \eqn{p}.
#' \code{"auto"} uses the lists while they are exact; when values must be
#' merged, the grid continues from the exact states of the lists. For the
#' same time, \code{"lists"} has narrower bounds than the grid for few
#' categories (\eqn{k \le 6}) and a p-value that is not small, and wider
#' bounds otherwise.
#'
#' @inheritParams ks_test
#' @param stat \code{"cvm"} or \code{"ad"}.
#' @param weights \code{"t"} or \code{"p"}.
#' @param grid Largest number of intervals in the list of a state
#'   (\code{"lists"}), or number of grid steps of the statistic
#'   (\code{"grid"}); \code{"auto"} uses both.
#' @param method \code{"auto"}, \code{"lists"} or \code{"grid"}.
#' @return An object of class \code{"htest"}; \code{p.bounds} is present
#'   when the p-value is not exact.
#' @examples
#' cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
#' @export
cvm_test <- function(x, p = NULL, y = NULL, stat = c("cvm", "ad"),
                     weights = c("t", "p"), grid = 2000,
                     method = c("auto", "lists", "grid")) {
  stat <- match.arg(stat)
  weights <- match.arg(weights)
  method <- match.arg(method)
  if (is.null(p) == is.null(y)) stop("give either p (null probabilities) or y (second row of a 2 x k table)")
  dname <- deparse1(substitute(x))
  if (is.null(y)) {
    r <- .Call(ec_cvm_1sample, as.integer(x), as.numeric(p), stat, weights, as.integer(grid), method)
    .htest(r, if (stat == "cvm") "W2" else "A2",
           paste0("Discrete ", if (stat == "cvm") "Cramer-von Mises" else "Anderson-Darling",
                  " test, ", .kind(r)), dname)
  } else {
    if (stat != "cvm") stop("y (2 x k table) is for stat = 'cvm' only")
    r <- .Call(ec_cvm_2sample, as.integer(x), as.integer(y), as.integer(grid), method)
    .htest(r, "W2", paste0("Cramer-von Mises test with ties, 2 x k table, ", .kind(r)), dname)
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
#' @param variant \code{"choulakian"} (default): \eqn{U^2} of Choulakian,
#'   Lockhart and Stephens (1994). \code{"brown"}: Brown's (1994)
#'   \eqn{U_d^2} for grouped data (equations 4 and 5 of Humphreys and
#'   Ruxton 2017). For \code{"brown"} the lists give the exact p-value; the
#'   grid gives only an upper bound, from \eqn{U_d^2 \le U^2 + C_0}
#'   (lower bound 0).
#' @return An object of class \code{"htest"}; \code{p.bounds} is present
#'   when the p-value is not exact.
#' @examples
#' watson_test(c(4, 3, 2, 3, 6, 4, 3), rep(1 / 7, 7))
#' watson_test(c(16, 25, 22, 37), rep(1 / 4, 4), variant = "brown")
#' @export
watson_test <- function(x, p, cells = 1e8, method = c("auto", "lists", "grid"),
                        variant = c("choulakian", "brown")) {
  method <- match.arg(method)
  variant <- match.arg(variant)
  dname <- deparse1(substitute(x))
  r <- .Call(ec_watson_1sample, as.integer(x), as.numeric(p), as.numeric(cells), method, variant)
  .htest(r, if (variant == "brown") "Ud2" else "U2",
         paste0(if (variant == "brown") "Brown's grouped Watson test, " else "Discrete Watson test, ", .kind(r)),
         dname)
}
