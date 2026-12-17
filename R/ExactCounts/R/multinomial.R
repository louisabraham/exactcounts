#' @useDynLib ExactCounts, .registration = TRUE
NULL

.stats <- c("chisq", "llr", "cressie_read", "prob")

#' Statistic of a multinomial test
#'
#' @param x Counts per category (integers >= 0), not observations. To test
#'   observations, tabulate them first (\code{table()}).
#' @param p Null probabilities, with a sum of 1. A category with \code{p = 0}
#'   must have the count 0 (else the p-value is 0).
#' @param stat \code{"chisq"} (Pearson), \code{"llr"} (log-likelihood ratio
#'   G), \code{"cressie_read"} (power divergence with parameter
#'   \code{lambda}) or \code{"prob"} (\eqn{-\log P(X = x)}: the exact
#'   multinomial test, where outcomes less probable than \code{x} are
#'   extreme).
#' @param lambda Parameter of the Cressie-Read statistic (\code{lambda > -1}).
#' @return The value of the statistic.
#' @examples
#' multinomial_statistic(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' @export
multinomial_statistic <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                                  lambda = 2 / 3) {
  stat <- match.arg(stat)
  x <- .counts(x)
  p <- .probs(p, k = length(x), normalize = TRUE)
  n <- sum(x)
  m <- n * p
  if (any(m == 0 & x > 0)) return(Inf)  # a category with p = 0 has a positive count
  pos <- x > 0
  if (stat == "prob")
    return(-(lgamma(n + 1) + sum(x[m > 0] * log(p[m > 0]) - lgamma(x[m > 0] + 1))))
  if (stat == "chisq" || (stat == "cressie_read" && lambda == 1))
    return(sum((x[m > 0] - m[m > 0])^2 / m[m > 0]))
  if (stat == "llr" || (stat == "cressie_read" && lambda == 0))
    return(2 * sum(x[pos] * log(x[pos] / m[pos])))
  if (!(lambda > -1)) stop("cressie_read needs lambda > -1")
  2 / (lambda * (lambda + 1)) * sum(x[pos] * ((x[pos] / m[pos])^lambda - 1))
}

.multinomial_core <- function(x, p, stat, lambda, method, theta, rtol, max_seconds, tol) {
  if (!(tol > 0)) stop("tol must be > 0")
  x <- .counts(x)
  p <- .probs(p, k = length(x), normalize = TRUE)
  r <- .Call(ec_pvalue, p, x, stat, as.numeric(lambda), method, as.numeric(theta),
             as.numeric(rtol), as.numeric(max_seconds), as.numeric(tol))
  names(r) <- c("pvalue", "p_lower", "p_upper", "exact", "method", "note", "grid",
                "below_theta", "outcomes", "evaluations")
  r
}

#' Exact multinomial test
#'
#' Do the counts \code{x} follow the probabilities \code{p}? The p-value is
#' \eqn{P(T(X) \ge T(x))} for \eqn{X \sim \mathrm{Mult}(n, p)}, \eqn{n =
#' \sum x}, with the statistic \eqn{T} of \code{stat}. Outcomes whose
#' statistic equals \eqn{T(x)} up to \code{rtol * max(|T(x)|, 1)} count as
#' extreme.
#'
#' The p-value is exact if the computation ends within \code{max_seconds};
#' else the result has certified bounds \code{p.bounds} = c(lower, upper),
#' \code{exact} is \code{FALSE}, and \code{p.value} is the upper bound, a
#' valid (conservative) p-value.
#'
#' @section Methods:
#' \code{"bypass"} (last-level bypass) sums binomial probabilities, one per
#' row of the lattice of outcomes, at a cost of order \eqn{n^{(k-2)/2}}
#' operations; \code{"mitm"} (meet in the middle) splits the categories into
#' two groups, at a cost of order \eqn{n^{\lceil k/2 \rceil/2} \log n} (at
#' most \eqn{2^{24}} listed points). \code{"dp"} is dynamic programming over
#' the categories: exact when the partial statistic takes few values
#' (\eqn{X^2} with a uniform \code{p}), else certified bounds with the partial
#' statistic in G bins (about \eqn{k n G} operations, refined until the
#' relative width is at most \code{tol}; at most about 1.5 GB of memory, so
#' \eqn{n \le 3.7 \times 10^7}). \code{"auto"} uses \code{"bypass"} for
#' \eqn{k < 5} and \code{"mitm"} from \eqn{k = 5}, with half of
#' \code{max_seconds} when its predicted time fits, and \code{"dp"} with the
#' time that is left. With an explicit exact method, the time limit gives an
#' error. For p-values below about \eqn{10^{-20}}, the cuts of \code{"dp"} put
#' a floor under its upper bound (note "cut"): use \code{theta} or an exact
#' method.
#'
#' @inheritParams multinomial_statistic
#' @param theta If positive, only "p < theta" is needed: a certified upper
#'   bound of the p-value (Chernoff's inequality) is returned if it is below
#'   \code{theta}. Use it for very small p-values.
#' @param method \code{"auto"}, \code{"bypass"}, \code{"mitm"} or
#'   \code{"dp"} (see Methods).
#' @param max_seconds Time limit in seconds (default 60; \code{Inf}: no
#'   limit).
#' @param tol \code{"dp"} refines its bounds until \eqn{p_{upper} - p_{lower}
#'   \le} \code{tol} \eqn{p_{upper}}.
#' @param rtol Relative tolerance for ties with the observed statistic.
#' @return An object of class \code{c("ectest", "htest")} with
#'   \code{statistic}, \code{p.value}, \code{p.bounds} = c(lower, upper),
#'   \code{exact}, \code{algorithm} (the method used, with the names of the
#'   paper: "bypass", "mitm", "dp", "chernoff", "trivial"), \code{note} (why the
#'   p-value is not exact), \code{grid} (bins of the last run of "dp") and
#'   \code{below_theta}.
#' @examples
#' multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5), stat = "prob")
#' multinomial_test(c(1146, 612, 457, 393, 274, 259, 216, 199, 175),
#'                  log10(1 + 1 / (1:9)), max_seconds = 5)
#' @export
multinomial_test <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                             lambda = 2 / 3, theta = 0,
                             method = c("auto", "bypass", "mitm", "dp"),
                             max_seconds = 60, tol = 1e-3, rtol = 1e-8) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(p)))
  ms <- .max_seconds(max_seconds)
  x <- .counts(x)
  p <- .probs(p, k = length(x), normalize = TRUE)
  r <- .multinomial_core(x, p, stat, lambda, method, theta, rtol, ms, tol)
  st <- multinomial_statistic(x, p, stat, lambda)
  names_stat <- c(chisq = "X-squared", llr = "G", cressie_read = "CR", prob = "-log P")
  label <- c(chisq = "Pearson's chi-square", llr = "log-likelihood ratio",
             cressie_read = paste0("Cressie-Read (lambda = ", format(lambda), ")"),
             prob = "probability")
  core <- list(st, r$pvalue, r$p_lower, r$p_upper, r$exact, r$evaluations, r$method, r$note)
  .result(core, names_stat[[stat]],
          paste("multinomial test,", label[[stat]], "statistic"), dname, "multinomial_test",
          list(grid = r$grid, below_theta = r$below_theta))
}

#' P-value of a multinomial test (deprecated)
#'
#' Deprecated: use \code{multinomial_test(...)$p.value}. Kept for one
#' version; it gives a deprecation warning. The default \code{max_seconds =
#' 0} means no time limit.
#'
#' @inheritParams multinomial_test
#' @return The p-value. When it is not exact, it is the upper bound, with the
#'   attributes \code{"p.bounds"} = c(lower, upper) and \code{"method"}.
#' @export
multinomial_pvalue <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                               lambda = 2 / 3, method = c("auto", "bypass", "mitm", "dp"),
                               theta = 0, rtol = 1e-8, max_seconds = 0, tol = 1e-3) {
  .Deprecated("multinomial_test")
  stat <- match.arg(stat)
  method <- match.arg(method)
  if (!(max_seconds >= 0)) stop("max_seconds must be >= 0")
  r <- .multinomial_core(x, p, stat, lambda, method, theta, rtol,
                         if (max_seconds == 0) Inf else max_seconds, tol)
  out <- r$pvalue
  if (!isTRUE(r$exact)) {
    attr(out, "p.bounds") <- c(lower = r$p_lower, upper = r$p_upper)
    attr(out, "method") <- r$method
  }
  out
}

#' Distribution function of a multinomial test statistic
#'
#' @inheritParams multinomial_statistic
#' @param t Threshold.
#' @param n Number of trials.
#' @param method \code{"auto"} (the last-level bypass for \eqn{k < 5}, meet in the middle
#'   from \eqn{k = 5}), \code{"bypass"} or \code{"mitm"}.
#' @return \eqn{P(T(X) < t)} for \eqn{X \sim \mathrm{Mult}(n, p)}.
#' @examples
#' multinomial_cdf(5.99, c(0.2, 0.3, 0.5), 20)
#' @export
multinomial_cdf <- function(t, p, n, stat = c("chisq", "llr", "cressie_read", "prob"),
                            lambda = 2 / 3, method = c("auto", "bypass", "mitm")) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  .Call(ec_cdf, .probs(p, normalize = TRUE), as.integer(n), as.numeric(t), stat,
        as.numeric(lambda), method)
}

#' Critical value of an exact multinomial test
#'
#' @inheritParams multinomial_cdf
#' @param alpha Level.
#' @return The smallest \eqn{t} with \eqn{P(T(X) \ge t) \le \alpha}: the test
#'   that rejects when \eqn{T(x) \ge t} has level \code{alpha}.
#' @examples
#' multinomial_critical_value(0.05, c(0.2, 0.3, 0.5), 20)
#' @export
multinomial_critical_value <- function(alpha, p, n,
                                       stat = c("chisq", "llr", "cressie_read", "prob"),
                                       lambda = 2 / 3,
                                       method = c("auto", "bypass", "mitm")) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  .Call(ec_critical_value, .probs(p, normalize = TRUE), as.integer(n), as.numeric(alpha), stat,
        as.numeric(lambda), method)
}

#' Exact power of a multinomial test
#'
#' @inheritParams multinomial_critical_value
#' @param q Alternative probabilities.
#' @param t Rejection threshold; by default the critical value of level
#'   \code{alpha} under \code{p}.
#' @return \eqn{P_q(T_p(X) \ge t)} for \eqn{X \sim \mathrm{Mult}(n, q)}, with
#'   the statistic computed under the null \code{p}.
#' @examples
#' multinomial_power(c(0.3, 0.3, 0.4), c(0.2, 0.3, 0.5), 50)
#' @export
multinomial_power <- function(q, p, n, alpha = 0.05,
                              stat = c("chisq", "llr", "cressie_read", "prob"),
                              lambda = 2 / 3, t = NULL,
                              method = c("auto", "bypass", "mitm")) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  if (is.null(t)) t <- multinomial_critical_value(alpha, p, n, stat, lambda, method)
  .Call(ec_power, .probs(p, normalize = TRUE), .probs(q, "q", k = length(p), normalize = TRUE),
        as.integer(n), as.numeric(t), stat, as.numeric(lambda), method)
}

#' Most probable outcomes of a multinomial distribution
#'
#' Lists a set \eqn{\{y : P(X = y) > \tau\}} with total mass in
#' \eqn{[1 - \varepsilon, 1 - \varepsilon/2]}, for \eqn{X \sim
#' \mathrm{Mult}(n, p)}. It has order \eqn{(n \log(1/\varepsilon))^{(k-1)/2}}
#' outcomes.
#'
#' @inheritParams multinomial_cdf
#' @param eps Mass left out.
#' @param max_outcomes Error if the set has more outcomes.
#' @return A list with \code{x} (a matrix, one outcome per row), \code{prob}
#'   (their probabilities) and \code{mass} (their total).
#' @examples
#' h <- multinomial_outcomes(c(0.4, 0.35, 0.25), 50, 1e-10)
#' nrow(h$x); h$mass
#' @export
multinomial_outcomes <- function(p, n, eps = 1e-10, max_outcomes = 1e7) {
  r <- .Call(ec_high_mass, .probs(p, normalize = TRUE), as.integer(n), as.numeric(eps),
             as.numeric(max_outcomes))
  names(r) <- c("x", "prob", "mass")
  r
}

#' Expectation of a bounded function of multinomial counts, to within eps
#'
#' For \eqn{X \sim \mathrm{Mult}(n, p)} and any \eqn{f} with \eqn{0 \le f
#' \le 1}, returns bounds \eqn{L \le E f(X) \le U} with \eqn{U - L \le
#' \varepsilon}, by evaluating \eqn{f} on the most probable outcomes only
#' (\code{\link{multinomial_outcomes}}). With \eqn{f} the indicator of an
#' event, this gives its probability; the event need not be of the form
#' \eqn{T \ge t} with \eqn{T} separable and convex.
#'
#' @inheritParams multinomial_outcomes
#' @param f A function of a vector of counts, with values in \eqn{[0, 1]}.
#' @return \code{c(lower, upper)}.
#' @examples
#' # probability that category 1 has the largest count
#' multinomial_expectation(function(x) x[1] > max(x[-1]), c(0.4, 0.35, 0.25), 50)
#' @export
multinomial_expectation <- function(f, p, n, eps = 1e-10, max_outcomes = 1e7) {
  h <- multinomial_outcomes(p, n, eps, max_outcomes)
  v <- as.numeric(apply(h$x, 1, f))
  if (any(!is.finite(v) | v < 0 | v > 1)) stop("f must take values in [0, 1]")
  s <- sum(v * h$prob)
  c(lower = s, upper = s + max(0, 1 - h$mass))
}
