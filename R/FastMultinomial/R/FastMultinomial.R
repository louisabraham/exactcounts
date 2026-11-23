#' @useDynLib FastMultinomial, .registration = TRUE
NULL

.stats <- c("chisq", "llr", "cressie_read", "prob")

.probs <- function(p, name = "p") {
  p <- as.numeric(p)
  if (length(p) < 2L) stop(name, " must have at least 2 categories")
  p
}

#' Statistic of a multinomial goodness-of-fit test
#'
#' @param x Observed counts.
#' @param p Null probabilities (normalized to sum to 1).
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
  p <- .probs(p)
  x <- as.numeric(x)
  if (length(x) != length(p)) stop("x and p must have the same length")
  p <- p / sum(p)
  n <- sum(x)
  m <- n * p
  pos <- x > 0
  if (stat == "prob")
    return(-(lgamma(n + 1) + sum(x * log(p) - lgamma(x + 1))))
  if (stat == "chisq" || (stat == "cressie_read" && lambda == 1))
    return(sum((x - m)^2 / m))
  if (stat == "llr" || (stat == "cressie_read" && lambda == 0))
    return(2 * sum(x[pos] * log(x[pos] / m[pos])))
  if (lambda <= -1) stop("cressie_read needs lambda > -1")
  2 / (lambda * (lambda + 1)) * sum(x[pos] * ((x[pos] / m[pos])^lambda - 1))
}

#' Exact p-value of a multinomial goodness-of-fit test
#'
#' \eqn{P(T(X) \ge T(x))} for \eqn{X \sim \mathrm{Mult}(n, p)}, \eqn{n =
#' \sum x}. Outcomes whose statistic equals \eqn{T(x)} up to \code{rtol *
#' max(|T(x)|, 1)} count as extreme. The method sums binomial probabilities,
#' one per row of the lattice of outcomes, at a cost of order
#' \eqn{n^{(k-2)/2}} operations at a fixed level.
#'
#' @inheritParams multinomial_statistic
#' @param method \code{"rows"} (the method of this package) or \code{"bb"}
#'   (the branch and bound of Bejerano, Friedman and Tishby, 2004, for
#'   comparison; not for \code{stat = "prob"}).
#' @param theta If positive, the computation may stop as soon as the p-value
#'   is known to be below \code{theta}; the result is then only a value below
#'   \code{theta}.
#' @param rtol Relative tolerance for ties with the observed statistic.
#' @return The p-value.
#' @examples
#' multinomial_pvalue(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' multinomial_pvalue(c(3, 9, 8), c(0.2, 0.3, 0.5), stat = "prob")
#' @export
multinomial_pvalue <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                               lambda = 2 / 3, method = c("rows", "bb"),
                               theta = 0, rtol = 1e-8) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  r <- .Call(fm_pvalue, .probs(p), as.integer(round(x)), stat, as.numeric(lambda),
             method, as.numeric(theta), as.numeric(rtol))
  r[1]
}

#' Exact multinomial goodness-of-fit test
#'
#' @inheritParams multinomial_pvalue
#' @return An object of class \code{"htest"}.
#' @examples
#' multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' @export
multinomial_test <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                             lambda = 2 / 3, theta = 0) {
  stat <- match.arg(stat)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(p)))
  pv <- multinomial_pvalue(x, p, stat, lambda, "rows", theta)
  names_stat <- c(chisq = "X-squared", llr = "G", cressie_read = "CR", prob = "-log P")
  st <- multinomial_statistic(x, p, stat, lambda)
  names(st) <- names_stat[[stat]]
  label <- c(chisq = "Pearson's chi-square", llr = "log-likelihood ratio",
             cressie_read = paste0("Cressie-Read (lambda = ", format(lambda), ")"),
             prob = "probability")
  structure(list(statistic = st, p.value = pv,
                 method = paste("Exact multinomial test,", label[[stat]], "statistic"),
                 data.name = dname),
            class = "htest")
}

#' Distribution function of a multinomial test statistic
#'
#' @inheritParams multinomial_statistic
#' @param t Threshold.
#' @param n Number of trials.
#' @return \eqn{P(T(X) < t)} for \eqn{X \sim \mathrm{Mult}(n, p)}.
#' @examples
#' multinomial_cdf(5.99, c(0.2, 0.3, 0.5), 20)
#' @export
multinomial_cdf <- function(t, p, n, stat = c("chisq", "llr", "cressie_read", "prob"),
                            lambda = 2 / 3) {
  stat <- match.arg(stat)
  .Call(fm_cdf, .probs(p), as.integer(n), as.numeric(t), stat, as.numeric(lambda))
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
                                       lambda = 2 / 3) {
  stat <- match.arg(stat)
  .Call(fm_critical_value, .probs(p), as.integer(n), as.numeric(alpha), stat,
        as.numeric(lambda))
}

#' Exact power of a multinomial goodness-of-fit test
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
                              lambda = 2 / 3, t = NULL) {
  stat <- match.arg(stat)
  if (is.null(t)) t <- multinomial_critical_value(alpha, p, n, stat, lambda)
  .Call(fm_power, .probs(p), .probs(q, "q"), as.integer(n), as.numeric(t), stat,
        as.numeric(lambda))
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
#' h <- multinomial_high_mass(c(0.4, 0.35, 0.25), 50, 1e-10)
#' nrow(h$x); h$mass
#' @export
multinomial_high_mass <- function(p, n, eps = 1e-10, max_outcomes = 1e7) {
  r <- .Call(fm_high_mass, .probs(p), as.integer(n), as.numeric(eps),
             as.numeric(max_outcomes))
  names(r) <- c("x", "prob", "mass")
  r
}

#' Expectation of a bounded function of multinomial counts, to within eps
#'
#' For \eqn{X \sim \mathrm{Mult}(n, p)} and any \eqn{f} with \eqn{0 \le f
#' \le 1}, returns bounds \eqn{L \le E f(X) \le U} with \eqn{U - L \le
#' \varepsilon}, by evaluating \eqn{f} on the most probable outcomes only
#' (\code{\link{multinomial_high_mass}}). With \eqn{f} the indicator of an
#' event, this gives its probability; the event need not be of the form
#' \eqn{T \ge t} with \eqn{T} separable and convex.
#'
#' @inheritParams multinomial_high_mass
#' @param f A function of a vector of counts, with values in \eqn{[0, 1]}.
#' @return \code{c(lower, upper)}.
#' @examples
#' # probability that category 1 has the largest count
#' multinomial_expectation(function(x) x[1] > max(x[-1]), c(0.4, 0.35, 0.25), 50)
#' @export
multinomial_expectation <- function(f, p, n, eps = 1e-10, max_outcomes = 1e7) {
  h <- multinomial_high_mass(p, n, eps, max_outcomes)
  v <- as.numeric(apply(h$x, 1, f))
  if (any(!is.finite(v) | v < 0 | v > 1)) stop("f must take values in [0, 1]")
  s <- sum(v * h$prob)
  c(lower = s, upper = s + max(0, 1 - h$mass))
}
