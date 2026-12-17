#' @useDynLib ExactCounts, .registration = TRUE
NULL

.stats <- c("chisq", "llr", "cressie_read", "prob")

# the names of the methods (as in the paper) -> those of the C++ core
.methods <- c(auto = "auto", bypass = "rows", mitm = "mitm", dp = "chain")

.probs <- function(p, name = "p") {
  p <- as.numeric(p)
  if (length(p) < 2L) stop(name, " must have at least 2 categories")
  p
}

#' Statistic of a multinomial test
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

#' P-value of a multinomial test
#'
#' \eqn{P(T(X) \ge T(x))} for \eqn{X \sim \mathrm{Mult}(n, p)}, \eqn{n =
#' \sum x}. Outcomes whose statistic equals \eqn{T(x)} up to \code{rtol *
#' max(|T(x)|, 1)} count as extreme. The exact methods sum binomial
#' probabilities, one per row of the lattice of outcomes, at a cost of order
#' \eqn{n^{(k-2)/2}} operations at a fixed level ("bypass"), or split the
#' categories into two groups and merge sorted lists, at a cost of order
#' \eqn{n^{\lceil k/2 \rceil/2} \log n} ("mitm", meet in the middle). For
#' large \eqn{n}, "dp" is dynamic programming over the categories whose state is
#' the cumulative count and the partial statistic. It first keeps the
#' values of the partial statistic with no rounding, as long as a state has
#' at most 8192 of them: this ends for \eqn{X^2} with a uniform \code{p},
#' and the p-value is then exact, or has bounds whose width is the
#' probability of the outcomes tied with the observed statistic. Else the
#' partial statistic is in G bins: certified bounds. Each step is direct sums
#' (cost about \eqn{k n G}) or one FFT (the law as independent Poisson counts
#' conditioned on their sum; cost about \eqn{k \sqrt{n} G \log(n G)}),
#' whichever needs fewer operations; the FFT is faster for large \eqn{n}
#' (from about \eqn{n = 3 \times 10^5} for \eqn{k = 9}), and its rounding error has a
#' certified bound, added to the bounds.
#'
#' @inheritParams multinomial_statistic
#' @param method \code{"auto"} (the last-level bypass for \eqn{k < 5}, meet in the middle
#'   from \eqn{k = 5}; see \code{max_seconds}), \code{"bypass"},
#'   \code{"mitm"}, \code{"dp"} (exact when it can keep all values of
#'   the partial statistic, else certified bounds, refined with larger
#'   grids, from G = 256 bins, until the relative width is at most
#'   \code{tol} or until \code{max_seconds}).
#' @param theta If positive, only "p < theta" is needed: a certified upper
#'   bound on the p-value (Chernoff's inequality for the Poisson
#'   representation, cost O(k n)) is returned if it is below \code{theta};
#'   otherwise the p-value is computed as with \code{theta = 0}. Use it for very small p-values, whose exact value can be costly
#'   for large k.
#' @param rtol Relative tolerance for ties with the observed statistic.
#' @param max_seconds Time limit for \code{"auto"} and \code{"dp"} (0: no
#'   limit). With \code{max_seconds > 0}, \code{"auto"} uses \code{"dp"} if the
#'   predicted time of the exact method is above \code{max_seconds}; else the
#'   exact method has \code{max_seconds / 2}, and if it does not end, the
#'   dynamic programming has the time that is left. With 0, \code{"auto"} is exact.
#' @param tol \code{"dp"} stops when \eqn{p_{upper} - p_{lower} \le}
#'   \code{tol} \eqn{p_{upper}}.
#' @return The p-value. When it is not exact (\code{"dp"} or theta), it is the
#'   upper bound, with the attributes \code{"p.bounds"} = c(lower, upper)
#'   and \code{"method"} (\code{"dp"} or \code{"chernoff"}).
#' @examples
#' multinomial_pvalue(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' multinomial_pvalue(c(3, 9, 8), c(0.2, 0.3, 0.5), stat = "prob")
#' multinomial_pvalue(c(1146, 612, 457, 393, 274, 259, 216, 199, 175),
#'            log10(1 + 1 / (1:9)), method = "dp", max_seconds = 5)
#' @export
multinomial_pvalue <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                               lambda = 2 / 3, method = c("auto", "bypass", "mitm", "dp"),
                               theta = 0, rtol = 1e-8, max_seconds = 0, tol = 1e-3) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  if (!(max_seconds >= 0)) stop("max_seconds must be >= 0")
  if (!(tol > 0)) stop("tol must be > 0")
  r <- .Call(ec_pvalue, .probs(p), as.integer(round(x)), stat, as.numeric(lambda),
             .methods[[method]], as.numeric(theta), as.numeric(rtol), as.numeric(max_seconds),
             as.numeric(tol))
  out <- r[1]
  if (r[5] == 0) {
    attr(out, "p.bounds") <- c(lower = r[6], upper = r[7])
    attr(out, "method") <- c("bypass", "mitm", "dp", "chernoff")[r[8] + 1]
  }
  out
}

#' Multinomial test
#'
#' @inheritParams multinomial_pvalue
#' @return An object of class \code{"htest"}. When the p-value is not exact
#'   (\code{"dp"} or theta), \code{p.value} is the upper bound and \code{p.bounds}
#'   = c(lower, upper) holds the certified bounds.
#' @examples
#' multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
#' multinomial_test(c(1146, 612, 457, 393, 274, 259, 216, 199, 175),
#'          log10(1 + 1 / (1:9)), max_seconds = 5)
#' @export
multinomial_test <- function(x, p, stat = c("chisq", "llr", "cressie_read", "prob"),
                             lambda = 2 / 3, theta = 0,
                             method = c("auto", "bypass", "mitm", "dp"),
                             max_seconds = 0, tol = 1e-3) {
  stat <- match.arg(stat)
  method <- match.arg(method)
  dname <- paste(deparse1(substitute(x)), "and", deparse1(substitute(p)))
  pv <- multinomial_pvalue(x, p, stat, lambda, method = method, theta = theta,
                   max_seconds = max_seconds, tol = tol)
  names_stat <- c(chisq = "X-squared", llr = "G", cressie_read = "CR", prob = "-log P")
  st <- multinomial_statistic(x, p, stat, lambda)
  names(st) <- names_stat[[stat]]
  label <- c(chisq = "Pearson's chi-square", llr = "log-likelihood ratio",
             cressie_read = paste0("Cressie-Read (lambda = ", format(lambda), ")"),
             prob = "probability")
  bounds <- attr(pv, "p.bounds")
  out <- list(statistic = st, p.value = as.numeric(pv),
              method = paste(if (is.null(bounds)) "Exact multinomial test," else
                               "Multinomial test, certified bounds,",
                             label[[stat]], "statistic"),
              data.name = dname)
  if (!is.null(bounds)) out$p.bounds <- bounds
  structure(out, class = "htest")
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
  .Call(ec_cdf, .probs(p), as.integer(n), as.numeric(t), stat, as.numeric(lambda),
        .methods[[method]])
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
  .Call(ec_critical_value, .probs(p), as.integer(n), as.numeric(alpha), stat,
        as.numeric(lambda), .methods[[method]])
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
  .Call(ec_power, .probs(p), .probs(q, "q"), as.integer(n), as.numeric(t), stat,
        as.numeric(lambda), .methods[[method]])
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
  r <- .Call(ec_high_mass, .probs(p), as.integer(n), as.numeric(eps),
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
