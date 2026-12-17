# The checks of the inputs and the result object of all the tests. The rules
# are those of the Python package.

.tabulate <- function(name = "x")
  paste0(name, " holds the counts per category, not observations; to test ",
         "observations, tabulate them first (table())")

# x as an integer vector: each value is an integer >= 0 and <= 2^31 - 1
# (3 and 3.0 are accepted; 2.7, NA, NaN, Inf and -1 are not).
.counts <- function(x, name = "x", kmin = 2L) {
  if (is.factor(x) || is.logical(x) || !is.numeric(x))
    stop(name, " must hold numbers; ", .tabulate(name), call. = FALSE)
  x <- as.vector(x)
  if (anyNA(x) || any(!is.finite(x)) || any(x != floor(x)) || any(x < 0) ||
      any(x > .Machine$integer.max))
    stop(name, " must hold integers >= 0 and <= 2^31 - 1; ", .tabulate(name), call. = FALSE)
  if (length(x) < kmin) stop(name, " must have at least ", kmin, " categories", call. = FALSE)
  storage.mode(x) <- "integer"
  x
}

# A table of counts as an integer matrix (the same rule for each cell).
.count_table <- function(table) {
  t <- as.matrix(table)
  if (length(dim(t)) != 2L) stop("table must be a matrix of counts", call. = FALSE)
  v <- .counts(as.vector(t), "table", kmin = 1L)
  matrix(v, nrow(t), ncol(t))
}

# p: finite, >= 0, with a sum of 1 (within 1e-6). normalize = TRUE (the
# multinomial functions): another sum gives a deprecation warning, and p is
# divided by its sum.
.probs <- function(p, name = "p", k = NULL, normalize = FALSE) {
  if (!is.numeric(p)) stop(name, " must be a vector of probabilities", call. = FALSE)
  p <- as.numeric(p)
  if (length(p) < 2L) stop(name, " must have at least 2 categories", call. = FALSE)
  if (!is.null(k) && length(p) != k) stop("x and ", name, " must have the same length", call. = FALSE)
  if (anyNA(p) || any(!is.finite(p)) || any(p < 0))
    stop("all entries of ", name, " must be finite and >= 0", call. = FALSE)
  s <- sum(p)
  if (!(s > 0)) stop(name, " must have a positive sum", call. = FALSE)
  if (abs(s - 1) > 1e-6) {
    if (!normalize)
      stop(name, " must sum to 1 (its sum is ", format(s, digits = 6), "): ", name,
           " holds the null probabilities. For a 2 x k table, give the second row as y = ...",
           call. = FALSE)
    warning(name, " does not sum to 1 (its sum is ", format(s, digits = 6),
            "); it is divided by its sum. From the next version, this is an error.", call. = FALSE)
    p <- p / s
  }
  p
}

# The time limit for the C++ core: > 0, or Inf for no limit. NULL and Inf: no
# limit; 0 (the old value for no limit) gives a deprecation warning.
.max_seconds <- function(v) {
  if (is.null(v)) return(Inf)
  v <- as.numeric(v)
  if (length(v) != 1L || is.na(v)) stop("max_seconds must be > 0 (Inf: no time limit)", call. = FALSE)
  if (v == 0) {
    warning("max_seconds = 0 for no time limit is deprecated; use max_seconds = Inf", call. = FALSE)
    return(Inf)
  }
  if (!(v > 0)) stop("max_seconds must be > 0 (Inf: no time limit)", call. = FALSE)
  v
}

# The new name of a method, with a deprecation warning for the old one.
.method_alias <- function(method, old, new, test) {
  if (identical(method, old)) {
    warning(test, ": method = '", old, "' is deprecated; use method = '", new, "'", call. = FALSE)
    return(new)
  }
  method
}

# A warning when the p-value is not exact and its interval is wider than
# 10 % of p_upper.
.warn_if_wide <- function(test, exact, lo, hi, note) {
  if (isTRUE(exact) || !(hi - lo > 0.1 * hi)) return(invisible())
  msg <- paste0(test, ": the p-value is not exact; it is in the certified interval [",
                format(lo, digits = 4), ", ", format(hi, digits = 4), "]",
                if (nzchar(note)) paste0(" (", note, ")") else "",
                ". p.value is the upper bound, a valid but conservative p-value. ",
                "Increase max_seconds for a narrower interval.")
  warning(structure(class = c("wideIntervalWarning", "warning", "condition"),
                    list(message = msg, call = NULL)))
}

# The result of a test: an object of class c("ectest", "htest").
# r: the list of the C++ core (statistic, p-value, lower, upper, exact, work,
# method, note). kind: the text of the method, after "Exact" or before
# "(certified bounds)".
.result <- function(r, name, kind, dname, test, extra = list()) {
  st <- r[[1]]
  names(st) <- name
  exact <- isTRUE(r[[5]])
  out <- list(statistic = st, p.value = r[[2]],
              method = if (exact) paste("Exact", kind) else paste0(kind, ", certified bounds"),
              data.name = dname, p.bounds = c(lower = r[[3]], upper = r[[4]]),
              exact = exact, algorithm = r[[7]], note = r[[8]])
  if (!isTRUE(extra$below_theta)) .warn_if_wide(test, exact, r[[3]], r[[4]], r[[8]])
  structure(c(out, extra), class = c("ectest", "htest"))
}

#' Print the result of a test of ExactCounts
#'
#' Prints the test as \code{print.htest} does; when the p-value is not exact,
#' also prints its certified bounds and the reason.
#'
#' @param x An object of class \code{"ectest"}.
#' @param digits Number of significant digits.
#' @param ... Passed to \code{print.htest}.
#' @return \code{x}, invisibly.
#' @export
print.ectest <- function(x, digits = getOption("digits"), ...) {
  NextMethod()
  if (!isTRUE(x$exact) && !is.null(x$p.bounds))
    cat("p-value not exact: certified bounds [", format(x$p.bounds[[1]], digits = max(1L, digits - 3L)),
        ", ", format(x$p.bounds[[2]], digits = max(1L, digits - 3L)), "]",
        if (nzchar(x$note)) paste0(" (", x$note, ")") else "", "\n\n", sep = "")
  invisible(x)
}
