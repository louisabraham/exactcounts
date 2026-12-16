outcomes <- function(k, n) {
  if (k == 1) return(matrix(n, 1, 1))
  do.call(rbind, lapply(0:n, function(a) cbind(a, outcomes(k - 1, n - a))))
}
dmult <- function(X, p) apply(X, 1, function(x) dmultinom(x, prob = p))

cases <- list(list(p = c(0.2, 0.3, 0.5), n = 15), list(p = c(0.6, 0.3, 0.1), n = 20),
              list(p = c(0.1, 0.2, 0.3, 0.4), n = 10))
stats <- list(c("chisq", 2 / 3), c("llr", 2 / 3), c("prob", 2 / 3), c("cressie_read", -0.5),
              c("cressie_read", 3))

test_that("p-values match full enumeration", {
  for (cs in cases) for (st in stats) {
    stat <- st[1]; lam <- as.numeric(st[2])
    X <- outcomes(length(cs$p), cs$n)
    Tv <- apply(X, 1, multinomial_statistic, p = cs$p, stat = stat, lambda = lam)
    P <- dmult(X, cs$p)
    for (i in seq(1, nrow(X), length.out = 12)) {
      t <- Tv[i]
      ref <- sum(P[Tv >= t - 1e-8 * max(abs(t), 1)])
      expect_lt(abs(multinomial_pvalue(X[i, ], cs$p, stat, lam) - ref), 1e-12)
      expect_lt(abs(multinomial_pvalue(X[i, ], cs$p, stat, lam, method = "mitm") - ref), 1e-12)
      if (stat != "prob")
        expect_lt(abs(multinomial_pvalue(X[i, ], cs$p, stat, lam, method = "bb") - ref), 1e-12)
    }
  }
})

test_that("cdf, critical value and power match full enumeration", {
  for (cs in cases) for (st in stats) {
    stat <- st[1]; lam <- as.numeric(st[2])
    X <- outcomes(length(cs$p), cs$n)
    Tv <- apply(X, 1, multinomial_statistic, p = cs$p, stat = stat, lambda = lam)
    P <- dmult(X, cs$p)
    q <- seq_along(cs$p) / sum(seq_along(cs$p))
    Q <- dmult(X, q)
    v <- sort(unique(round(Tv, 9)))
    mids <- (v[-1] + v[-length(v)]) / 2
    for (t in mids[seq(1, length(mids), length.out = 5)]) {
      # absolute tolerances: probabilities near 0 or 1 come from 1 - (a sum)
      expect_lt(abs(multinomial_cdf(t, cs$p, cs$n, stat, lam) - sum(P[Tv < t])), 1e-12)
      expect_lt(abs(multinomial_cdf(t, cs$p, cs$n, stat, lam, "mitm") - sum(P[Tv < t])), 1e-12)
      expect_lt(abs(multinomial_power(q, cs$p, cs$n, stat = stat, lambda = lam, t = t) -
                    sum(Q[Tv >= t])), 1e-12)
    }
    for (alpha in c(0.2, 0.05, 0.01)) {
      cv <- multinomial_critical_value(alpha, cs$p, cs$n, stat, lam)
      expect_lte(sum(P[Tv >= cv]), alpha + 1e-12)
    }
  }
})

test_that("rows and meet in the middle agree for k = 6", {
  p <- c(3, 1, 2, 1.5, 0.7, 1.2); x <- c(30, 8, 20, 17, 5, 10)
  for (st in c("chisq", "llr", "prob")) {
    a <- multinomial_pvalue(x, p, st, method = "bypass")
    b <- multinomial_pvalue(x, p, st, method = "mitm")
    expect_lt(abs(a - b), 1e-12)
  }
  expect_equal(multinomial_critical_value(0.05, p, 90, method = "bypass"),
               multinomial_critical_value(0.05, p, 90, method = "mitm"), tolerance = 1e-8)
})

test_that("multinomial_test returns an htest", {
  r <- multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5))
  expect_s3_class(r, "htest")
  expect_equal(r$p.value, multinomial_pvalue(c(3, 9, 8), c(0.2, 0.3, 0.5)))
})

test_that("bad inputs are refused", {
  expect_error(multinomial_pvalue(c(1, 2, 3), c(0.5, 0.5)))
  expect_error(multinomial_pvalue(c(1, -1), c(0.5, 0.5)))
  expect_error(multinomial_pvalue(c(1, 2), c(0.5, 0)))
  expect_error(multinomial_pvalue(c(1, 2), c(0.5, 0.5), stat = "prob", method = "bb"))
})

test_that("expectation brackets non-convex events", {
  for (cs in cases) {
    X <- outcomes(length(cs$p), cs$n)
    P <- dmult(X, cs$p)
    h <- multinomial_outcomes(cs$p, cs$n, 1e-6)
    expect_lt(abs(h$mass - sum(h$prob)), 1e-12)
    expect_gte(h$mass, 1 - 1e-6 - 1e-12)
    key <- function(M) apply(M, 1, paste, collapse = ",")
    outside <- P[!(key(X) %in% key(h$x))]
    if (length(outside)) expect_lte(max(outside), min(h$prob) * (1 + 1e-9))
    fs <- list(function(x) x[1] > max(x[-1]), function(x) mean(x == 0),
               function(x) max(abs(x - cs$n * cs$p) / sqrt(cs$n * cs$p)) >= 1.5)
    for (f in fs) {
      ref <- sum(apply(X, 1, f) * P)
      b <- multinomial_expectation(f, cs$p, cs$n, eps = 1e-8)
      expect_lte(b[[1]], ref + 1e-12)
      expect_gte(b[[2]], ref - 1e-12)
      expect_lte(b[[2]] - b[[1]], 1e-8 + 1e-15)
    }
  }
})

test_that("chain bounds contain the exact p-value", {
  for (cs in cases) for (st in stats) {
    stat <- st[1]; lam <- as.numeric(st[2])
    X <- outcomes(length(cs$p), cs$n)
    for (i in seq(1, nrow(X), length.out = 6)) {
      ex <- multinomial_pvalue(X[i, ], cs$p, stat, lam)
      r <- multinomial_pvalue(X[i, ], cs$p, stat, lam, method = "dp", max_seconds = 0.02)
      b <- attr(r, "p.bounds")
      if (is.null(b)) {  # exact: the chain kept all values of the partial statistic
        expect_lte(abs(as.numeric(r) - ex), 1e-9 * ex + 1e-15)
      } else {
        expect_equal(attr(r, "method"), "dp")
        expect_true(b[["lower"]] <= ex * (1 + 1e-9) + 1e-15)
        expect_true(ex <= b[["upper"]] * (1 + 1e-9) + 1e-15)
        expect_equal(as.numeric(r), b[["upper"]])
      }
    }
  }
})

test_that("auto uses the chain for k = 9, n = 7683 and stays exact when fast", {
  x <- c(1146, 612, 457, 393, 274, 259, 216, 199, 175)
  r <- multinomial_test(x, log10(1 + 1 / (1:9)), max_seconds = 10)
  expect_true(r$p.bounds[["lower"]] > 0.3 && r$p.bounds[["upper"]] < 0.4)
  expect_true(r$p.bounds[["upper"]] - r$p.bounds[["lower"]] < 1e-3)
  expect_equal(r$p.value, r$p.bounds[["upper"]])
  r2 <- multinomial_test(c(3, 9, 8), c(0.2, 0.3, 0.5), max_seconds = 10)
  expect_null(r2$p.bounds)
  expect_error(multinomial_pvalue(c(1, 2), c(0.5, 0.5), max_seconds = -1))
})
