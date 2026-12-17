# The interface: Barnard and Boschloo against SciPy, theta, the checks of the
# inputs, the printed bounds, the time limits and the deprecated names.

test_that("barnard_test and boschloo_test agree with SciPy", {
  # scipy.stats.barnard_exact and boschloo_exact (SciPy 1.18): table (rows of a
  # matrix), alternative, Barnard pooled, Barnard unpooled, Boschloo
  ref <- list(
    list(c(7, 12, 8, 3), "two.sided", 0.06815343273153518, 0.06815343273153518, 0.0682183093231944),
    list(c(7, 12, 8, 3), "less", 0.03407671636576763, 0.03407671636576763, 0.0341091546615972),
    list(c(7, 12, 8, 3), "greater", 1.0, 1.0, 0.9771215347573151),
    list(c(2, 7, 8, 2), "two.sided", 0.01921081542968749, 0.020172119140625, 0.019772281689281208),
    list(c(2, 7, 8, 2), "less", 0.009886140844640604, 0.01012215086943959, 0.009886140844640604),
    list(c(10, 5, 3, 12), "greater", 0.005935791795665663, 0.007004798947647547, 0.0059314332216027915))
  for (r in ref) {
    t <- matrix(r[[1]], 2, byrow = TRUE)
    expect_equal(barnard_test(t, r[[2]])$p.value, r[[3]], tolerance = 1e-9)
    expect_equal(barnard_test(t, r[[2]], pooled = FALSE)$p.value, r[[4]], tolerance = 1e-9)
    expect_equal(boschloo_test(t, r[[2]])$p.value, r[[5]], tolerance = 1e-9)
  }
  b <- barnard_test(matrix(c(7, 12, 8, 3), 2, byrow = TRUE))
  expect_equal(b$algorithm, "bypass")
  expect_match(b$note, "not certified")
  expect_error(barnard_test(matrix(c(2e9, 1, 2e9, 1), 2)), "1e8|integers")
  expect_error(barnard_test(matrix(1:6, 2)), "2 x 2")
})

test_that("one-sided test of Fisher agrees with fisher.test", {
  set.seed(2)
  for (i in 1:40) {
    t <- matrix(sample(0:12, 4, replace = TRUE), 2)
    for (a in c("less", "greater")) {
      r <- table_test(t, alternative = a)
      expect_equal(r$p.value, fisher.test(t, alternative = a)$p.value, tolerance = 1e-12)
      expect_equal(unname(r$statistic), t[1, 1])
    }
  }
  expect_error(table_test(matrix(1:6, 2), alternative = "less"), "2 x 2")
})

test_that("the G-test of a table", {
  t <- matrix(c(3, 1, 2, 0, 4, 1, 2, 1, 5), 3)
  r <- table_test(t, "llr")
  e <- outer(rowSums(t), colSums(t)) / sum(t)
  expect_equal(unname(r$statistic), 2 * sum(ifelse(t > 0, t * log(t / e), 0)), tolerance = 1e-12)
  expect_true(r$exact && r$p.value > 0 && r$p.value < 1)
})

test_that("theta gives a certified upper bound below theta", {
  x <- c(368, 29, 58, 37, 21, 231, 38, 45, 60, 17)
  r <- multinomial_test(x, rep(0.1, 10), "prob", theta = 1e-10)
  expect_true(r$below_theta && !r$exact && r$p.value < 1e-100)
  expect_equal(r$algorithm, "chernoff")
  r2 <- multinomial_test(c(40, 0, 0), rep(1 / 3, 3), theta = 1e-3, method = "bypass")
  expect_true(r2$below_theta && r2$p.value < 1e-3)
})

test_that("the inputs are counts, with one rule for all the tests", {
  p <- c(0.2, 0.3, 0.5)
  for (bad in list(c(2.7, 9, 8), c(NA, 9, 8), c(-1, 9, 8), c(2^31, 9, 8), c(Inf, 9, 8))) {
    expect_error(multinomial_test(bad, p), "integers")
    expect_error(ks_test(bad, p), "integers")
    expect_error(cvm_test(bad, p), "integers")
    expect_error(watson_test(bad, p), "integers")
    expect_error(mann_whitney_test(bad, c(1, 2, 3)), "integers")
    expect_error(table_test(rbind(bad, c(1, 2, 3))), "integers")
  }
  expect_error(mann_whitney_test(c(1.2, 3.4, 5.6), c(2.1, 4.3, 0.5)), "tabulate")
  expect_error(multinomial_test(c(TRUE, FALSE), c(0.5, 0.5)), "numbers")
  expect_equal(multinomial_test(c(3, 9, 8), p)$p.value, multinomial_test(c(3L, 9L, 8L), p)$p.value)
  # y by position is p, which must sum to 1
  x <- c(5, 10, 12, 8, 3); y <- c(2, 6, 10, 12, 9)
  expect_error(ks_test(x, y), "y = ")
  expect_error(cvm_test(x, y), "y = ")
  expect_true(ks_test(x, y = y)$p.value > 0)
  # a table with one row left: p = 1, as in Python
  r <- table_test(matrix(c(3, 1, 2), 1))
  expect_equal(r$p.value, 1)
  expect_equal(r$algorithm, "trivial")
})

test_that("the bounds are printed, with a warning when they are wide", {
  set.seed(4)
  t <- matrix(rmultinom(1, 400, rep(1, 49)), 7)
  expect_warning(r <- table_test(t, max_seconds = 0.5), "certified interval")
  expect_false(r$exact)
  expect_true(r$p.bounds[["lower"]] <= r$p.bounds[["upper"]] && r$p.value == r$p.bounds[["upper"]])
  out <- capture.output(print(r))
  expect_true(any(grepl("certified bounds", out)))
  expect_false(any(grepl("^\\s*Exact", out)))
  e <- table_test(matrix(c(3, 1, 1, 3), 2))
  expect_false(any(grepl("certified bounds", capture.output(print(e)))))
  expect_true(any(grepl("Exact", capture.output(print(e)))))
})

test_that("every test has max_seconds = 60; the time limit and the deprecated names", {
  for (f in list(multinomial_test, table_test, ks_test, cvm_test, watson_test, mann_whitney_test,
                 barnard_test, boschloo_test))
    expect_equal(formals(f)$max_seconds, 60)
  expect_equal(formals(watson_test)$cells, 1e7)
  expect_error(multinomial_test(c(20, 0, rep(10, 18)), rep(1 / 20, 20), method = "mitm",
                                max_seconds = 0.2), "max_seconds")
  r <- multinomial_test(c(20, 0, rep(10, 18)), rep(1 / 20, 20), "llr", max_seconds = 5)
  expect_false(r$exact)
  expect_equal(r$algorithm, "dp")
  x <- c(12, 20, 25, 18, 5); p <- rep(0.2, 5)
  expect_warning(g <- cvm_test(x, p, method = "grid"), "deprecated")
  expect_equal(g$p.value, cvm_test(x, p, method = "binning")$p.value)
  expect_warning(ks_test(x, p, max_seconds = 0), "deprecated")
  expect_error(ks_test(x, p, max_seconds = -1), "max_seconds")
})
