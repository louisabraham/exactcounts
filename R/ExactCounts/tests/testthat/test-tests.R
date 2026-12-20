test_that("table_test agrees with fisher.test", {
  set.seed(1)
  for (i in 1:20) {
    r <- sample(2:4, 1); c <- sample(2:4, 1)
    m <- matrix(sample(0:6, r * c, replace = TRUE), r)
    if (any(rowSums(m) == 0) || any(colSums(m) == 0)) next
    expect_equal(table_test(m)$p.value, fisher.test(m)$p.value, tolerance = 1e-7)
  }
  expect_equal(table_test(matrix(c(3, 1, 1, 3), 2))$p.value, 17 / 35, tolerance = 1e-13)
})

test_that("mann_whitney_test agrees with wilcox.test exact with ties", {
  x <- c(5, 10, 12, 8, 3); y <- c(2, 6, 10, 12, 9)
  u <- rep(1:5, x); v <- rep(1:5, y)
  w <- suppressWarnings(wilcox.test(u, v, exact = TRUE))
  expect_equal(mann_whitney_test(x, y)$p.value, w$p.value, tolerance = 1e-10)
  expect_equal(unname(mann_whitney_test(x, y)$statistic), unname(w$statistic))
})

test_that("ks_test of a 2 x k table agrees with ks.test exact", {
  x <- c(5, 10, 12, 8, 3); y <- c(2, 6, 10, 12, 9)
  u <- rep(1:5, x); v <- rep(1:5, y)
  k <- suppressWarnings(ks.test(u, v, exact = TRUE))
  expect_equal(ks_test(x, y = y)$p.value, k$p.value, tolerance = 1e-10)
})

test_that("bounds are ordered and box probability is a probability", {
  r <- cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5), method = "binning")
  expect_true(r$p.bounds[["lower"]] <= r$p.bounds[["upper"]])
  e <- cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
  expect_true(e$exact)
  expect_true(r$p.bounds[["lower"]] <= e$p.value && e$p.value <= r$p.bounds[["upper"]])
  i <- suppressWarnings(cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5), grid = 5))
  expect_true(i$p.bounds[["lower"]] <= e$p.value && e$p.value <= i$p.bounds[["upper"]])
  t2 <- cvm_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
  g2 <- cvm_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9), method = "binning")
  expect_true(t2$exact)
  expect_true(g2$p.bounds[["lower"]] <= t2$p.value && t2$p.value <= g2$p.bounds[["upper"]])
  w <- watson_test(c(8, 2, 4, 6), rep(0.25, 4))
  wg <- suppressWarnings(watson_test(c(8, 2, 4, 6), rep(0.25, 4), cells = 2e6, method = "binning"))
  expect_true(w$exact)
  expect_true(wg$p.bounds[["lower"]] <= w$p.value && w$p.value <= wg$p.bounds[["upper"]])
  expect_false(suppressWarnings(watson_test(c(12, 9, 25, 30, 14, 10), c(0.1, 0.15, 0.2, 0.25, 0.2, 0.1),
                                            cells = 1e4))$exact)
  # Brown's U_d^2: exact by the lists (full enumeration: 0.0927763699680...),
  # upper bound by the grid
  b <- watson_test(c(16, 25, 22, 37), rep(0.25, 4), variant = "brown")
  expect_true(b$exact)
  expect_lt(abs(b$p.value - 0.09277636996808197), 1e-9)
  bg <- suppressWarnings(watson_test(c(16, 25, 22, 37), rep(0.25, 4), cells = 2e6, method = "binning",
                                     variant = "brown"))
  expect_equal(bg$p.bounds[["lower"]], 0)
  expect_true(b$p.value <= bg$p.bounds[["upper"]])
  u <- multinomial_test(c(70, 41, 52, 48, 55, 39, 47, 50), rep(1 / 8, 8), method = "dp")
  expect_true(u$exact)
  expect_lt(abs(u$p.value - multinomial_test(c(70, 41, 52, 48, 55, 39, 47, 50), rep(1 / 8, 8),
                                             method = "mitm", max_seconds = Inf)$p.value), 1e-9)
  expect_error(ks_test(c(1, 2, 3)))
})

test_that("cvm_test with a large n: the grid with the FFT overlaps a smaller grid", {
  # n = 20000, k = 10: the grid of 2048 steps uses one FFT per step (automatic choice)
  p <- rep(0.1, 10)
  x <- rep(2000L, 10)
  x[c(1, 2, 9, 10)] <- x[c(1, 2, 9, 10)] + c(70L, 35L, -35L, -70L)
  big <- cvm_test(x, p, grid = 2048, method = "binning")
  small <- cvm_test(x, p, grid = 256, method = "binning")
  b <- big$p.bounds
  s <- small$p.bounds
  expect_true(b[["lower"]] <= s[["upper"]] && s[["lower"]] <= b[["upper"]])
  expect_true(b[["upper"]] - b[["lower"]] > 0 &&
                b[["upper"]] - b[["lower"]] < s[["upper"]] - s[["lower"]])
})

test_that("mann_whitney_test: max_memory_gb gives certified bounds", {
  x <- c(30, 25, 20, 15, 10, 5, 8, 12)
  y <- c(10, 15, 20, 25, 30, 35, 9, 11)
  ex <- mann_whitney_test(x, y)
  small <- suppressWarnings(mann_whitney_test(x, y, max_memory_gb = 1e-6))
  expect_true(ex$exact)
  expect_false(small$exact)
  expect_true(small$p.bounds[[1]] <= ex$p.value && ex$p.value <= small$p.bounds[[2]])
  expect_error(mann_whitney_test(x, y, max_memory_gb = 0), "max_memory_gb")
})
