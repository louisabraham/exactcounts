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

test_that("rank_test agrees with wilcox.test exact with ties", {
  x <- c(5, 10, 12, 8, 3); y <- c(2, 6, 10, 12, 9)
  u <- rep(1:5, x); v <- rep(1:5, y)
  w <- suppressWarnings(wilcox.test(u, v, exact = TRUE))
  expect_equal(rank_test(x, y)$p.value, w$p.value, tolerance = 1e-10)
  expect_equal(unname(rank_test(x, y)$statistic), unname(w$statistic))
})

test_that("ks_test two samples agrees with ks.test exact", {
  x <- c(5, 10, 12, 8, 3); y <- c(2, 6, 10, 12, 9)
  u <- rep(1:5, x); v <- rep(1:5, y)
  k <- suppressWarnings(ks.test(u, v, exact = TRUE))
  expect_equal(ks_test(x, y = y)$p.value, k$p.value, tolerance = 1e-10)
})

test_that("bounds are ordered and box probability is a probability", {
  r <- cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5), method = "grid")
  expect_true(r$p.bounds[["lower"]] <= r$p.bounds[["upper"]])
  e <- cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5))
  expect_null(e$p.bounds)
  expect_true(r$p.bounds[["lower"]] <= e$p.value && e$p.value <= r$p.bounds[["upper"]])
  i <- cvm_test(c(12, 20, 25, 18, 5), p = rep(0.2, 5), method = "intervals", grid = 5)
  expect_true(i$p.bounds[["lower"]] <= e$p.value && e$p.value <= i$p.bounds[["upper"]])
  t2 <- cvm_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9))
  g2 <- cvm_test(c(5, 10, 12, 8, 3), y = c(2, 6, 10, 12, 9), method = "grid")
  expect_null(t2$p.bounds)
  expect_true(g2$p.bounds[["lower"]] <= t2$p.value && t2$p.value <= g2$p.bounds[["upper"]])
  b <- box_probability(c(4, 5, 6), 12, p = c(0.3, 0.3, 0.4))
  expect_true(b > 0 && b < 1)
  expect_error(ks_test(c(1, 2, 3)))
})
