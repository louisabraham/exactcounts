# The reference cases shared with the Python package (tools/make_reference_cases.py):
# the same statistic and p-value in both languages.
run_case <- function(case) {
  # [[ ]]: no partial matching (case$p would match case$pvalue)
  f <- get(case[["test"]], envir = asNamespace("ExactCounts"))
  args <- list(max_seconds = Inf)
  first <- if (!is.null(case[["table"]])) list(case[["table"]])
           else if (is.null(case[["p"]])) list(case[["x"]]) else list(case[["x"]], case[["p"]])
  for (key in c("stat", "y", "method", "variant", "pooled"))
    if (!is.null(case[[key]])) args[[key]] <- case[[key]]
  if (!is.null(case[["lam"]])) args$lambda <- case[["lam"]]
  if (!is.null(case[["alternative"]])) args$alternative <- sub("two-sided", "two.sided", case[["alternative"]])
  do.call(f, c(first, args))
}

test_that("the reference cases give the results of the Python package", {
  skip_if_not_installed("jsonlite")
  cases <- jsonlite::fromJSON(test_path("reference_cases.json"), simplifyVector = TRUE,
                              simplifyDataFrame = FALSE, simplifyMatrix = TRUE)
  expect_gte(length(cases), 20)
  for (case in cases) {
    r <- run_case(case)
    label <- paste(case$test, jsonlite::toJSON(case[setdiff(names(case), c("statistic", "pvalue", "exact"))],
                                               auto_unbox = TRUE))
    expect_equal(unname(r$statistic), case$statistic, tolerance = 1e-12, label = label)
    expect_lte(abs(r$p.value - case$pvalue), 1e-10 * case$pvalue + 1e-14)
    expect_equal(r$exact, case$exact, label = label)
  }
})
