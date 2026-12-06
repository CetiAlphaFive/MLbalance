# Input checks and print/summary branches that the other test files do not
# reach: a zero-column X, the multi-arm design and overlap lines, the default
# overlap thresholds in summary(), and the imbalanced interpretation.

test_that("balance() rejects an X with no columns", {
  expect_error(
    balance(Y = NULL, W = rep(c(0, 1), 20), X = matrix(numeric(0), nrow = 40, ncol = 0)),
    "at least one column"
  )
})

test_that("multi-arm print reports blocks and extreme propensity scores", {
  set.seed(1995)
  n <- 150
  X <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  W <- rep(c("a", "b", "c"), n / 3)
  res <- balance(Y = NULL, W = W, X = X, control = "a", perm.N = 20,
                 fastcpt.args = list(progress = FALSE))
  expect_length(res$arms, 2)

  # The fit itself has no blocks and no overlap problem; set the fields the
  # print method reads so its design and warning lines are exercised.
  arm <- res$arms[1]
  res$blocks <- rep(1:3, each = n / 3)
  res$overlap_flag[[arm]] <- TRUE
  res$n_extreme[[arm]] <- 4L
  out <- paste(capture.output(print(res)), collapse = "\n")
  expect_match(out, "Design:  3 blocks", fixed = TRUE)
  expect_match(out, sprintf("[%s vs a] OVERLAP WARNING: 4 extreme propensity scores", arm),
               fixed = TRUE)
})

test_that("summary() falls back to the default overlap thresholds", {
  set.seed(1995)
  n <- 120
  X <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  res <- balance(Y = NULL, W = rep(c(0, 1), n / 2), X = X, perm.N = 20,
                 fastcpt.args = list(progress = FALSE))
  res$overlap.threshold <- NULL
  out <- paste(capture.output(summary(res)), collapse = "\n")
  expect_match(out, "below 0.05 or above 0.95", fixed = TRUE)
})

test_that("summary.fastcpt() reports imbalance when the p-value is at or below alpha", {
  set.seed(1995)
  n <- 200
  Z <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  tr <- as.integer(Z[, 1] > 0)
  res <- fastcpt(Z, tr, class.methods = "lm", perm.N = 50, progress = FALSE)
  expect_lte(res$pval, 0.05)
  out <- paste(capture.output(summary(res)), collapse = "\n")
  expect_match(out, "appear IMBALANCED", fixed = TRUE)
  expect_match(out, "better than chance (p <= 0.05)", fixed = TRUE)
})
