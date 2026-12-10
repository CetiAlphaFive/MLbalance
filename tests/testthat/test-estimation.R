# Propensity model, propensity bounds, block design propensities, and the
# descriptive estimator comparison in balance().

sim <- function(n = 160) {
  set.seed(1995)
  X <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  W <- rep(c(0, 1), n / 2)
  list(n = n, X = X, W = W, Y = 0.5 * W + X[, 1] + stats::rnorm(n))
}
quiet_args <- list(progress = FALSE)

test_that("propensity scores are kept within pscore.bounds", {
  d <- sim()
  res <- balance(Y = NULL, W = d$W, X = d$X, perm.N = 20, fastcpt.args = quiet_args)
  expect_true(all(res$pscores_real >= 0.01 & res$pscores_real <= 0.99))
  expect_equal(res$pscore.bounds, c(0.01, 0.99))
  expect_equal(nrow(res$imp.predictors), 4)

  # Tight bounds move scores (with a warning) but extreme scores are still
  # counted against overlap.threshold on the unbounded scale
  expect_warning(
    tight <- balance(Y = NULL, W = d$W, X = d$X, perm.N = 20, fastcpt.args = quiet_args,
                     pscore.bounds = c(0.499, 0.501), overlap.threshold = c(0.49, 0.51)),
    "bounded to"
  )
  expect_true(all(tight$pscores_real >= 0.499 & tight$pscores_real <= 0.501))
  expect_gt(tight$n_extreme, 0)
  expect_true(tight$overlap_flag)
})

test_that("pscore.bounds and overlap.threshold are validated", {
  d <- sim()
  expect_error(balance(NULL, d$W, d$X, pscore.bounds = c(0, 1)), "strictly inside")
  expect_error(balance(NULL, d$W, d$X, pscore.bounds = c(0.9, 0.1)), "pscore.bounds")
  expect_error(balance(NULL, d$W, d$X, overlap.threshold = 0.05), "overlap.threshold")
  expect_error(balance(NULL, d$W, d$X, overlap.threshold = c(0.95, 0.05)), "overlap.threshold")
})

test_that("with blocks, propensity scores start from the within-block treated share", {
  set.seed(1995)
  n <- 200
  blocks <- rep(1:4, each = 50)
  share <- c(0.2, 0.4, 0.6, 0.8)
  W <- unlist(lapply(share, function(p) sample(rep(c(0, 1), c(50 - 50 * p, 50 * p)))))
  X <- matrix(stats::rnorm(n * 4), n, 4)
  res <- balance(Y = NULL, W = W, X = X, blocks = blocks, perm.N = 20, fastcpt.args = quiet_args)
  expect_equal(as.vector(tapply(res$pscores_real, blocks, mean)), share, tolerance = 0.1)
  # block indicators are not covariates of the propensity model
  expect_equal(nrow(res$imp.predictors), 4)
})

test_that("a single block is accepted", {
  d <- sim()
  res <- balance(Y = d$Y, W = d$W, X = d$X, blocks = rep("only", d$n), perm.N = 20,
                 num.trees = 200, fastcpt.args = quiet_args)
  expect_s3_class(res, "balance")
  expect_false(is.na(res$aipw$estimate))
})

test_that("fastcpt.args cannot override the design, and its alpha is the one used", {
  d <- sim()
  expect_error(balance(NULL, d$W, d$X, fastcpt.args = list(clusters = rep(1:80, each = 2))),
               "fastcpt.args cannot set clusters")
  expect_error(balance(NULL, d$W, d$X, fastcpt.args = list(Z = d$X)),
               "fastcpt.args cannot set Z")
  res <- balance(NULL, d$W, d$X, perm.N = 20, fastcpt.args = list(progress = FALSE, alpha = 0.999))
  expect_equal(res$alpha, 0.999)
  expect_equal(res$balance_test$alpha, 0.999)
  expect_identical(res$passed, unname(res$balance_test$pval > 0.999))
})

test_that("summary compares estimators descriptively", {
  d <- sim()
  res <- balance(Y = d$Y, W = d$W, X = d$X, perm.N = 20, num.trees = 200,
                 fastcpt.args = quiet_args)
  expect_null(res$ate_cov)
  out <- paste(utils::capture.output(summary(res)), collapse = "\n")
  expect_match(out, "ESTIMATOR COMPARISON")
  expect_match(out, "Diff/SE")
  expect_false(grepl("z-stat|p-value|DIVERGENCE", out))

  # A degenerate outcome must not break summary()
  flat <- suppressWarnings(balance(Y = rep(1, d$n), W = d$W, X = d$X, perm.N = 20,
                                   num.trees = 200, fastcpt.args = quiet_args))
  expect_output(summary(flat), "cannot be scaled")
})

test_that("an ensemble balance test prints and plots", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  skip_if_not_installed("distributional")
  d <- sim()
  res <- balance(Y = NULL, W = d$W, X = d$X, perm.N = 20,
                 fastcpt.args = list(progress = FALSE, class.methods = c("ferns", "forest")))
  expect_output(summary(res), "Combined p-value")
  p <- plot(res, which = "null_dist")
  expect_no_error(ggplot2::ggplot_build(p))
})

# ---- remaining input handling and reporting ---------------------------------

test_that("balance validates X, class.method and control", {
  d <- sim()
  expect_error(balance(NULL, d$W, d$X[, 1]), "X must be a matrix or data frame")
  expect_error(balance(NULL, d$W, d$X, class.method = c("ferns", "forest")),
               "class.method must be a single string")
  expect_error(balance(NULL, d$W, d$X, control = c(0, 1)), "control must be a single value")
})

test_that("a factor covariate with missing values keeps every row", {
  d <- sim()
  Xdf <- data.frame(a = d$X[, 1], f = factor(rep(c("u", "v", "w", "x"), d$n / 4)))
  Xdf$a[3] <- NA
  Xdf$f[7] <- NA
  expect_equal(nrow(MLbalance:::.prepare_covariates_for_grf(Xdf)), d$n)
  res <- suppressWarnings(balance(Y = NULL, W = d$W, X = Xdf, perm.N = 20,
                                  class.method = "forest", fastcpt.args = quiet_args))
  expect_length(res$pscores_real, d$n)
})

test_that("overlap problems and alpha are reported without Y", {
  d <- sim()
  res <- suppressWarnings(balance(Y = NULL, W = d$W, X = d$X, perm.N = 20, alpha = 0.001,
                                  overlap.threshold = c(0.499, 0.501), fastcpt.args = quiet_args))
  expect_true(res$overlap_flag)
  expect_output(print(res), "OVERLAP WARNING")
  expect_output(summary(res), "Extreme scores:\\s+[0-9]+ \\(below 0.499 or above 0.501\\)")
  expect_output(summary(res), "Alpha:\\s+0.001")
})

test_that("multi-arm print shows the design", {
  set.seed(1995)
  n <- 150
  clusters <- rep(1:30, each = 5)
  W <- rep(rep(c("a", "b", "c"), 10), each = 5)
  X <- matrix(stats::rnorm(n * 3), n, 3)
  res <- withr::with_options(
    list(MLbalance.verbose = FALSE),
    balance(Y = NULL, W = W, X = X, clusters = clusters, perm.N = 20, fastcpt.args = quiet_args)
  )
  expect_output(print(res), "Design:\\s+30 clusters")
})

test_that("plot.balance validates which", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  d <- sim()
  res <- balance(Y = NULL, W = d$W, X = d$X, perm.N = 20, fastcpt.args = quiet_args)
  expect_error(plot(res, which = "bogus"), "should be one of")
  expect_s3_class(plot(res, which = "null"), "ggplot")
})


test_that("balance() warns about a small arm only when it estimates effects", {
  set.seed(1995)
  n <- 60
  X <- matrix(rnorm(n * 3), n, 3)
  W <- rep(c(1, 0), c(12, 48))
  Y <- W + X[, 1] + rnorm(n)

  w <- character()
  res <- withCallingHandlers(balance(Y = Y, W = W, X = X, perm.N = 30),
                             warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_s3_class(res, "balance")
  expect_equal(sum(grepl("Small sample: the smaller arm has fewer than 20 units (12 units)", w, fixed = TRUE)), 1)

  # no outcome, no estimates, no warning
  w <- character()
  withCallingHandlers(balance(W = W, X = X, perm.N = 30),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("Small sample", w)))

  # 20 in the smaller arm is enough
  W20 <- rep(c(1, 0), c(20, 40))
  w <- character()
  withCallingHandlers(balance(Y = Y, W = W20, X = X, perm.N = 30),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("Small sample", w)))
})
