# The experimental frf backend. frf is a development package that is not on
# CRAN, so every test here is skipped where it is not installed.

frf_data <- function(n = 200) {
  set.seed(1995)
  Z <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  list(n = n, Z = Z, W = sample(rep(c(0, 1), n / 2)))
}

test_that("frf backend runs, defaults to the OOB rate, and is reproducible", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data()
  res <- fastcpt(d$Z, d$W, class.methods = "frf", perm.N = 40, progress = FALSE)
  expect_s3_class(res, "fastcpt")
  expect_true(res$pval >= 0 && res$pval <= 1)
  expect_length(res$nulldist, 40)
  # the default statistic at leaveout = 0 is the out-of-bag classification
  # rate: a multiple of 1/(2n), since tied rows count half
  expect_true(res$teststat >= 0 && res$teststat <= 1)
  expect_equal(res$teststat * 2 * d$n, round(res$teststat * 2 * d$n))

  again <- fastcpt(d$Z, d$W, class.methods = "frf", perm.N = 40, progress = FALSE)
  expect_identical(again$teststat, res$teststat)
  expect_identical(again$nulldist, res$nulldist)
})

test_that("frf backend grows an extratrees probability forest unless told otherwise", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data()
  run <- function(...) fastcpt(d$Z, d$W, class.methods = "frf", metric = "probability",
                               perm.N = 30, progress = FALSE, ...)
  default <- run()
  asked <- run(classifier.args = list(probability = TRUE, splitrule = "extratrees"))
  votes <- run(classifier.args = list(probability = FALSE))
  gini <- run(classifier.args = list(splitrule = "gini"))
  expect_identical(default$teststat, asked$teststat)
  expect_identical(default$nulldist, asked$nulldist)
  expect_false(identical(default$nulldist, votes$nulldist))
  expect_false(identical(default$nulldist, gini$nulldist))
})

test_that("frf backend uses out-of-bag class probabilities for the probability metric", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data()
  rate <- fastcpt(d$Z, d$W, class.methods = "frf", perm.N = 30, progress = FALSE)
  prob <- fastcpt(d$Z, d$W, class.methods = "frf", metric = "probability", perm.N = 30,
                  progress = FALSE)
  expect_true(prob$teststat > 0 && prob$teststat < 1)
  # probabilities, not 0/1 classes: the mean probability of the true class
  # is not the classification rate
  expect_false(isTRUE(all.equal(prob$teststat, rate$teststat)))
  expect_gt(length(unique(prob$nulldist)), 20)
})

test_that("frf backend detects a clear imbalance", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data()
  W <- as.integer(d$Z[, 1] > 0)
  res <- fastcpt(d$Z, W, class.methods = "frf", perm.N = 50, progress = FALSE)
  expect_lte(res$pval, 0.05)
})

test_that("frf backend takes missing values, factors and three arms", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data(n = 210)
  Zdf <- data.frame(d$Z, g = factor(rep(c("a", "b", "c"), d$n / 3)))
  Zdf[c(3, 40, 77), "x1"] <- NA
  Zdf[c(5, 90), "g"] <- NA
  res <- suppressWarnings(
    fastcpt(Zdf, d$W, class.methods = "frf", perm.N = 30, progress = FALSE))
  expect_true(res$pval >= 0 && res$pval <= 1)

  arms <- sample(rep(1:3, d$n / 3))
  multi <- fastcpt(d$Z, arms, class.methods = "frf", perm.N = 30, progress = FALSE)
  expect_true(multi$pval >= 0 && multi$pval <= 1)
})

test_that("frf backend predicts held-out rows and joins an ensemble", {
  skip_if_not_installed("frf", "0.0.4")
  d <- frf_data()
  held <- fastcpt(d$Z, d$W, class.methods = "frf", leaveout = 0.2, leaveout.N = 5,
                  perm.N = 30, progress = FALSE)
  expect_true(held$pval >= 0 && held$pval <= 1)

  ens <- fastcpt(d$Z, d$W, class.methods = c("frf", "lm"), perm.N = 30, progress = FALSE,
                 classifier.args = list(num.trees = 20))
  expect_setequal(names(ens$pvals), c("frf", "lm", "ensemble"))
})

test_that("frf backend gives the same result in parallel", {
  skip_on_cran()
  skip_if_not_installed("frf", "0.0.4")
  skip_if_not_installed("mirai")
  skip_if(isTRUE(parallel::detectCores() < 3), "needs at least 3 cores")
  # Workers load the installed package, which under devtools::test() may not be
  # the code being tested.
  skip_if_not(testthat::is_checking(), "only meaningful against the installed package")
  d <- frf_data()
  serial <- fastcpt(d$Z, d$W, class.methods = "frf", perm.N = 40, progress = FALSE)
  par <- fastcpt(d$Z, d$W, class.methods = "frf", perm.N = 40, progress = FALSE,
                 parallel = TRUE)
  expect_equal(par$teststat, serial$teststat)
  expect_equal(par$nulldist, serial$nulldist)
})
