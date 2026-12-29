# The forest backend: a roadrunner probability forest of extremely-randomized
# trees.

forest_data <- function(n = 200) {
  set.seed(1995)
  Z <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  list(n = n, Z = Z, W = sample(rep(c(0, 1), n / 2)))
}

test_that("forest backend runs, defaults to the OOB rate, and is reproducible", {
  d <- forest_data()
  res <- fastcpt(d$Z, d$W, class.methods = "forest", perm.N = 40, progress = FALSE)
  expect_s3_class(res, "fastcpt")
  expect_true(res$pval >= 0 && res$pval <= 1)
  expect_length(res$nulldist, 40)
  # the default statistic at leaveout = 0 is the out-of-bag classification
  # rate: a multiple of 1/(2n), since tied rows count half
  expect_true(res$teststat >= 0 && res$teststat <= 1)
  expect_equal(res$teststat * 2 * d$n, round(res$teststat * 2 * d$n))

  again <- fastcpt(d$Z, d$W, class.methods = "forest", perm.N = 40, progress = FALSE)
  expect_identical(again$teststat, res$teststat)
  expect_identical(again$nulldist, res$nulldist)
})

test_that("forest backend grows an extratrees probability forest unless told otherwise", {
  d <- forest_data()
  run <- function(...) fastcpt(d$Z, d$W, class.methods = "forest", metric = "probability",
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

test_that("forest backend uses out-of-bag class probabilities for the probability metric", {
  d <- forest_data()
  rate <- fastcpt(d$Z, d$W, class.methods = "forest", perm.N = 30, progress = FALSE)
  prob <- fastcpt(d$Z, d$W, class.methods = "forest", metric = "probability", perm.N = 30,
                  progress = FALSE)
  expect_true(prob$teststat > 0 && prob$teststat < 1)
  # probabilities, not 0/1 classes: the mean probability of the true class
  # is not the classification rate
  expect_false(isTRUE(all.equal(prob$teststat, rate$teststat)))
  expect_gt(length(unique(prob$nulldist)), 20)
})

test_that("forest backend detects a clear imbalance", {
  d <- forest_data()
  W <- as.integer(d$Z[, 1] > 0)
  res <- fastcpt(d$Z, W, class.methods = "forest", perm.N = 50, progress = FALSE)
  expect_lte(res$pval, 0.05)
})

test_that("forest backend takes missing values, factors and three arms", {
  d <- forest_data(n = 210)
  Zdf <- data.frame(d$Z, g = factor(rep(c("a", "b", "c"), d$n / 3)))
  Zdf[c(3, 40, 77), "x1"] <- NA
  Zdf[c(5, 90), "g"] <- NA
  res <- suppressWarnings(
    fastcpt(Zdf, d$W, class.methods = "forest", perm.N = 30, progress = FALSE))
  expect_true(res$pval >= 0 && res$pval <= 1)

  arms <- sample(rep(1:3, d$n / 3))
  multi <- fastcpt(d$Z, arms, class.methods = "forest", perm.N = 30, progress = FALSE)
  expect_true(multi$pval >= 0 && multi$pval <= 1)
})

test_that("forest backend predicts held-out rows and joins an ensemble", {
  d <- forest_data()
  held <- fastcpt(d$Z, d$W, class.methods = "forest", leaveout = 0.2, leaveout.N = 5,
                  perm.N = 30, progress = FALSE)
  expect_true(held$pval >= 0 && held$pval <= 1)

  ens <- fastcpt(d$Z, d$W, class.methods = c("forest", "lm"), perm.N = 30, progress = FALSE,
                 classifier.args = list(num.trees = 20))
  expect_setequal(names(ens$pvals), c("forest", "lm", "ensemble"))
})

# ---- forest.gini: the same forest with Gini splits ---------------------------

test_that("forest.gini is the forest backend with splitrule = 'gini'", {
  d <- forest_data()
  run <- function(...) fastcpt(d$Z, d$W, metric = "probability", perm.N = 30, progress = FALSE, ...)
  gini <- run(class.methods = "forest.gini")
  expect_named(gini$pvals, "forest.gini")
  same <- run(class.methods = "forest", classifier.args = list(splitrule = "gini"))
  expect_equal(unname(gini$teststat), unname(same$teststat))
  expect_equal(unname(gini$nulldist), unname(same$nulldist))
  expect_false(isTRUE(all.equal(unname(gini$teststat), unname(run(class.methods = "forest")$teststat))))
  # other forest settings reach it; a split rule in classifier.args does not
  fewer <- run(class.methods = "forest.gini", classifier.args = list(num.trees = 20))
  expect_false(isTRUE(all.equal(unname(fewer$teststat), unname(gini$teststat))))
  forced <- run(class.methods = "forest.gini", classifier.args = list(splitrule = "extratrees"))
  expect_equal(unname(forced$teststat), unname(gini$teststat))
})

test_that("forest.gini defaults to the OOB rate alone and joins an ensemble", {
  d <- forest_data()
  alone <- fastcpt(d$Z, d$W, class.methods = "forest.gini", perm.N = 30, progress = FALSE)
  expect_equal(alone$teststat * 2 * d$n, round(alone$teststat * 2 * d$n))
  ens <- fastcpt(d$Z, d$W, class.methods = c("forest", "forest.gini", "lm"), perm.N = 30,
                 progress = FALSE)
  expect_named(ens$pvals, c("forest", "forest.gini", "lm", "ensemble"))
  expect_true(ens$pval > 0 && ens$pval <= 1)
  three <- fastcpt(d$Z, rep(c("a", "b", "c", "d"), d$n / 4), class.methods = c("forest", "forest.gini", "lm"),
                   perm.N = 20, progress = FALSE)
  expect_false(is.na(three$pval))
  expect_output(print(summary(ens)), "Gini")
})

test_that("with two covariates the forests grown together equal those grown one at a time", {
  # roadrunner's default `mtry` changed for few covariates (0.0.0.9101), in
  # frf() and frf_many() alike. An argument that
  # frf_many() lacks (honesty) keeps the one-at-a-time loop.
  d <- forest_data(n = 100)
  run <- function(...) fastcpt(d$Z[, 1:2], d$W, class.methods = "forest", perm.N = 20,
                               progress = FALSE, ...)
  together <- run(metric = "probability")
  single <- run(metric = "probability", classifier.args = list(honesty = FALSE))
  expect_equal(together$teststat, single$teststat)
  expect_equal(together$nulldist, single$nulldist)
  # two covariates drawn per split, not one
  expect_identical(together$nulldist,
                   run(metric = "probability", classifier.args = list(mtry = 2))$nulldist)
})
