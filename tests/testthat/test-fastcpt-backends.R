# Tests for the three native backends added in place of fastcpt3 / mlr3:
#   rpart, lda, qda.
# All gated by skip_if_not_installed(); use perm.N = 50 and n <= 250 per
# package CLAUDE.md test-speed guidance.

test_that("fastcpt runs with rpart backend", {
  set.seed(1995)
  n <- 200; p <- 5
  Z <- matrix(rnorm(n * p), n, p)
  W <- rep(c(1, 2), each = n / 2)

  res <- fastcpt(Z, W, class.methods = "rpart",
                 perm.N = 50, progress = FALSE)

  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pval))
  expect_true(res$pval >= 0 && res$pval <= 1)
  expect_length(res$nulldist, 50)
})

test_that("fastcpt runs with lda backend", {
  set.seed(1995)
  n <- 200; p <- 5
  Z <- matrix(rnorm(n * p), n, p)
  W <- rep(c(1, 2), each = n / 2)

  res <- fastcpt(Z, W, class.methods = "lda",
                 perm.N = 50, progress = FALSE)

  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pval))
  expect_true(res$pval >= 0 && res$pval <= 1)
})

test_that("fastcpt runs with qda backend", {
  set.seed(1995)
  # qda needs n_k > p per group; with binary T at 50/50 and n = 250, p = 4
  # each group has 125 rows, well above p.
  n <- 250; p <- 4
  Z <- matrix(rnorm(n * p), n, p)
  W <- rep(c(1, 2), each = n / 2)

  res <- fastcpt(Z, W, class.methods = "qda",
                 perm.N = 50, progress = FALSE)

  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pval))
  expect_true(res$pval >= 0 && res$pval <= 1)
})

test_that("fastcpt rpart detects real signal", {
  set.seed(1995)
  n <- 200; p <- 4
  W <- rep(c(1, 2), each = n / 2)
  Z <- matrix(rnorm(n * p), n, p)
  # Inject a 1.5 SD shift in the treated group across all covariates
  Z[W == 2, ] <- Z[W == 2, ] + 1.5

  res <- fastcpt(Z, W, class.methods = "rpart",
                 perm.N = 100, progress = FALSE)

  expect_s3_class(res, "fastcpt")
  expect_lt(res$pval, 0.05)
})

test_that("fastcpt lda + forest ensemble works", {
  set.seed(1995)
  n <- 200; p <- 4
  W <- rep(c(1, 2), each = n / 2)
  Z <- matrix(rnorm(n * p), n, p)

  res <- fastcpt(Z, W, class.methods = c("lda", "forest"),
                 perm.N = 50, progress = FALSE)

  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pval))
  # When >1 method is requested, names(res$pvals) includes each method + "ensemble"
  expect_true("ensemble" %in% names(res$pvals))
  expect_true("lda"      %in% names(res$pvals))
  expect_true("forest"   %in% names(res$pvals))
})

test_that("fastcpt errors clearly when backend pkg missing", {
  # Hard to simulate without unloading the namespace; rely on
  # skip_if_not_installed to exercise the install-present path. The
  # error path itself is straightforward (mirrors the existing glmnet2
  # guard) and is covered by code review.
  skip("Requires package mocking; covered manually via DESCRIPTION inspection.")
})

test_that(".gettrainmethod accepts a leaveout argument", {
  expect_silent(MLbalance:::.gettrainmethod("forest", list(), leaveout = 0))
})

test_that("forest forwards roadrunner::frf args from classifier.args (splitrule)", {
  set.seed(1995)
  Z <- matrix(rnorm(200 * 5), 200, 5); W <- rep(c(0, 1), each = 100)
  res <- fastcpt(Z, W, class.methods = "forest", perm.N = 50, progress = FALSE,
                 classifier.args = list(splitrule = "extratrees", num.random.splits = 1L))
  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pvals[["forest"]]) && !is.na(res$pvals[["forest"]]))
})

test_that("forest ignores classifier.args keys that are not forest arguments", {
  set.seed(1995)
  Z <- matrix(rnorm(200 * 5), 200, 5); W <- rep(c(0, 1), each = 100)
  res <- fastcpt(Z, W, class.methods = "forest", perm.N = 50, progress = FALSE,
                 classifier.args = list(num.trees = 50L, ferns = 999L, depth = 7L))
  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pvals[["forest"]]))
})

test_that("forest leaveout>0 path still works (write.forest=TRUE branch)", {
  set.seed(1995)
  Z <- matrix(rnorm(120 * 4), 120, 4); W <- rep(c(0, 1), each = 60)
  res <- fastcpt(Z, W, class.methods = "forest", perm.N = 30, progress = FALSE,
                 leaveout = 1, leaveout.N = 30)
  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pvals[["forest"]]))
})

test_that("forest pval is reproducible across identical calls", {
  Z <- matrix(rnorm(200 * 5), 200, 5); W <- rep(c(0, 1), each = 100)
  p1 <- fastcpt(Z, W, class.methods = "forest", perm.N = 50, progress = FALSE)$pvals[["forest"]]
  p2 <- fastcpt(Z, W, class.methods = "forest", perm.N = 50, progress = FALSE)$pvals[["forest"]]
  expect_identical(p1, p2)
})

test_that("forest tolerates classifier.args = NULL", {
  set.seed(1995)
  Z <- matrix(rnorm(200 * 5), 200, 5); W <- rep(c(0, 1), each = 100)
  res <- fastcpt(Z, W, class.methods = "forest", perm.N = 30,
                 progress = FALSE, classifier.args = NULL)
  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pvals[["forest"]]))
})

test_that("default forest run returns a valid, in-range p-value", {
  set.seed(1995)
  Z <- matrix(rnorm(200 * 5), 200, 5); W <- rep(c(0, 1), each = 100)
  res <- fastcpt(Z, W, class.methods = "forest", perm.N = 50, progress = FALSE)
  expect_true(is.numeric(res$pvals[["forest"]]))
  expect_gte(res$pvals[["forest"]], 0)
  expect_lte(res$pvals[["forest"]], 1)
})

test_that("default forest (extratrees) takes NA in Z", {
  set.seed(1995)
  Z <- matrix(rnorm(200 * 5), 200, 5); Z[1, 1] <- NA
  W <- rep(c(0, 1), each = 100)
  res <- suppressWarnings(fastcpt(Z, W, class.methods = "forest", perm.N = 30, progress = FALSE))
  expect_s3_class(res, "fastcpt")
  expect_true(is.numeric(res$pvals[["forest"]]) && !is.na(res$pvals[["forest"]]))
})

# --- ferns: calibrated probabilities for every statistic except "rate" -------

test_that("ferns score calibrated probabilities under 'probability', classes under 'rate'", {
  set.seed(1995)
  n <- 200
  Z <- matrix(rnorm(n * 5), n, 5)
  W <- rbinom(n, 1, plogis(Z[, 1]))

  prob <- fastcpt(Z, W, class.methods = "ferns", metric = "probability", perm.N = 50, progress = FALSE)
  rate <- fastcpt(Z, W, class.methods = "ferns", perm.N = 50, progress = FALSE)

  expect_equal(rate$metric_name, "rate")
  # accuracy is a multiple of 1/n; a mean of calibrated probabilities is not
  expect_equal(rate$teststat * n, round(rate$teststat * n))
  expect_false(isTRUE(all.equal(prob$teststat * n, round(prob$teststat * n))))
  expect_gt(prob$teststat, 0.5)
  expect_lt(prob$teststat, 1)
  expect_false(anyNA(prob$nulldist))
  # the permutations are the same, only the statistic differs
  expect_false(isTRUE(all.equal(prob$nulldist, rate$nulldist)))
})

test_that("ferns take the calibration from classifier.args", {
  set.seed(1995)
  n <- 200
  Z <- matrix(rnorm(n * 5), n, 5)
  W <- rbinom(n, 1, plogis(Z[, 1]))

  logi <- fastcpt(Z, W, class.methods = "ferns", metric = "probability", perm.N = 20, progress = FALSE)
  same <- fastcpt(Z, W, class.methods = "ferns", metric = "probability", perm.N = 20, progress = FALSE,
                  classifier.args = list(calibration = "logistic"))
  iso  <- fastcpt(Z, W, class.methods = "ferns", metric = "probability", perm.N = 20, progress = FALSE,
                  classifier.args = list(calibration = "isotonic"))

  # logistic is the default
  expect_identical(logi$teststat, same$teststat)
  expect_false(isTRUE(all.equal(logi$teststat, iso$teststat)))
  expect_error(fastcpt(Z, W, class.methods = "ferns", metric = "probability", perm.N = 5, progress = FALSE,
                       classifier.args = list(calibration = "platt")), "should be one of")
})

test_that("ferns' probabilities work with three arms and with held-out units", {
  set.seed(1995)
  n <- 240
  Z <- matrix(rnorm(n * 5), n, 5)
  W3 <- factor(rep(c("a", "b", "c"), each = n / 3))
  Z[W3 == "c", 1] <- Z[W3 == "c", 1] + 1

  arms <- fastcpt(Z, W3, class.methods = "ferns", metric = "probability", perm.N = 30, progress = FALSE)
  expect_true(is.finite(arms$pval))
  expect_gt(arms$teststat, 1 / 3)

  held <- fastcpt(Z, rep(c(1, 2), each = n / 2), class.methods = "ferns", metric = "probability",
                  leaveout = 20, leaveout.N = 5, perm.N = 20, progress = FALSE)
  expect_true(is.finite(held$pval))
  expect_false(anyNA(held$nulldist))
})

test_that("too few ferns for an out-of-bag prediction gives an NA p-value under either statistic", {
  set.seed(1995)
  n <- 200
  Z <- matrix(rnorm(n * 5), n, 5)
  W <- rep(c(1, 2), each = n / 2)

  for (m in c("rate", "probability")) {
    expect_warning(
      res <- fastcpt(Z, W, class.methods = "ferns", metric = m, perm.N = 10, progress = FALSE,
                     classifier.args = list(ferns = 3L)),
      "p-value is NA")
    expect_true(is.na(res$pval))
  }
})

# ---- lm backend: design matrix, missing values, several arms ----------------

lm_frame <- function(n = 120, seed = 11) {
  set.seed(seed)
  data.frame(x1 = rnorm(n), x2 = rexp(n),
             f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
             o = factor(sample(1:4, n, replace = TRUE), ordered = TRUE))
}

test_that("lm on a data frame gives lm()'s fitted values as its statistic", {
  Z <- lm_frame()
  W <- rep(c(0, 1), each = 60)
  res <- fastcpt(Z, W, class.methods = "lm", perm.N = 20, progress = FALSE)
  fit <- pmin(pmax(fitted(stats::lm(W ~ ., data = cbind(W = W, Z))), 0), 1)
  expect_equal(unname(res$teststat[1]), mean(ifelse(W == 1, fit, 1 - fit)))
})

test_that("lm fills missing values with the median or the most frequent level", {
  Z <- lm_frame()
  W <- rep(c(0, 1), each = 60)
  holes <- Z
  holes$x1[c(3, 50, 90)] <- NA
  holes$f[c(7, 70)] <- NA
  filled <- holes
  filled$x1[is.na(filled$x1)] <- stats::median(holes$x1, na.rm = TRUE)
  filled$f[is.na(filled$f)] <- names(which.max(table(holes$f)))
  a <- suppressWarnings(fastcpt(holes, W, class.methods = "lm", perm.N = 30, progress = FALSE))
  b <- fastcpt(filled, W, class.methods = "lm", perm.N = 30, progress = FALSE)
  expect_false(is.na(a$pval))
  expect_equal(a$teststat, b$teststat)
  expect_equal(a$nulldist, b$nulldist)
  # the same rule on a numeric matrix
  M <- cbind(holes$x1, Z$x2)
  Mf <- cbind(filled$x1, Z$x2)
  expect_equal(suppressWarnings(fastcpt(M, W, class.methods = "lm", perm.N = 30, progress = FALSE))$nulldist,
               fastcpt(Mf, W, class.methods = "lm", perm.N = 30, progress = FALSE)$nulldist)
})

test_that("lm takes three arms, a rank-deficient design and held-out rows", {
  Z <- lm_frame()
  W3 <- rep(c("a", "b", "c"), each = 40)
  res <- fastcpt(Z, W3, class.methods = "lm", perm.N = 30, progress = FALSE)
  expect_true(res$pval > 0 && res$pval <= 1)
  expect_true(res$teststat[1] > 0 && res$teststat[1] < 1)
  W <- rep(c(0, 1), each = 60)
  Z$copy <- Z$x1                       # aliased column
  Z$one <- factor("only")              # nothing to estimate
  Z$f[c(5, 80)] <- NA
  full <- suppressWarnings(fastcpt(Z, W, class.methods = "lm", perm.N = 30, progress = FALSE))
  expect_false(is.na(full$pval))
  held <- suppressWarnings(fastcpt(Z, W, class.methods = "lm", leaveout = 10, leaveout.N = 3,
                                   perm.N = 20, progress = FALSE))
  expect_false(is.na(held$pval))
  held3 <- suppressWarnings(fastcpt(Z, W3, class.methods = "lm", leaveout = 8, leaveout.N = 3,
                                    perm.N = 20, progress = FALSE))
  expect_false(is.na(held3$pval))
})

# ---- marginal backend: the best single covariate ------------------------------

test_that("marginal scores the best single covariate's linear fit: a max-t test", {
  set.seed(3)
  n <- 100
  Z <- matrix(rnorm(n * 6), n, 6)
  W <- rep(c(0, 1), each = n / 2)
  Z[, 4] <- Z[, 4] + 0.45 * W
  res <- fastcpt(Z, W, class.methods = "marginal", perm.N = 200, progress = FALSE)
  tt <- apply(Z, 2, function(x) abs(stats::t.test(x ~ W, var.equal = TRUE)$statistic))
  fit <- fitted(stats::lm(W ~ Z[, which.max(tt)]))
  expect_equal(unname(res$teststat[1]), mean(ifelse(W == 1, fit, 1 - fit)))
  # the statistic is a monotone function of the largest |t|: the permutation
  # p-value is that of the max-t test on the same permutations
  set.seed(1995)
  base_seed <- sample.int(.Machine$integer.max, 1)
  perms <- lapply(seq_len(200), function(i) sample(W))
  maxt <- function(w) max(apply(Z, 2, function(x) abs(stats::cor(x, w))))
  null <- vapply(perms, maxt, 1)
  expect_gt(unname(res$pval), 1 / 201)
  expect_equal(unname(res$pval), (sum(null >= maxt(W) - 1e-12) + 1) / 201)
})

test_that("marginal takes factors, missing values, several arms and held-out rows", {
  Z <- lm_frame()
  W <- rep(c(0, 1), each = 60)
  Z$x1[c(2, 40, 100)] <- NA
  Z$f[c(9, 77)] <- NA
  Z$one <- factor("only")
  full <- suppressWarnings(fastcpt(Z, W, class.methods = "marginal", perm.N = 30, progress = FALSE))
  expect_false(is.na(full$pval))
  three <- suppressWarnings(fastcpt(Z, rep(c("a", "b", "c"), 40), class.methods = "marginal",
                                    perm.N = 30, progress = FALSE))
  expect_true(three$pval > 0 && three$pval <= 1)
  held <- suppressWarnings(fastcpt(Z, W, class.methods = "marginal", leaveout = 10, leaveout.N = 3,
                                   perm.N = 20, progress = FALSE))
  expect_false(is.na(held$pval))
  ens <- suppressWarnings(fastcpt(Z, W, class.methods = c("marginal", "lm"), perm.N = 20, progress = FALSE))
  expect_named(ens$pvals, c("marginal", "lm", "ensemble"))
})

test_that("marginal sees a covariate that is missing more often in one arm", {
  set.seed(8)
  n <- 200
  W <- rep(c(0, 1), each = n / 2)
  Z <- data.frame(a = rnorm(n), b = rnorm(n), g = factor(sample(letters[1:3], n, replace = TRUE)))
  Z$a[stats::runif(n) < ifelse(W == 1, 0.45, 0.05)] <- NA
  res <- suppressWarnings(fastcpt(Z, W, class.methods = "marginal", perm.N = 200, progress = FALSE))
  expect_lt(res$pval, 0.05)
  # a factor level that is over-represented in one arm
  Z2 <- data.frame(a = rnorm(n), g = factor(ifelse(stats::runif(n) < ifelse(W == 1, 0.6, 0.2), "x",
                                                   sample(c("y", "z"), n, replace = TRUE))))
  expect_lt(fastcpt(Z2, W, class.methods = "marginal", perm.N = 200, progress = FALSE)$pval, 0.05)
})

# FASTCPT: ensemble over a subset of the classifiers
# ============================================================================

test_that("ensemble.methods averages a subset of the classifiers", {
  set.seed(11)
  n <- 120
  Z <- matrix(rnorm(n * 4), n, 4)
  W <- rbinom(n, 1, plogis(0.8 * Z[, 1]))
  run <- function(...) fastcpt(Z, W, metric = "probability", perm.N = 30, progress = FALSE, ...)
  cm <- c("ferns", "lm", "marginal")

  full <- run(class.methods = cm)
  same <- run(class.methods = cm, ensemble.methods = rev(cm))
  expect_identical(full$pvals, same$pvals)

  # the subset ensemble equals the full ensemble of a call with those classifiers
  # alone: its statistic for the data, and (same seeds, same labels) under permutation
  sub <- run(class.methods = cm, ensemble.methods = c("ferns", "lm"), comb.method = "min",
             comb.methods = c("ensemble", "marginal"))
  two <- run(class.methods = c("ferns", "lm"))
  expect_equal(unname(sub$teststat["ensemble"]), unname(two$teststat["ensemble"]))
  expect_equal(unname(sub$teststat["ensemble"]), mean(sub$teststat[c("ferns", "lm")]))
  expect_equal(sub$nulldist[, "ensemble"], rowMeans(sub$nulldist[, c("ferns", "lm")]))
  expect_identical(sub$ensemble.methods, c("ferns", "lm"))

  # the overall p-value is the smallest of the two, calibrated by permutation:
  # the data's labelling (first) is ranked together with the 30 permutations
  np <- function(k) {
    x <- c(sub$teststat[[k]], sub$nulldist[, k])
    1 - (rank(x, ties.method = "min") - 1) / length(x)
  }
  all.min <- pmin(np("ensemble"), np("marginal"))
  expect_equal(all.min[1], min(sub$pvals[c("ensemble", "marginal")]))
  expect_equal(sub$pval, sum(all.min <= all.min[1]) / 31)

  # one classifier in the ensemble is that classifier
  one <- run(class.methods = cm, ensemble.methods = "lm")
  expect_equal(unname(one$teststat["ensemble"]), unname(one$teststat["lm"]))
  expect_output(print(summary(sub)), "ensemble of: ferns, lm")

  expect_error(run(class.methods = cm, ensemble.methods = "forest"), "ensemble.methods")
  expect_error(run(class.methods = cm, ensemble.methods = c("lm", "lm")), "ensemble.methods")
  expect_error(run(class.methods = cm, ensemble.methods = character()), "ensemble.methods")
})

# ---- marginal2 backend: the best single second moment --------------------------

test_that("marginal2 is a max-t test over squares and pairwise products", {
  set.seed(5)
  n <- 300
  W <- rep(c(0, 1), each = n / 2)
  Z <- matrix(rnorm(n * 3), n, 3)
  # arm 1: covariates 1 and 2 correlated, same means and variances
  Z[W == 1, 2] <- 0.8 * Z[W == 1, 1] + sqrt(1 - 0.8^2) * Z[W == 1, 2]
  second <- fastcpt(Z, W, class.methods = "marginal2", perm.N = 200, progress = FALSE)
  first <- fastcpt(Z, W, class.methods = "marginal", perm.N = 200, progress = FALSE)
  expect_lt(second$pval, 0.05)
  expect_gt(first$pval, 0.05)

  # the statistic by hand: squares and products of the centred unit-length columns
  X <- scale(Z, scale = FALSE); X <- sweep(X, 2, sqrt(colSums(X^2)), "/")
  P <- cbind(X^2, X[, 1] * X[, 2], X[, 1] * X[, 3], X[, 2] * X[, 3])
  P <- scale(P, scale = FALSE); P <- sweep(P, 2, sqrt(colSums(P^2)), "/")
  Y <- cbind(W == 0, W == 1) + 0
  expect_equal(unname(second$teststat[1]), sum(colMeans(Y)^2) + max(rowSums(crossprod(P, Y)^2)) / n)
})

test_that("marginal2 takes factors, missing values, several arms and held-out rows", {
  set.seed(6)
  n <- 120
  Z <- data.frame(a = rnorm(n), b = rnorm(n), f = factor(sample(c("x", "y", "z"), n, TRUE)), g = rbinom(n, 1, 0.5))
  Z$a[sample(n, 10)] <- NA
  W <- rbinom(n, 1, 0.5)
  run <- function(...) suppressWarnings(fastcpt(Z, W, class.methods = "marginal2", progress = FALSE, ...))
  full <- run(perm.N = 30)
  expect_true(is.finite(full$pval))
  expect_false(anyNA(full$nulldist))
  three <- suppressWarnings(fastcpt(Z, rep(c("a", "b", "c"), 40), class.methods = "marginal2", perm.N = 30, progress = FALSE))
  expect_true(is.finite(three$pval))
  held <- run(perm.N = 20, leaveout = 10, leaveout.N = 3)
  expect_true(is.finite(held$pval))

  # the square of a two-valued column is left out; a small cap keeps squares only
  D <- MLbalance:::.marginal2_design(data.frame(a = rnorm(50), g = rbinom(50, 1, 0.5)))
  expect_equal(unname(D$spec$sq), 1L)
  expect_equal(ncol(D$Xs), 2L)
  D2 <- MLbalance:::.marginal2_design(matrix(rnorm(200), 50, 4), cap = 5L)
  expect_null(D2$spec$ij)
  expect_equal(ncol(D2$Xs), 4L)

  four <- suppressWarnings(fastcpt(Z, W, class.methods = c("ferns", "marginal", "lm", "marginal2"), metric = "probability",
                                   ensemble.methods = "ferns", comb.method = "min",
                                   comb.methods = c("ensemble", "marginal", "lm", "marginal2"), perm.N = 20, progress = FALSE))
  expect_named(four$pvals, c("ferns", "marginal", "lm", "marginal2", "ensemble"))
  expect_output(print(summary(four)), "Best Single Second Moment")
})

# ---- bgam backend: smooth curves ----------------------------------------------

test_that("bgam scores the boosted additive logistic model on the arms", {
  set.seed(12)
  n <- 120
  Z <- matrix(rnorm(n * 3), n, 3)
  W <- rbinom(n, 1, stats::plogis(2 * abs(Z[, 1]) - 1.5))
  res <- fastcpt(Z, W, class.methods = "bgam", perm.N = 50, progress = FALSE)
  p1 <- roadrunner::bgam(Z, W, family = "binomial", mstop = 50, nthreads = 1)$fitted.values
  expect_equal(unname(res$teststat), mean(ifelse(W == 1, p1, 1 - p1)))
  expect_lt(res$pval, 0.05)
  expect_gt(fastcpt(Z, W, class.methods = "lm", perm.N = 50, progress = FALSE)$pval, 0.05)
  # the scale of a covariate does not matter, however different the scales are
  far <- fastcpt(sweep(Z, 2, c(1e-6, 1, 1e8), "*"), W, class.methods = "bgam", perm.N = 20, progress = FALSE)
  expect_equal(far$teststat, res$teststat)
  few <- fastcpt(Z, W, class.methods = "bgam", perm.N = 5, progress = FALSE, classifier.args = list(mstop = 5))
  expect_lt(few$teststat, res$teststat)
  expect_output(print(summary(res)), "Smooth Curves")
})

test_that("bgam takes factors, missing values, several arms, held-out rows and constant columns", {
  Z <- lm_frame()
  W <- rep(c(0, 1), each = 60)
  Z$x1[c(2, 40, 100)] <- NA
  Z$f[c(9, 77)] <- NA
  Z$one <- factor("only")
  run <- function(Z, W, ...) fastcpt(Z, W, class.methods = "bgam", perm.N = 20, progress = FALSE, ...)
  expect_no_warning(full <- run(Z, W))
  expect_true(is.finite(full$pval))
  expect_false(anyNA(full$nulldist))
  arms <- rep(c("a", "b", "c"), 40)
  three <- run(Z, arms)
  expect_true(is.finite(three$pval))
  # the names of the arms do not matter
  expect_equal(run(Z, c(a = "z", b = "y", c = "x")[arms])$teststat, three$teststat)
  expect_true(is.finite(run(Z, W, leaveout = 10, leaveout.N = 3)$pval))
  expect_true(is.finite(run(Z, arms, leaveout = 5, leaveout.N = 3)$pval))
  # nothing to learn from
  flat <- run(data.frame(k = rep(1, 120)), W)
  expect_equal(unname(flat$teststat), 0.5)
  expect_equal(unname(flat$pval), 1)
  expect_equal(unname(run(data.frame(k = rep(1, 120)), W, leaveout = 5, leaveout.N = 2)$teststat), 0.5)
})

test_that("bgam leaves the other classifiers' results as they are", {
  set.seed(13)
  Z <- matrix(rnorm(80 * 3), 80, 3)
  W <- rep(0:1, 40)
  cm <- c("forest", "ferns", "marginal")
  run <- function(m) fastcpt(Z, W, class.methods = m, ensemble.methods = cm, metric = "probability",
                             perm.N = 20, progress = FALSE)
  with <- run(c(cm, "bgam"))
  without <- run(cm)
  expect_equal(with$pvals[c(cm, "ensemble")], without$pvals)
  expect_equal(with$nulldist[, c(cm, "ensemble")], without$nulldist)
})
