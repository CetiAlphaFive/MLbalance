# Design arguments (clusters, blocks, paired) and input handling in fastcpt()
# and balance(): treatment coding, cluster identifier types, unused factor
# levels, and input validation.

# 120 units, 24 clusters of 5 nested in 4 blocks of 30; 3 treated clusters per block
design <- function() {
  set.seed(1995)
  n <- 120
  list(
    n = n,
    Z = matrix(stats::rnorm(n * 4), n, 4),
    clusters = rep(1:24, each = 5),
    blocks = rep(1:4, each = 30),
    W12 = rep(rep(c(1, 2), 12), each = 5)
  )
}

same_test <- function(a, b) {
  identical(a$nulldist, b$nulldist) && identical(a$teststat, b$teststat) &&
    identical(a$pval, b$pval)
}

# ---- clusters + blocks: labels, not factor codes, are permuted --------------

test_that(".permute_treatment keeps factor labels under clusters + blocks", {
  d <- design()
  for (labs in list(c("0", "1"), c("a", "b"), c("2", "1"))) {
    T_orig <- factor(labs[d$W12], levels = labs)
    set.seed(1)
    for (i in 1:20) {
      T_perm <- MLbalance:::.permute_treatment(T_orig, clusters = d$clusters,
                                               blocks = d$blocks)
      expect_false(anyNA(T_perm))
      expect_identical(levels(T_perm), levels(T_orig))
      # arm counts preserved within each block
      expect_identical(as.vector(table(d$blocks, T_perm)),
                       as.vector(table(d$blocks, T_orig)))
      # treatment constant within cluster
      expect_true(all(tapply(as.integer(T_perm), d$clusters,
                             function(x) length(unique(x))) == 1L))
    }
  }
})

test_that("fastcpt clusters + blocks does not depend on treatment coding", {
  d <- design()
  run <- function(W) fastcpt(d$Z, W, perm.N = 30, progress = FALSE,
                             clusters = d$clusters, blocks = d$blocks)
  ref <- run(d$W12)
  expect_true(same_test(ref, run(d$W12 - 1)))            # 0/1
  expect_true(same_test(ref, run(c("a", "b")[d$W12])))   # character labels
})

# ---- cluster identifier types ----------------------------------------------

test_that("factor clusters with unused levels behave like plain cluster IDs", {
  d <- design()
  cl_f <- factor(d$clusters, levels = 1:40)
  expect_silent(MLbalance:::.validate_clusters_treatment(d$W12, cl_f))
  set.seed(1)
  T_perm <- MLbalance:::.permute_treatment(d$W12, clusters = cl_f)
  expect_false(anyNA(T_perm))
  expect_equal(sum(T_perm == 2), sum(d$W12 == 2))

  run <- function(cl) fastcpt(d$Z, d$W12, perm.N = 30, progress = FALSE, clusters = cl)
  expect_true(same_test(run(d$clusters), run(cl_f)))
})

test_that("balance accepts character cluster identifiers", {
  d <- design()
  res <- balance(Y = NULL, W = d$W12 - 1, X = d$Z, perm.N = 30,
                 clusters = paste0("village_", d$clusters),
                 fastcpt.args = list(progress = FALSE))
  expect_s3_class(res, "balance")
  expect_false(is.na(res$balance_test$pval))
  expect_length(res$pscores_real, d$n)
})

# ---- design validation ------------------------------------------------------

test_that("paired + clusters is an error", {
  d <- design()
  expect_error(
    fastcpt(d$Z, rep(c(1, 2), each = d$n / 2), paired = TRUE,
            clusters = d$clusters, perm.N = 30, progress = FALSE),
    "Cannot use both 'paired' and 'clusters'"
  )
})

test_that("clusters that span blocks are an error", {
  d <- design()
  bad_blocks <- rep(1:2, d$n / 2)   # every cluster split across both blocks
  expect_error(
    fastcpt(d$Z, d$W12, clusters = d$clusters, blocks = bad_blocks,
            perm.N = 30, progress = FALSE),
    "contained within a single block"
  )
  expect_error(
    MLbalance:::.validate_clusters_blocks(d$clusters, bad_blocks, d$n, paired = FALSE),
    "contained within a single block"
  )
  # nested clusters pass
  expect_silent(
    MLbalance:::.validate_clusters_blocks(d$clusters, d$blocks, d$n, paired = FALSE)
  )
})

test_that("fastcpt errors when T and Z have different numbers of observations", {
  d <- design()
  expect_error(
    fastcpt(d$Z, rep(c(1, 2), d$n / 4), perm.N = 30, progress = FALSE),
    "same length as the number of rows"
  )
})

# ---- unused treatment levels ------------------------------------------------

test_that("unused factor levels in T are dropped", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  Z <- d$Z
  Z[, 1] <- Z[, 1] + 1.5 * W
  ref <- fastcpt(Z, factor(W), perm.N = 30, progress = FALSE)
  res <- fastcpt(Z, factor(W, levels = 0:2), perm.N = 30, progress = FALSE)
  expect_true(same_test(ref, res))
  expect_gt(res$teststat, 0.5)
})

test_that("balance ignores unused factor levels in W", {
  d <- design()
  W <- factor(c("ctl", "trt")[rep(1:2, each = d$n / 2)], levels = c("aaa", "ctl", "trt"))
  res <- balance(Y = NULL, W = W, X = d$Z, perm.N = 30,
                 fastcpt.args = list(progress = FALSE))
  expect_false(res$multiarm)
  expect_equal(res$control, "ctl")
  expect_equal(res$arms, "trt")
  expect_equal(res$n_control, d$n / 2)
})

# ---- lm backend -------------------------------------------------------------

test_that("lm backend is unaffected by a covariate named y", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  x1 <- d$Z[, 1] + 1.5 * W
  run <- function(Zdf) fastcpt(Zdf, W, class.methods = "lm", perm.N = 30, progress = FALSE)
  named_y <- run(data.frame(y = x1, x = d$Z[, 2]))
  renamed <- run(data.frame(lat = x1, x = d$Z[, 2]))
  expect_equal(named_y$teststat, renamed$teststat)
  expect_equal(named_y$nulldist, renamed$nulldist)
  expect_equal(named_y$pval, renamed$pval)
})

# ---- parallel ---------------------------------------------------------------

test_that("parallel = TRUE surfaces worker errors", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  skip_if(isTRUE(parallel::detectCores() < 3), "needs at least 3 cores")
  set.seed(1995)
  # qda fails when a permutation leaves a rare dummy constant within a group
  Z <- cbind(matrix(stats::rnorm(60 * 4), 60, 4), d = c(1, 1, rep(0, 58)))
  W <- rep(c(0, 1), 30)
  expect_error(
    fastcpt(Z, W, class.methods = "qda", perm.N = 30, progress = FALSE, parallel = TRUE),
    "parallel worker failed"
  )
})

# ---- leaveout, covariate types, seeds ---------------------------------------

test_that("leaveout must leave every arm some training units", {
  d <- design()
  W <- rep(c(0, 1), c(30, 90))
  expect_error(fastcpt(d$Z, W, leaveout = 30, perm.N = 10, progress = FALSE),
               "smaller than the smallest treatment group")
  expect_error(fastcpt(d$Z, W, leaveout = 0.999, perm.N = 10, progress = FALSE),
               "smaller than the smallest treatment group")
  expect_error(fastcpt(d$Z, W, leaveout = -1, perm.N = 10, progress = FALSE),
               "non-negative")
})

test_that("ferns with leaveout > 0 accepts a matrix Z", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  res <- fastcpt(d$Z, W, leaveout = 0.2, leaveout.N = 3, perm.N = 10, progress = FALSE)
  expect_false(is.na(res$pval))
  Zn <- d$Z
  colnames(Zn) <- paste0("x", 1:4)
  res_named <- fastcpt(Zn, W, leaveout = 0.2, leaveout.N = 3, perm.N = 10, progress = FALSE)
  expect_false(is.na(res_named$pval))
})

test_that("logical covariates are accepted", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  Zdf <- data.frame(a = d$Z[, 1], flag = d$Z[, 2] > 0)
  expect_false(is.na(fastcpt(Zdf, W, perm.N = 10, progress = FALSE)$pval))
  expect_false(is.na(fastcpt(d$Z > 0, W, perm.N = 10, progress = FALSE)$pval))
})

test_that("ranger.seed is deprecated", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  expect_warning(
    fastcpt(d$Z, W, class.methods = "forest", perm.N = 10, progress = FALSE, ranger.seed = 1),
    "deprecated"
  )
})

test_that("permutation seeds wrap instead of overflowing", {
  # With this seed the base permutation seed lies within 1000 of the integer maximum
  set.seed(694890)
  skip_if(sample.int(.Machine$integer.max, 1) + 1000 <= .Machine$integer.max,
          "RNG stream differs; seed no longer near the integer maximum")
  Z <- matrix(stats::rnorm(40 * 2), 40, 2)
  W <- rep(c(0, 1), each = 20)
  res <- fastcpt(Z, W, class.methods = "lm", perm.N = 1000, R.seed = 694890, progress = FALSE)
  expect_false(is.na(res$pval))
})

test_that("summary.fastcpt reports the metric that was used", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  expect_output(summary(fastcpt(d$Z, W, perm.N = 10, progress = FALSE)),
                "Metric:\\s+Classification Rate")
  expect_output(summary(fastcpt(d$Z, W, perm.N = 10, progress = FALSE, metric = "mse")),
                "Metric:\\s+Negative Mean Squared Error")
})

# ---- parallel ---------------------------------------------------------------

test_that("parallel = TRUE leaves the user's mirai daemons in place", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  skip_if(isTRUE(parallel::detectCores() < 3), "needs at least 3 cores")
  # Workers load the installed package, which under devtools::test() may not be
  # the code being tested.
  skip_if_not(testthat::is_checking(), "only meaningful against the installed package")
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  mirai::daemons(1)
  on.exit(mirai::daemons(0), add = TRUE)
  res <- fastcpt(d$Z, W, perm.N = 20, progress = FALSE, parallel = TRUE)
  expect_false(is.na(res$pval))
  expect_true(mirai::daemons_set())
  expect_false(mirai::daemons_set(.compute = "fastcpt"))
})

test_that("parallel = TRUE reproduces the serial result", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  skip_if(isTRUE(parallel::detectCores() < 3), "needs at least 3 cores")
  # Workers load the installed package, which under devtools::test() may not be
  # the code being tested.
  skip_if_not(testthat::is_checking(), "only meaningful against the installed package")
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  for (method in c("ferns", "forest")) {
    serial <- fastcpt(d$Z, W, class.methods = method, perm.N = 30, progress = FALSE)
    par <- fastcpt(d$Z, W, class.methods = method, perm.N = 30, progress = FALSE, parallel = TRUE)
    expect_true(same_test(serial, par))
  }
})

# ---- remaining input handling -----------------------------------------------

test_that("a covariate named T does not collide with the treatment", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  Zdf <- data.frame(T = d$Z[, 1] + W, x = d$Z[, 2])
  res <- fastcpt(Zdf, W, leaveout = 0.2, leaveout.N = 3, perm.N = 10, progress = FALSE)
  expect_false(is.na(res$pval))
  expect_false(is.na(fastcpt(Zdf, W, class.methods = "rpart", perm.N = 10, progress = FALSE)$pval))
})

test_that("perm.N and single-valued T give clear errors", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  expect_error(fastcpt(d$Z, W, perm.N = 0, progress = FALSE), "perm.N must be a positive integer")
  expect_error(fastcpt(d$Z, rep(1, d$n), perm.N = 10, progress = FALSE),
               "at least two distinct values")
})

test_that("an NA p-value comes with a warning", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  # one fern leaves some units without an out-of-bag prediction
  expect_warning(
    res <- fastcpt(d$Z, W, class.methods = "ferns", perm.N = 10, progress = FALSE,
                   classifier.args = list(ferns = 1)),
    "p-value is NA"
  )
  expect_true(is.na(res$pval))
})

test_that("the forest gives units without an out-of-bag tree equal shares", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  res <- fastcpt(d$Z, W, class.methods = "forest", perm.N = 10, progress = FALSE,
                 classifier.args = list(num.trees = 2))
  expect_false(is.na(res$pval))
})

test_that("test statistics are named when several classifiers are used", {
  d <- design()
  W <- rep(c(0, 1), each = d$n / 2)
  res <- fastcpt(d$Z, W, class.methods = c("ferns", "lm"), perm.N = 10, progress = FALSE)
  expect_named(res$teststat, c("ferns", "lm", "ensemble"))
  expect_named(res$pvals, c("ferns", "lm", "ensemble"))
})

test_that("an early error does not warn about a missing RNG seed", {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  if (!is.null(old)) rm(".Random.seed", envir = globalenv())
  expect_no_warning(try(fastcpt("not a matrix", 1:2), silent = TRUE))
})

test_that("the fitters' thread count follows the option, else one cached lookup", {
  withr::local_options(fastcpt.num.threads = 3L)
  expect_identical(MLbalance:::.fastcpt_threads(), 3L)
  withr::local_options(fastcpt.num.threads = NULL)
  n <- MLbalance:::.fastcpt_threads()
  expect_identical(n, max(1L, parallel::detectCores() - 1L))
  expect_identical(MLbalance:::.fastcpt_cache$cores, n)
  # the second call reads the cache, not the machine
  local_mocked_bindings(detectCores = function(...) stop("looked up again"), .package = "parallel")
  expect_identical(MLbalance:::.fastcpt_threads(), n)
})

test_that("the forest runs on one thread when the machine reports one core or none", {
  cache <- MLbalance:::.fastcpt_cache
  kept <- cache$cores
  withr::defer(cache$cores <- kept)
  withr::local_options(fastcpt.num.threads = NULL)
  d <- design()
  for (cores in list(1L, NA_integer_)) {
    cache$cores <- NULL
    local_mocked_bindings(detectCores = function(...) cores, .package = "parallel")
    expect_identical(MLbalance:::.fastcpt_threads(), 1L)
    expect_s3_class(fastcpt(d$Z, d$W12, class.methods = "forest", perm.N = 5, progress = FALSE), "fastcpt")
  }
})
