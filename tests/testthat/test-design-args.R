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
  skip_if_not_installed("MASS")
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
