# The lm and lda backends take a short path when the covariates are a plain
# numeric matrix and the test rows are the training rows. These tests run the
# general path: data-frame covariates with a factor column, and held-out rows.

fallback_data <- function(n = 120) {
  set.seed(1995)
  Z <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  list(Z = Z, W = rep(c(0, 1), n / 2),
       Zdf = data.frame(Z, g = factor(rep(c("a", "b", "c"), n / 3))))
}

test_that("lda gives the same result for a matrix and the same columns as a data frame", {
  skip_if_not_installed("MASS")
  d <- fallback_data()
  from_matrix <- fastcpt(d$Z, d$W, class.methods = "lda", perm.N = 30, progress = FALSE)
  from_frame <- fastcpt(as.data.frame(d$Z), d$W, class.methods = "lda", perm.N = 30,
                        progress = FALSE)
  expect_equal(from_frame$teststat, from_matrix$teststat, tolerance = 1e-8)
  expect_equal(from_frame$pval, from_matrix$pval)
})

test_that("lda runs on a data frame with a factor column", {
  skip_if_not_installed("MASS")
  d <- fallback_data()
  res <- fastcpt(d$Zdf, d$W, class.methods = "lda", perm.N = 30, progress = FALSE)
  expect_s3_class(res, "fastcpt")
  expect_true(res$pval >= 0 && res$pval <= 1)
  expect_length(res$nulldist, 30)
})

test_that("lm predicts held-out rows when leaveout > 0", {
  d <- fallback_data()
  res <- fastcpt(d$Z, d$W, class.methods = "lm", leaveout = 0.2, leaveout.N = 5,
                 perm.N = 30, progress = FALSE)
  expect_s3_class(res, "fastcpt")
  expect_true(res$pval >= 0 && res$pval <= 1)

  with_factor <- fastcpt(d$Zdf, d$W, class.methods = "lm", leaveout = 0.2, leaveout.N = 5,
                         perm.N = 30, progress = FALSE)
  expect_true(with_factor$pval >= 0 && with_factor$pval <= 1)
})
