# MLbalance's own copy of the frf forest engine, used for the causal forests.

test_that("balance()$cf is a causal forest with print and predict methods", {
  set.seed(1995)
  n <- 200
  X <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  W <- rep(c(0, 1), n / 2)
  Y <- W + X$x1 + rnorm(n)
  b <- suppressWarnings(balance(Y = Y, W = W, X = X, perm.N = 30))
  expect_s3_class(b$cf, "causal_frf")
  expect_output(print(b$cf), "causal forest")
  oob <- predict(b$cf)
  expect_s3_class(oob, "data.frame")
  expect_equal(nrow(oob), n)
  expect_true(all(is.finite(oob$predictions)))
  new <- predict(b$cf, as.matrix(X)[1:5, ])
  expect_equal(nrow(new), 5)
})

test_that("the causal forest is reproducible and does not depend on threads", {
  set.seed(1995)
  n <- 200
  X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  W <- rep(c(0, 1), n / 2)
  Y <- W + X[, 1] + rnorm(n)
  fit <- function(threads) MLbalance:::.causal_forest(
    X = X, Y = Y, W = W, W.hat = rep(0.5, n), Y.hat = rep(mean(Y), n),
    seed = 1995, num.trees = 200, num.threads = threads)
  one <- fit(1)
  expect_identical(fit(1)$predictions, one$predictions)
  expect_identical(fit(2)$predictions, one$predictions)
  ate <- MLbalance:::.average_treatment_effect(one, "all")
  expect_named(ate, c("estimate", "std.err"))
  expect_named(MLbalance:::.average_treatment_effect(one, "overlap"), c("estimate", "std.err"))
})

test_that("the engine copy defines no method for roadrunner's forest class", {
  # roadrunner's forests have class "frf". A method for that class at the top
  # level of MLbalance's namespace would be found before roadrunner's own
  # whenever MLbalance calls a generic on one of them.
  top <- ls(asNamespace("MLbalance"), all.names = TRUE)
  expect_length(grep("[.]frf$", setdiff(top, ".frf")), 0)
  expect_identical(
    environmentName(environment(utils::getS3method("predict", "frf",
                                                   envir = asNamespace("MLbalance")))),
    "roadrunner")
})
