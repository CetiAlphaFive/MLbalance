probe_data <- function(n = 160, seed = 1) {
  set.seed(seed)
  X <- data.frame(a = rnorm(n), b = rnorm(n), g = factor(sample(letters[1:3], n, TRUE)),
                  d = rbinom(n, 1, 0.4))
  X$a[sample(n, 12)] <- NA
  X$g[sample(n, 8)] <- NA
  list(X = X, W = rbinom(n, 1, 0.5))
}

test_that("probe() is the five-view fastcpt() call", {
  d <- probe_data()
  p <- probe(d$X, d$W, perm.N = 50, progress = FALSE)
  f <- suppressWarnings(fastcpt(d$X, d$W,
    class.methods = c("forest", "forest.gini", "ferns", "marginal", "lm", "bgam", "marginal2"),
    metric = "probability", ensemble.methods = c("forest", "forest.gini", "ferns"),
    comb.methods = c("ensemble", "marginal", "lm", "bgam", "marginal2"), comb.method = "min",
    perm.N = 50, progress = FALSE))
  expect_identical(p$pval, f$pval)
  expect_identical(p$pvals, f$pvals)
  expect_identical(p$teststat, f$teststat)
  expect_equal(p$nulldist, f$nulldist, tolerance = 1e-12)
  expect_s3_class(p, c("probe", "fastcpt"), exact = TRUE)
  expect_identical(unname(p$views), unname(f$pvals[c("ensemble", "marginal", "lm", "bgam", "marginal2")]))
  expect_length(p$views, 5L)
})

test_that("probe() does not advise imputing missing values", {
  d <- probe_data()
  expect_no_warning(probe(d$X, d$W, perm.N = 20, progress = FALSE))
})

test_that("probe() prints its name and the five checks, and summary() and plot() work", {
  d <- probe_data()
  p <- probe(d$X, d$W, perm.N = 20, progress = FALSE)
  out <- capture.output(print(p))
  expect_true(any(grepl("PROBE: Permutation Review Of Balance in Experiments", out, fixed = TRUE)))
  expect_true(all(vapply(names(p$views), function(v) any(grepl(v, out, fixed = TRUE)), TRUE)))
  expect_false(any(grepl("Classification Permutation Test", out, fixed = TRUE)))
  s <- capture.output(summary(p))
  expect_true(any(grepl("PROBE Results", s, fixed = TRUE)))
  expect_false(any(grepl("Classification Permutation Test", s, fixed = TRUE)))
  skip_if_not_installed("ggplot2")
  expect_no_error(plot(p))
})

test_that("probe() takes clustered, blocked, paired and multi-arm designs", {
  d <- probe_data()
  n <- nrow(d$X)
  cl <- rep(1:40, each = 4)
  set.seed(2)
  Wc <- rbinom(40, 1, 0.5)[cl]
  bl <- rep(1:4, each = 40)
  ok <- function(x) is.finite(x$pval) && x$pval > 0 && x$pval <= 1
  expect_true(ok(probe(d$X, Wc, clusters = cl, perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(d$X, d$W, blocks = bl, perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(d$X, Wc, clusters = cl, blocks = bl, perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(d$X, rep(0:1, each = n / 2), paired = TRUE, perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(d$X, sample(c("a", "b", "c"), n, TRUE), perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(as.matrix(d$X[c("a", "b", "d")]), d$W, perm.N = 20, progress = FALSE)))
})

test_that("probe() with clusters tests one row per cluster", {
  set.seed(3)
  cl <- rep(1:30, times = sample(3:8, 30, TRUE))
  n <- length(cl)
  X <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)),
                  region = rep(rnorm(30), table(cl)))
  X$x[1:5] <- NA
  W <- rbinom(30, 1, 0.5)[cl]
  p <- probe(X, W, clusters = cl, perm.N = 20, progress = FALSE)
  expect_equal(nrow(p$cluster.X), 30)
  expect_true(all(c("x", "sd(x)", "missing(x)", "g=a", "region", "units") %in% names(p$cluster.X)))
  expect_false("sd(g=a)" %in% names(p$cluster.X))
  expect_identical(p$clusters, cl)
  expect_true(is.finite(p$pval))
  expect_error(probe(X, replace(W, 1, 1 - W[1]), clusters = cl, perm.N = 20, progress = FALSE),
               "not constant within cluster")
})

test_that("probe() runs on small samples and mixed designs", {
  ok <- function(x) is.finite(x$pval) && x$pval > 0 && x$pval <= 1 && all(is.finite(x$views))
  set.seed(4)
  X <- data.frame(age = rnorm(30), inc = c(NA, rexp(29)), grp = factor(sample(c("a", "b", "c"), 30, TRUE)),
                  ord = factor(sample(1:3, 30, TRUE), ordered = TRUE))
  expect_true(ok(probe(X[1:10, ], rep(0:1, 5), perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(data.frame(x = rnorm(12)), rep(0:1, 6), perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(as.data.frame(matrix(rnorm(30 * 40), 30)), rep(0:1, 15), perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(X[1:20, ], rep(1:3, length.out = 20), perm.N = 20, progress = FALSE)))
  cl <- rep(1:10, each = 3)
  expect_true(ok(probe(X, rep(c("a", "b", "c", "a", "b", "c", "a", "b", "c", "a"), each = 3),
                       clusters = cl, blocks = rep(1:2, each = 15), perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(X, as.vector(replicate(15, sample(0:1))), blocks = rep(1:15, each = 2),
                       perm.N = 20, progress = FALSE)))
  expect_true(ok(probe(X, c(rep(1, 4), rep(0, 26)), perm.N = 20, progress = FALSE)))
})

test_that("probe() takes labelled columns from Stata and SPSS files", {
  skip_if_not_installed("haven")
  set.seed(5)
  X <- data.frame(a = rnorm(60))
  X$b <- haven::labelled(sample(c(1, 2, NA), 60, TRUE), c(yes = 1, no = 2))
  W <- haven::labelled(rep(0:1, 30), c(control = 0, treated = 1))
  expect_true(is.finite(probe(X, W, perm.N = 20, progress = FALSE)$pval))
})

test_that("probe() is a fixed setup: custom classifiers go through fastcpt()", {
  d <- probe_data()
  expect_error(probe(d$X, d$W, class.methods = "lm"), "unused argument")
})

test_that("probe() sees arms that differ along a curve", {
  # same mean, same variance and covariances: only the shape differs
  set.seed(6)
  n <- 200
  X <- as.data.frame(matrix(rnorm(n * 5), n))
  W <- rep(0:1, each = n / 2)
  X$V1[W == 1] <- sample(c(-1, 1), n / 2, TRUE) * sqrt(0.9) + rnorm(n / 2, sd = sqrt(0.1))
  p <- probe(X, W, perm.N = 100, progress = FALSE)
  expect_lt(p$views[["Smooth curves"]], 0.05)
  expect_gt(p$views[["Linear model"]], 0.05)
  expect_lt(p$pval, 0.05)
})
