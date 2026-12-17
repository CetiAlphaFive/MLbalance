#' PROBE: Permutation Review Of Balance in Experiments
#'
#' The recommended balance test. \code{probe()} asks one question, whether
#' treatment is related to the covariates, in four ways, and answers with one
#' p-value. Each way is a permutation test of its own:
#' \enumerate{
#'   \item \strong{Forests and ferns}: two random forests and random ferns each
#'     predict treatment from the covariates and their predictions are averaged.
#'     Sensitive to imbalance of any shape, including interactions and nonlinear
#'     patterns.
#'   \item \strong{Best single covariate}: the largest difference between arms
#'     on any one covariate, counting each level of a factor and whether a value
#'     is missing (a permutation max-t test).
#'   \item \strong{Linear model}: treatment regressed on all covariates at once
#'     (a permutation F-test). Sensitive to many small differences that add up.
#'   \item \strong{Variances and covariances}: the single-covariate check on
#'     squares and pairwise products, for arms that differ in spread or in how
#'     covariates move together.
#' }
#' The overall p-value is the smallest of the four, judged against the smallest
#' of the four in each permutation, so looking four times does not raise the
#' false-rejection rate. All four are computed on the same permutations.
#'
#' \code{probe()} is a fixed setup of \code{\link{fastcpt}}, the engine, which
#' stays available for custom setups (other classifiers, statistics or ways of
#' combining them). The equivalent call is
#' \preformatted{fastcpt(X, W,
#'   class.methods = c("forest", "forest.gini", "ferns", "marginal", "lm", "marginal2"),
#'   metric = "probability", ensemble.methods = c("forest", "forest.gini", "ferns"),
#'   comb.methods = c("ensemble", "marginal", "lm", "marginal2"), comb.method = "min")}
#'
#' Missing values in \code{X} are used, not dropped: the forests and ferns take
#' them as they are, the single-covariate check tests whether missingness
#' differs between arms, and the linear model fills them in. Do not impute
#' first; that would hide imbalance in what is missing.
#'
#' @param X The covariates: a data frame or matrix with one row per unit.
#' @param W The treatment, one value per row of \code{X}. Two or more arms.
#' @param perm.N Number of permutations. Default 1000.
#' @param clusters,blocks,paired The design, as in \code{\link{fastcpt}}:
#'   cluster identifiers for cluster-randomized designs, block identifiers for
#'   block-randomized designs, or \code{paired = TRUE} for matched pairs.
#' @param seed Random seed. Default 1995.
#' @param alpha Significance level for the pass/fail verdict. Default 0.05.
#' @param progress Show a progress bar. Default \code{interactive()}.
#'
#' @return An object of class \code{c("probe", "fastcpt")}: the list
#'   \code{\link{fastcpt}} returns, plus \code{views}, the p-values of the four
#'   checks. \code{pval} is the overall p-value. \code{print()}, \code{summary()}
#'   and \code{plot()} work as for \code{fastcpt}.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' X <- data.frame(age = rnorm(150, 40, 10), income = rexp(150),
#'                 region = factor(sample(c("N", "S", "E", "W"), 150, TRUE)))
#' W <- rbinom(150, 1, 0.5)
#' probe(X, W, perm.N = 200)
#' }
#' @seealso \code{\link{fastcpt}} for the engine, \code{\link{balance}} for the
#'   balance test together with effect estimates.
#' @export
probe <- function(X, W, perm.N = 1000, clusters = NULL, blocks = NULL, paired = FALSE,
                  seed = 1995, alpha = 0.05, progress = interactive()) {
    learners <- c("forest", "forest.gini", "ferns")
    views <- c("ensemble", "marginal", "lm", "marginal2")
    # fastcpt() notes that "lm" fills missing values. That is by design here: the
    # single-covariate check tests missingness itself, so no note is needed.
    out <- withCallingHandlers(
        fastcpt(X, W, class.methods = c(learners, "marginal", "lm", "marginal2"),
                metric = "probability", ensemble.methods = learners,
                comb.methods = views, comb.method = "min",
                paired = paired, clusters = clusters, blocks = blocks,
                perm.N = perm.N, R.seed = seed, alpha = alpha, progress = progress),
        warning = function(w) {
            if (grepl("Z has missing values", conditionMessage(w), fixed = TRUE))
                invokeRestart("muffleWarning")
        })
    out$views <- stats::setNames(out$pvals[views], .probe_views)
    class(out) <- c("probe", "fastcpt")
    out
}

# The four checks, in the order of `views` above, as print.probe() names them.
.probe_views <- c("Forests and ferns", "Best single covariate", "Linear model",
                  "Variances and covariances")

#' @rdname probe
#' @param x A \code{probe} object.
#' @param ... Ignored.
#' @export
print.probe <- function(x, ...) {
    alpha <- if (!is.null(x$alpha)) x$alpha else 0.05
    cat("\nPROBE: Permutation Review Of Balance in Experiments\n")
    cat(sprintf("  P-value: %.4f (%s)\n", x$pval,
                if (is.na(x$pval)) "NA" else if (x$pval > alpha) "PASS" else "FAIL"))
    design <- c(if (!is.null(x$clusters)) sprintf("%d clusters", length(unique(x$clusters))),
                if (!is.null(x$blocks)) sprintf("%d blocks", length(unique(x$blocks))))
    if (length(design)) cat(sprintf("  Design:  %s\n", paste(design, collapse = ", ")))
    cat("  The smallest of four checks, each with its own p-value:\n")
    cat(sprintf("    %-27s %.4f\n", names(x$views), x$views), sep = "")
    cat("  Use summary() for details, plot() to visualize.\n\n")
    invisible(x)
}
