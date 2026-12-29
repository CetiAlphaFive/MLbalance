#' PROBE: Permutation Review Of Balance in Experiments
#'
#' The recommended balance test. \code{probe()} asks one question, whether
#' treatment is related to the covariates, in five ways, and answers with one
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
#'   \item \strong{Smooth curves}: an additive model with one smooth curve per
#'     covariate. Sensitive to arms that differ along a curve, such as more very
#'     high and very low values in one arm, where averages can agree.
#'   \item \strong{Variances and covariances}: the single-covariate check on
#'     squares and pairwise products, for arms that differ in spread or in how
#'     covariates move together.
#' }
#' The overall p-value is the smallest of the five, judged against the smallest
#' of the five in each permutation, so looking five times does not raise the
#' false-rejection rate. All five are computed on the same permutations.
#'
#' \code{probe()} is a fixed setup of \code{\link{fastcpt}}, the engine, which
#' stays available for custom setups (other classifiers, statistics or ways of
#' combining them). The equivalent call is
#' \preformatted{fastcpt(X, W,
#'   class.methods = c("forest", "forest.gini", "ferns", "marginal", "lm", "bgam", "marginal2"),
#'   metric = "probability", ensemble.methods = c("forest", "forest.gini", "ferns"),
#'   comb.methods = c("ensemble", "marginal", "lm", "bgam", "marginal2"), comb.method = "min")}
#'
#' Missing values in \code{X} are used, not dropped: the forests and ferns take
#' them as they are, the single-covariate and smooth-curves checks also look at
#' whether missingness differs between arms, and the linear model fills them in. Do not impute
#' first; that would hide imbalance in what is missing.
#'
#' With \code{clusters}, treatment is assigned by cluster, so \code{probe()}
#' tests one row per cluster: each covariate's cluster average, its spread
#' within the cluster, the share missing, and the cluster's size when sizes
#' differ. The five checks then compare clusters, and treatment labels are
#' permuted across clusters (within blocks, if \code{blocks} is given). This
#' catches clusters that differ in their averages, in their spread or in their
#' size, and it is not swamped by covariates that are constant within clusters.
#' The cluster rows are returned as \code{cluster.X}.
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
#'   \code{\link{fastcpt}} returns, plus \code{views}, the p-values of the five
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
    views <- c("ensemble", "marginal", "lm", "bgam", "marginal2")
    unit.clusters <- clusters
    if (!is.null(clusters)) {
        # Treatment is assigned by cluster, so test one row per cluster.
        .validate_clusters_blocks(clusters, blocks, NROW(X), paired)
        .validate_clusters_treatment(W, clusters)
        rows <- .probe_cluster_rows(X, W, clusters, blocks)
        X <- rows$X; W <- rows$W; blocks <- rows$blocks; clusters <- NULL
    }
    # fastcpt() notes that "lm" fills missing values. That is by design here: the
    # single-covariate check tests missingness itself, so no note is needed.
    out <- withCallingHandlers(
        fastcpt(X, W, class.methods = c(learners, "marginal", "lm", "bgam", "marginal2"),
                metric = "probability", ensemble.methods = learners,
                comb.methods = views, comb.method = "min",
                paired = paired, clusters = clusters, blocks = blocks,
                perm.N = perm.N, R.seed = seed, alpha = alpha, progress = progress),
        warning = function(w) {
            if (grepl("Z has missing values", conditionMessage(w), fixed = TRUE))
                invokeRestart("muffleWarning")
        })
    if (!is.null(unit.clusters)) {
        out$clusters <- unit.clusters
        out$cluster.X <- X
    }
    out$views <- stats::setNames(out$pvals[views], .probe_views)
    class(out) <- c("probe", "fastcpt")
    out
}

# One row per cluster for a cluster-randomized design: each covariate's cluster
# average, its spread within the cluster (standard deviation, for columns with
# more than two values), the share missing (for columns with missing values),
# and the number of units (when cluster sizes differ). Factors count as one
# indicator per level, ordered factors as their level numbers. Columns that are
# constant across clusters are dropped. Row-level checks would be swamped by any
# covariate that is constant within clusters.
.probe_cluster_rows <- function(X, W, clusters, blocks = NULL) {
    X <- as.data.frame(X)
    cols <- list()
    for (nm in names(X)) {
        v <- X[[nm]]
        if (is.ordered(v)) v <- as.integer(v)
        if (is.character(v) || is.factor(v)) {
            v <- factor(v)
            for (lv in levels(v)) cols[[paste0(nm, "=", lv)]] <- as.numeric(v == lv)
        } else {
            cols[[nm]] <- as.numeric(v)
        }
    }
    cl <- factor(clusters)
    avg <- function(v) as.vector(tapply(v, cl, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)))
    out <- list()
    for (nm in names(cols)) {
        v <- cols[[nm]]
        out[[nm]] <- avg(v)
        if (length(unique(v[!is.na(v)])) > 2L)
            out[[paste0("sd(", nm, ")")]] <- as.vector(tapply(v, cl, function(x) {
                x <- x[!is.na(x)]
                if (length(x) < 2L) NA_real_ else stats::sd(x)
            }))
        if (anyNA(v)) out[[paste0("missing(", nm, ")")]] <- avg(as.numeric(is.na(v)))
    }
    size <- as.vector(table(cl))
    if (length(unique(size)) > 1L) out[["units"]] <- size
    out <- as.data.frame(out, check.names = FALSE)
    keep <- vapply(out, function(v) length(unique(v[!is.na(v)])) > 1L, logical(1))
    first <- match(levels(cl), cl)
    list(X = out[, keep, drop = FALSE], W = W[first],
         blocks = if (is.null(blocks)) NULL else blocks[first])
}

# The five checks, in the order of `views` above, as print.probe() names them.
.probe_views <- c("Forests and ferns", "Best single covariate", "Linear model",
                  "Smooth curves", "Variances and covariances")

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
    cat("  The smallest of five checks, each with its own p-value:\n")
    cat(sprintf("    %-27s %.4f\n", names(x$views), x$views), sep = "")
    cat("  Use summary() for details, plot() to visualize.\n\n")
    invisible(x)
}
