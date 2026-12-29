# Suppress R CMD check notes for non-standard evaluation in internal functions
utils::globalVariables(c("pkgs", "rng_kind"))

#' (fast) Classification Permutation Test
#'
#' @description
#' Non-parametric test for equality of multivariate distributions. Trains
#' classifiers to distinguish observations by treatment label; if classification
#' beats chance under permutation inference, the null of equal distributions is
#' rejected. Derived from the \code{cpt} package (Gagnon-Bartsch), reworked for
#' speed via a \pkg{roadrunner} random forest, random ferns and regularized logit (\code{glmnet2}).
#'
#' Supported classifiers (\code{class.methods}):
#' \itemize{
#'   \item \code{"ferns"} — random ferns (\code{roadrunner::ferns}; default,
#'     fast, native interactions)
#'   \item \code{"forest"} — forest of extremely-randomized trees
#'     (\code{roadrunner::frf})
#'   \item \code{"forest.gini"} — the same forest with Gini splits, the
#'     classical random forest
#'   \item \code{"glmnet2"} — elastic-net logit with 2-way interactions
#'     (\code{roadrunner::enet}, penalty chosen by cross-validation; binary
#'     only). Missing values are filled as for \code{"lm"}
#'   \item \code{"lm"} — linear probability model: least squares on each
#'     arm's 0/1 indicator. Factors enter as dummies, and missing values are
#'     filled with the column's median (numeric) or most frequent level (factor)
#'   \item \code{"marginal"} — the single covariate that separates the arms
#'     best: a linear probability model on one column, chosen anew for every
#'     permutation, which makes the test a permutation max-t test over the
#'     covariates. Unordered factors enter as one indicator per level, ordered
#'     factors as their level number, and every covariate with missing values
#'     adds an indicator of being missing
#'   \item \code{"marginal2"} — the single second moment that separates the
#'     arms best: \code{"marginal"} applied to the squares and pairwise
#'     products of its (centred) columns, a permutation max-t test over
#'     variances and covariances. It sees arms that differ in how covariates
#'     vary together when their means are balanced, and imbalance that runs
#'     through a product of two covariates or the square of one. With more
#'     than 5,000 such columns only the squares are used. Under
#'     \code{metric = "probability"} its fitted values are scored without
#'     clipping to the unit interval, which makes the test exactly the max-t
#'     test
#'   \item \code{"bgam"} — smooth curves: a logistic additive model with one
#'     spline per column, fitted by a fixed number of boosting steps
#'     (\code{roadrunner::bgam}). It sees arms that differ along a curve in one or
#'     more covariates, such as a hump, a step or heavier tails, which the linear
#'     classifiers miss. Its columns are those of \code{"marginal"}, so missing
#'     values count as imbalance. With three or more arms it fits one model per
#'     arm (that arm against the others) and rescales the probabilities to sum
#'     to one
#'   \item \code{"rpart"} — CART decision tree (\code{roadrunner::cart})
#'   \item \code{"lda"} — linear discriminant analysis (\code{roadrunner::lda})
#'   \item \code{"qda"} — quadratic discriminant analysis (\code{roadrunner::qda})
#' }
#'
#' The \code{"forest"} backend grows a probability forest of 100
#' extremely-randomized trees (\code{probability = TRUE},
#' \code{splitrule = "extratrees"}) and handles missing values and factor
#' covariates itself. Its class probabilities are leaf class proportions
#' averaged over an observation's out-of-bag trees at \code{leaveout = 0}, and
#' over all trees for held-out rows. \code{"forest.gini"} is the same forest
#' with \code{splitrule = "gini"}: its trees search every candidate covariate
#' for the best cut point, where an extremely-randomized tree draws the cut at
#' random. The two find different kinds of imbalance, so both can be named in
#' one call.
#'
#' @param Z The data. An n by p matrix, where n is the number of observations, and p is the number of covariates.
#' @param T The treatment variable. Is converted to a factor; unused factor levels are dropped.
#' @param leaveout The number of observations from each treatment group to include in the test set. If 0, no data is left out and the in-sample test statistic is used. (See note below.) If an integer greater than or equal to 1, the number of observations from each treatment group to leave out. Values between 0 and 1 are converted to \code{ceiling(min(table(T))*leaveout)}. Must be smaller than the smallest treatment group.
#' @param class.methods A character vector of the different classification methods to use. Can be "forest", "forest.gini", "ferns", "glmnet2", "lm", "marginal", "marginal2", "bgam", "rpart", "lda", or "qda". Default is "ferns" which is fast and handles interactions well.
#' @param metric Which test statistic to use. Can be "rate" (classification
#'   accuracy), "mse", "logscore", or "probability". If left \code{NULL} (the
#'   default) the metric is auto-selected: out-of-bag backends ("forest",
#'   "forest.gini" and "ferns") at \code{leaveout = 0} use "rate" (the out-of-bag classification
#'   accuracy rate), and every other case uses the softer, recommended
#'   "probability". Pass an explicit value to override. With "ferns", "rate"
#'   scores the predicted classes and every other metric scores class
#'   probabilities calibrated on the out-of-bag fern scores. A function taking the
#'   matrix of predicted class probabilities and the treatment factor, and
#'   returning a single number (larger meaning better classification), may also
#'   be supplied.
#' @param ensemble.metric Which test statistic to use for an ensemble classifier composed of the individual classifiers named in \code{ensemble.methods}. Can be "vote", "mean.mse", "mean.log", or "mean.prob" (default, recommended).
#' @param ensemble.methods Which of the classifiers in \code{class.methods} the ensemble classifier averages. Defaults to all of them. A subset lets the remaining classifiers enter the overall p-value on their own through \code{comb.methods}: for example \code{class.methods = c("forest", "forest.gini", "ferns", "marginal")}, \code{ensemble.methods = c("forest", "forest.gini", "ferns")}, \code{comb.methods = c("ensemble", "marginal")} and \code{comb.method = "min"} take the smaller of two p-values, one from the ensemble of the three learners and one from the best single covariate. Adding \code{"lm"}, \code{"bgam"} and \code{"marginal2"} to \code{class.methods} and \code{comb.methods} gives five views, the setup of \code{\link{probe}}: the learners' ensemble, the best single covariate, all covariates jointly, smooth curves, and the best single second moment.
#' @param paired Do a paired permutation test. The data Z must be ordered such that the first observation with T==1 is paired with the first observation with T==2, the second observation with T==1 is paired with the second observation with T==2, etc. This can be accomplished by either letting the first n/2 rows be the treatment observations, and last n/2 rows being the control observations (in the same order), or by using the first two rows for the first pair, the second two rows for the second pair, etc.
#' @param perm.N The number of permutations.
#' @param leaveout.N The number of training set / test set iterations. In each iteration, a random test set is generated. Thus, test sets will typically overlap somewhat. There is one exception: If leaveout = 1 and leaveout.N = n, then a traditional leave-one-out procedure is used (each observation is left out exactly once).
#' @param comb.methods Which of the classifiers to include in the combined, overall p-value. Can be any subset of the classifiers specified in \code{class.methods} in addition to "ensemble" for the ensemble classifier.
#' @param comb.method The method for combining p-values from the individual classifiers in order to produce an overall p-value. The default ("fisher") is recommended. The other possible option is "min" which uses the minimum p-value. Note that in both cases, the combined p-value itself is not returned; rather, the combined p-value is treated as a test statistic, which is itself then subject to permutation analysis; what is returned is the resulting p-value from this analysis. The "fisher" option computes \code{mean(log(p))}, a monotone transformation of the classical Fisher statistic; since comparison is against a permutation null rather than chi-squared, the scaling is immaterial.
#' @param R.seed Random seed for R's set.seed (for reproducibility).
#' @param ranger.seed Deprecated and ignored. Reproducibility is controlled by
#'   \code{R.seed}; to fix the forest's own seed, pass
#'   \code{classifier.args = list(seed = ...)}.
#' @param alpha Significance level for pass/fail determination. Default is 0.05, which is appropriate for experimental contexts where even slight classification ability is concerning. For observational studies, a lower threshold may be more appropriate.
#' @param progress Logical. If TRUE, displays a progress bar during permutation testing.
#'   Defaults to \code{interactive()}.
#' @param classifier.args Optional named list of hyperparameters forwarded to the
#'   classifier training functions. Supported keys: \code{num.trees} (for the
#'   forests, default 500), \code{ferns} (number of ferns, default 500),
#'   \code{depth} (fern depth, default 5), \code{calibration} (how the ferns' scores
#'   become class probabilities for every \code{metric} except "rate": "logistic", the
#'   default, or "isotonic"; see \code{roadrunner::predict.ferns}),
#'   \code{nfolds} (cross-validation folds for the
#'   elastic net, default 5), \code{alpha} (elastic net mixing, default 0.5),
#'   \code{cp} (complexity parameter of the decision tree, default 0.01),
#'   \code{minbucket} (its minimum leaf size, default 7), \code{mstop} (boosting
#'   steps of \code{"bgam"}, default 50). LDA and QDA take no tunable
#'   hyperparameters in this wrapper.
#'   For \code{class.methods = "forest"} and \code{"forest.gini"}, any argument accepted by
#'   \code{roadrunner::frf} may additionally be supplied (e.g. \code{splitrule},
#'   \code{num.random.splits}, \code{min.node.size}, \code{sample.fraction},
#'   \code{replace}, \code{probability}); keys it does not recognize are ignored
#'   for the forest backend, \code{alpha} is never forwarded to it, and
#'   \code{formula}, \code{data}, \code{x}, \code{y} and \code{num.threads}
#'   are set internally. The forest backend defaults to a probability forest of
#'   500 extremely-randomized trees (\code{probability = TRUE},
#'   \code{splitrule = "extratrees"}), which takes missing values.
#'   \code{write.forest} and \code{oob.error} are managed automatically and
#'   cannot be overridden: at \code{leaveout = 0} the out-of-bag path stores no
#'   forest.
#' @param clusters Optional vector of cluster identifiers (same length as \code{T}). When provided, permutations shuffle treatment labels at the cluster level rather than the individual level. Treatment must be constant within each cluster. Cannot be used together with \code{paired}. When \code{blocks} is also given, each cluster must lie within a single block. When clusters differ in size, the number of treated units varies across permutations; the test remains valid, but how readily it rejects then depends on how balanced the realized arm sizes are.
#' @param blocks Optional vector of block identifiers (same length as \code{T}). When provided, permutations are restricted to within each block. Cannot be used together with \code{paired}.
#'
#' @return A list containing:
#' \item{pval}{The overall p-value, after combining results from the individual classifiers.}
#' \item{teststat}{The observed test statistics of the individual classifiers.}
#' \item{nulldist}{The permutation distributions of the individual classifiers.}
#' \item{pvals}{The p-values of the individual classifiers.}
#' \item{alpha}{The significance level used for pass/fail determination.}
#' \item{class.methods}{Character vector of classification methods used.}
#' \item{metric}{The metric function used.}
#' \item{metric_name}{Character name of the metric.}
#' \item{perm.N}{Number of permutations.}
#' \item{clusters}{Cluster identifiers (if provided, otherwise \code{NULL}).}
#' \item{blocks}{Block identifiers (if provided, otherwise \code{NULL}).}
#'
#' @examples
#' \donttest{
#' # Generate example data
#' n <- 200
#' p <- 10
#' Z <- matrix(rnorm(n * p), n, p)
#' T <- rep(c(1, 2), each = n/2)
#'
#' # Run fast classification permutation test
#' result <- fastcpt(Z, T, class.methods = "forest", perm.N = 100)
#' result$pval
#' }
#'
#' @export
#' @keywords multivariate
fastcpt <-
function (Z, T, leaveout = 0, class.methods = "ferns", metric = NULL,
    ensemble.metric = "mean.prob", ensemble.methods = class.methods,
    paired = FALSE, clusters = NULL, blocks = NULL,
    perm.N = 1000,
    leaveout.N = 100, comb.methods = c(class.methods, "ensemble"),
    comb.method = "fisher", R.seed = 1995, ranger.seed = 1995,
    alpha = 0.05, progress = interactive(), classifier.args = list())
{
    # Save and restore RNG state
    old_seed <- .save_rng_state()
    on.exit(.restore_rng_state(old_seed), add = TRUE)

    if (!missing(ranger.seed))
        warning("'ranger.seed' is deprecated and has no effect; reproducibility is controlled by 'R.seed'. ",
                "To set the forest's own seed use classifier.args = list(seed = ...).", call. = FALSE)
    # Input validation
    if (!is.numeric(leaveout) || length(leaveout) != 1L || is.na(leaveout) || leaveout < 0)
        stop("leaveout must be a single non-negative number.", call. = FALSE)
    if (!is.matrix(Z) && !is.data.frame(Z))
        stop("Z must be a matrix or data frame.", call. = FALSE)
    if (!is.numeric(perm.N) || length(perm.N) != 1L || is.na(perm.N) || perm.N < 1)
        stop("perm.N must be a positive integer.", call. = FALSE)
    if (length(T) != nrow(Z))
        stop("T must have the same length as the number of rows of Z.", call. = FALSE)
    fills <- intersect(class.methods, c("lm", "glmnet2", "rpart", "lda", "qda"))
    if (length(fills) && anyNA(Z))
        warning("Z has missing values. ", paste0("\"", fills, "\"", collapse = ", "),
                if (length(fills) == 1L) " fills" else " fill",
                " them with the column median or the most common level; \"forest\", \"forest.gini\", ",
                "\"ferns\", \"marginal\", \"marginal2\" and \"bgam\" take missing values directly.", call. = FALSE)
    if (any(is.na(T)))
        stop("T contains NA values.", call. = FALSE)

    # Inf check — catches log(0), 1/0, etc.
    if (is.data.frame(Z)) {
      num_cols <- vapply(Z, is.numeric, logical(1))
      if (any(num_cols) && any(is.infinite(as.matrix(Z[num_cols]))))
        stop("Z contains Inf or -Inf values. Remove or replace before running fastcpt().", call. = FALSE)
    } else if (any(is.infinite(Z))) {
      stop("Z contains Inf or -Inf values. Remove or replace before running fastcpt().", call. = FALSE)
    }

    # Convert character/Date/logical columns for the classifiers (numeric or factor)
    if (is.matrix(Z) && is.logical(Z)) storage.mode(Z) <- "numeric"
    # Labelled columns (haven's Stata/SPSS imports, other vctrs classes) become
    # their plain values; base functions such as median() refuse some of them.
    .plain <- function(x) if (!is.factor(x) && !inherits(x, c("Date", "POSIXt")) && !is.null(oldClass(x)) &&
                              is.atomic(unclass(x))) as.vector(unclass(x)) else x
    T <- .plain(T)
    if (is.data.frame(Z)) {
      for (j in seq_along(Z)) {
        Z[[j]] <- .plain(Z[[j]])
        if (is.character(Z[[j]])) Z[[j]] <- as.factor(Z[[j]])
        if (is.logical(Z[[j]])) Z[[j]] <- as.numeric(Z[[j]])
        if (inherits(Z[[j]], "Date") || inherits(Z[[j]], "POSIXt")) Z[[j]] <- as.numeric(Z[[j]])
      }
    }

    # The model frames built for training put the treatment in a column named
    # "T"; rename a covariate of that name so the two cannot be confused.
    if ("T" %in% colnames(Z))
        colnames(Z)[colnames(Z) == "T"] <- make.unique(c(colnames(Z), "T.covariate"))[ncol(Z) + 1L]


    .validate_clusters_blocks(clusters, blocks, length(T), paired)
    if (!is.null(clusters)) .validate_clusters_treatment(T, clusters)

    # Drop unused factor levels: an empty class would otherwise be scored as a
    # treatment arm (e.g. a multi-arm factor subset to two arms).
    T = droplevels(as.factor(T))
    if (nlevels(T) < 2L)
        stop("T must have at least two distinct values.", call. = FALSE)
    set.seed(R.seed)
    train.methods = .gettrainmethods(class.methods, classifier.args, leaveout)
    # Auto-select the test statistic when the user leaves `metric` unset.
    # Out-of-bag backends (forest, ferns) at leaveout = 0 use the OOB
    # classification accuracy "rate" (matching cpt's OOB-rate behaviour);
    # everything else defaults to the softer, recommended "probability".
    if (is.null(metric)) {
        oob.default <- (leaveout == 0) && all(class.methods %in% c("forest", "forest.gini", "ferns"))
        metric <- if (oob.default) "rate" else "probability"
    }
    metric_name <- if (is.character(metric)) metric else "custom"
    # The ferns' predictions depend on the statistic: "rate" scores their
    # predicted classes, every other statistic their calibrated probabilities.
    test.methods = .gettestmethods(class.methods, classifier.args,
                                   ferns.classes = identical(metric_name, "rate"),
                                   raw.fit = identical(metric_name, "probability"))
    # The package's own statistics draw no random numbers; a function the caller
    # supplies might (see the batched forests below).
    named.statistics <- is.character(metric) && is.character(ensemble.metric)
    if (is.character(metric))
        metric = .getmetric(metric)
    if (is.character(ensemble.metric))
        ensemble.metric = .getensemble.metric(ensemble.metric)
    # The ensemble may average a subset of the classifiers.
    if (!is.character(ensemble.methods) || !length(ensemble.methods) || anyNA(ensemble.methods) ||
        anyDuplicated(ensemble.methods) || !all(ensemble.methods %in% class.methods))
        stop("ensemble.methods must name classifiers in class.methods, each once.", call. = FALSE)
    if (!setequal(ensemble.methods, class.methods))
        ensemble.metric = .subset_ensemble(ensemble.metric, match(ensemble.methods, class.methods))
    if (is.character(comb.method))
        comb.method = .getcombmethod(comb.method)
    if ((leaveout > 0) && (leaveout < 1))
        leaveout = ceiling(min(table(T)) * leaveout)
    # The test set takes `leaveout` units from every arm; each arm must keep
    # at least one unit for training.
    if (leaveout >= min(table(T)))
        stop(sprintf("leaveout (%s per group) must be smaller than the smallest treatment group (%d).",
                     format(leaveout), min(table(T))), call. = FALSE)
    nulldist = matrix(NA, perm.N, length(class.methods) + 1)
    colnames(nulldist) = c(class.methods, "ensemble")

    # At leaveout = 0 every fit and prediction uses all of Z: build its data
    # frames once here rather than once per fit and per prediction.
    frames <- if (leaveout == 0) .fit_frames(Z, T, lm = "lm" %in% class.methods,
                                             marginal = "marginal" %in% class.methods,
                                             marginal2 = "marginal2" %in% class.methods,
                                             bgam = "bgam" %in% class.methods) else NULL

    # The statistics of one labelling. At leaveout = 0 the
    # forests of the labellings (the data's and each permutation's) are grown
    # many at a time by roadrunner::frf_many(), one call per forest method
    # every 256 labellings: a stand-in draws each forest's seed where
    # the forest would have drawn it, and the statistics that need forest
    # predictions are filled in after the loop. `batch` is NULL when that
    # cannot reproduce the loop exactly, and every forest is then fitted in
    # the loop.
    batch <- if (leaveout == 0 && named.statistics)
        .forest_batch_plan(class.methods, classifier.args, ensemble.methods, train.methods,
                           Z, T, frames, perm.N) else NULL
    one.stat <- if (is.null(batch)) {
        function(T) .getteststat(Z, T, leaveout, train.methods, test.methods, metric, ensemble.metric,
                                 leaveout.N, frames = frames)
    } else {
        function(T) .forest_batch_collect(Z, T, batch, test.methods, metric, ensemble.metric, frames)
    }

    # Get test statistic for real data
    teststat <- one.stat(T)

    if (paired) {
        if (nlevels(T) != 2L)
            stop("paired = TRUE requires a binary treatment (T must have exactly 2 levels).",
                 call. = FALSE)
        n_per_group <- sum(T == levels(T)[1])
        if (n_per_group != sum(T == levels(T)[2]))
            stop("paired = TRUE requires equal-size groups (each level of T must have the same number of observations).",
                 call. = FALSE)
        T = as.numeric(T) - 1
        if (progress) pb <- utils::txtProgressBar(min = 0, max = perm.N, style = 3)
        for (i in seq_len(perm.N)) {
            newT = T
            newT[T == 0] = stats::rbinom(n_per_group, 1, 0.5)
            newT[T == 1] = 1 - newT[T == 0]
            newT = as.factor(newT)
            nulldist[i, ] = one.stat(newT)
            if (progress) utils::setTxtProgressBar(pb, i)
        }
        if (progress) close(pb)
    }
    else {
        # Pre-generate all permutations and per-iteration seeds (ensures reproducibility)
        base_seed <- sample.int(.Machine$integer.max, 1)
        perm_Ts <- lapply(seq_len(perm.N), function(i) as.factor(.permute_treatment(T, clusters = clusters, blocks = blocks)))
        # Wrap around rather than overflow when base_seed is near the integer maximum
        perm_seeds <- as.integer((as.numeric(base_seed) + seq_len(perm.N) - 1) %% .Machine$integer.max + 1)

        if (progress) pb <- utils::txtProgressBar(min = 0, max = perm.N, style = 3)
        for (i in seq_len(perm.N)) {
            set.seed(perm_seeds[i])
            nulldist[i, ] = one.stat(perm_Ts[[i]])
            if (progress) utils::setTxtProgressBar(pb, i)
        }
        if (progress) close(pb)
    }
    if (!is.null(batch)) {
        # The statistics that waited for their forests: row 1 is the data's
        # labelling, the others the permutations in order.
        done <- batch$store$out
        stopifnot(batch$store$done == nrow(done))
        teststat[batch$cols] <- done[1L, batch$cols]
        nulldist[, batch$cols] <- done[-1L, batch$cols, drop = FALSE]
    }
    pvals = rep(NA, ncol(nulldist))
    names(pvals) = colnames(nulldist)
    # Compute p-values with +1 correction to avoid p = 0 (Phipson & Smyth 2010)
    for (method.i in seq_len(ncol(nulldist))) {
        pvals[method.i] = (sum(nulldist[, method.i] >= teststat[method.i]) + 1) / (perm.N + 1)
    }
    # The combined p-value. Each labelling, the data's and every permutation's,
    # gets its p-value among all perm.N + 1 of them, by one formula, and the
    # data's combined value is then judged against the permutations'. Ranking
    # the permutations among themselves only, without the data's labelling,
    # makes the combined p-value too small with two or more classifiers.
    .pooled.pvals = function(method.i)
        1 - (rank(c(teststat[method.i], nulldist[, method.i]), ties.method = "min",
                  na.last = "keep") - 1) / (perm.N + 1)
    allpvaldist = vapply(seq_len(ncol(nulldist)), .pooled.pvals, numeric(perm.N + 1))
    colnames(allpvaldist) = names(pvals)
    allcombpvaldist = apply(allpvaldist[, comb.methods, drop = FALSE], 1, comb.method)
    pval = (sum(allcombpvaldist[-1L] <= allcombpvaldist[1L]) + 1) / (perm.N + 1)
    if (anyNA(pvals))
        warning("The test statistic is NA for the data or for some permutations, so the p-value is NA. ",
                "Common causes: too few trees or ferns for every unit to get an out-of-bag prediction, ",
                "or missing values in Z with a classifier that cannot handle them.", call. = FALSE)

    if (length(class.methods) == 1) {
        result <- list(pval = pvals[1], teststat = teststat[1],
            nulldist = nulldist[, 1], pvals = pvals[1],
            class.methods = class.methods, metric = metric,
            metric_name = metric_name, perm.N = perm.N,
            alpha = alpha, clusters = clusters, blocks = blocks)
    } else {
        result <- list(pval = pval, teststat = stats::setNames(teststat, colnames(nulldist)),
            nulldist = nulldist,
            pvals = pvals,
            class.methods = class.methods, ensemble.methods = ensemble.methods,
            comb.methods = comb.methods, metric = metric,
            metric_name = metric_name, perm.N = perm.N,
            alpha = alpha, clusters = clusters, blocks = blocks)
    }
    class(result) <- "fastcpt"
    return(result)
}

#' @keywords internal
#' @noRd
.applyclassifiers <-
function (tstZ, tstT, classifiers, test.methods, metric, ensemble.metric,
    testistrain = FALSE, frames = NULL)
{
    rval = rep(NA, length(classifiers) + 1)
    if (nrow(tstZ) == 1) {
        class.output = rep(NA, length(classifiers) * length(levels(tstT)))
        dim(class.output) = c(length(classifiers), length(levels(tstT)))
        for (i in seq_along(classifiers)) class.output[i, ] = test.methods[[i]](tstZ,
            classifiers[[i]], testistrain = testistrain, frames = frames)
        for (i in seq_along(classifiers)) rval[i] = metric(class.output[i,
            , drop = FALSE], tstT)
        dim(class.output) = c(1, dim(class.output))
        rval[length(classifiers) + 1] = ensemble.metric(class.output,
            tstT)
    }
    else {
        class.output = rep(NA, nrow(tstZ) * length(classifiers) *
            length(levels(tstT)))
        dim(class.output) = c(nrow(tstZ), length(classifiers),
            length(levels(tstT)))
        for (i in seq_along(classifiers)) class.output[, i, ] = test.methods[[i]](tstZ,
            classifiers[[i]], testistrain = testistrain, frames = frames)
        for (i in seq_along(classifiers)) rval[i] = metric(class.output[,
            i, ], tstT)
        rval[length(classifiers) + 1] = ensemble.metric(class.output,
            tstT)
    }
    return(rval)
}

#' @keywords internal
#' @noRd
.getcombmethod <-
function (comb.method)
{
    # Note: This computes mean(log(p)), a monotone transformation of Fisher's
    # -2*sum(log(p)). Since comparison is against a permutation null (not chi-sq),
    # the scaling is immaterial — only the ordering matters.
    if (comb.method == "fisher") {
        rval = function(x) {
            return(mean(log(x)))
        }
    }
    else if (comb.method == "min") {
        rval = min
    }
    else stop("Unknown combination method: ", comb.method, call. = FALSE)
    return(rval)
}

#' Mean class probabilities over classifiers
#'
#' Averages an n x C x K array of class probabilities over the C classifiers,
#' giving an n x K matrix (also when n is 1). Equivalent to
#' `apply(class.output, c(1, 3), mean)` without one mean() call per cell; with
#' a single classifier the slice is returned as it is.
#' @keywords internal
#' @noRd
.ensemble.meanprob <- function(class.output) {
    d <- dim(class.output)
    if (d[2] == 1L) {
        meanprob <- class.output
    } else {
        meanprob <- rowMeans(aperm(class.output, c(1L, 3L, 2L)), dims = 2L)
    }
    dim(meanprob) <- d[c(1L, 3L)]
    meanprob
}

#' The ensemble statistic over a subset of the classifiers
#'
#' `class.output` is units x classifiers x arms; `idx` picks the classifiers.
#' @keywords internal
#' @noRd
.subset_ensemble <- function(ensemble.metric, idx) {
    force(ensemble.metric); force(idx)
    function(class.output, T) ensemble.metric(class.output[, idx, , drop = FALSE], T)
}

#' @keywords internal
#' @noRd
.getensemble.metric <-
function (ensemble.metric)
{
    if (ensemble.metric == "vote") {
        rval = function(class.output, tstT) {
            temp = (class.output - as.vector(apply(class.output,
                c(1, 2), max))) == 0
            temp = temp/as.vector(apply(temp, c(1, 2), sum))
            votemat = apply(temp, c(1, 3), sum)
            indexmat = cbind(seq_len(nrow(votemat)), tstT)
            temp = votemat - apply(votemat, 1, max) == 0
            temp = temp/apply(temp, 1, sum)
            return(mean(votemat[indexmat]))
        }
    }
    else if (ensemble.metric == "mean.prob") {
        rval = function(class.output, tstT) {
            meanprob = .ensemble.meanprob(class.output)
            indexmat = cbind(seq_len(nrow(meanprob)), tstT)
            return(mean(meanprob[indexmat]))
        }
    }
    else if (ensemble.metric == "mean.log") {
        rval = function(class.output, tstT) {
            meanprob = .ensemble.meanprob(class.output)
            indexmat = cbind(seq_len(nrow(meanprob)), tstT)
            return(mean(log(meanprob[indexmat] + 1e-04)))
        }
    }
    else if (ensemble.metric == "mean.mse") {
        rval = function(class.output, tstT) {
            meanprob = .ensemble.meanprob(class.output)
            indexmat = cbind(seq_len(nrow(meanprob)), tstT)
            meanprob[indexmat] = 1 - meanprob[indexmat]
            return(-mean(meanprob^2))
        }
    }
    else stop("Unknown ensemble metric: ", ensemble.metric, call. = FALSE)
    return(rval)
}

#' @keywords internal
#' @noRd
.getmetric <-
function (metric)
{
    if (metric == "probability") {
        rval = function(prob, tstT) {
            indexmat = cbind(seq_len(nrow(prob)), tstT)
            return(mean(prob[indexmat]))
        }
    }
    else if (metric == "logscore") {
        rval = function(prob, tstT) {
            indexmat = cbind(seq_len(nrow(prob)), tstT)
            return(mean(log(prob[indexmat] + 1e-04)))
        }
    }
    else if (metric == "rate") {
        rval = function(prob, tstT) {
            indexmat = cbind(seq_len(nrow(prob)), tstT)
            rowmax = prob[, 1]
            for (k in seq_len(ncol(prob))[-1]) rowmax = pmax(rowmax, prob[, k])
            temp = prob - rowmax == 0
            temp = temp/rowSums(temp)
            return(mean(temp[indexmat]))
        }
    }
    else if (metric == "mse") {
        rval = function(prob, tstT) {
            indexmat = cbind(seq_len(nrow(prob)), tstT)
            prob[indexmat] = 1 - prob[indexmat]
            return(-mean(prob^2))
        }
    }
    else stop("Unknown metric: ", metric, call. = FALSE)
    return(rval)
}

#' @keywords internal
#' @noRd
.gettestmethod <-
function (method, classifier.args = list(), ferns.classes = FALSE, raw.fit = FALSE)
{
    if (method %in% c("forest", "forest.gini")) {
        # Out-of-bag class probabilities on the training rows, probabilities
        # from all trees for held-out rows.
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain && !is.null(classifier$oob.prob))
                return(classifier$oob.prob)
            n_threads <- .fastcpt_threads()
            stats::predict(classifier, .forest_covariates(Z, frames), type = "prob",
                           num.threads = n_threads)$predictions
        }
    }
    else if (method == "ferns") {
        if (ferns.classes) {
            # "rate" compares predicted classes: the class with the largest
            # fern score, which the softmax of the scores keeps.
            rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
                if (testistrain)
                    return(.softmax(classifier))
                else return(.softmax(classifier, .ferns_x(Z)))
            }
        }
        else {
            # Every other statistic reads probabilities. Fern scores are sums
            # of log-odds over 500 ferns, so their softmax is 0 or 1 to machine
            # precision; roadrunner calibrates them on the out-of-bag scores.
            # Logistic by default. roadrunner holds its slope at zero or above
            # from 0.0.0.9076 on (DESCRIPTION requires a later one): before that a
            # reversed fit turned out-of-bag scores that predict the wrong arm
            # (half of all permuted labellings) into apparent signal, which
            # cost power.
            calibration <- if (is.null(classifier.args$calibration)) "logistic"
                           else match.arg(classifier.args$calibration, c("logistic", "isotonic"))
            rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
                if (testistrain)
                    prob <- stats::predict(classifier, type = "prob", calibration = calibration)
                else
                    prob <- stats::predict(classifier, .ferns_x(data.frame(Z)), type = "prob",
                                           calibration = calibration)
                return(as.matrix(prob))
            }
        }
    }
    else if (method == "glmnet2") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            X <- stats::model.matrix(~.^2, data = .fill_missing(.covariate_frame(Z, frames, as.data.frame),
                                                                classifier$fill))[, -1, drop = FALSE]

            # ensure test matrix matches training columns
            miss <- setdiff(classifier$cols, colnames(X))
            if (length(miss)) {
                X <- cbind(X, matrix(0, nrow(X), length(miss),
                                     dimnames = list(NULL, miss)))
            }
            X <- X[, classifier$cols, drop = FALSE]

            p1 <- as.numeric(stats::predict(classifier$fit, X, s = "lambda.min",
                                             type = "response"))
            cbind(1 - p1, p1)
        }
    }
    else if (method == "lm") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # At leaveout = 0 the test rows are the training rows: the fitted
            # values are the predictions.
            if (testistrain) return(.lm_probs(classifier$fitted))
            .lm_probs(.lm_matrix(Z, classifier$prep) %*% classifier$coef)
        }
    }
    else if (method %in% c("marginal", "marginal2")) {
        second <- method == "marginal2"
        # Under "probability" the second-moment fit is scored as it is, not
        # clipped to [0, 1]: the statistic is then a constant plus the largest
        # squared slope, so the test is exactly the max-t test. Products of
        # skewed covariates have rows of high leverage, where clipping would
        # change the ordering of the permutations. The rows still sum to one.
        probs <- if (second && raw.fit) identity else .lm_probs
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain) return(probs(classifier$fitted))
            n <- nrow(Z)
            base <- matrix(classifier$ybar, n, length(classifier$ybar), byrow = TRUE)
            if (is.na(classifier$j)) return(base)
            D <- classifier$design
            x <- if (second) {
                # held-out rows get the training rows' first-order scaling, then
                # the same squares and products
                F1 <- D$first
                X1 <- .marginal_matrix(Z, F1$prep)[, F1$keep, drop = FALSE]
                X1 <- sweep(sweep(X1, 2L, F1$center), 2L, F1$norm, "/")
                .marginal2_columns(X1, D$spec)[, D$keep, drop = FALSE][, classifier$j]
            } else .marginal_matrix(Z, D$prep)[, D$keep, drop = FALSE][, classifier$j]
            probs(base + outer((x - D$center[classifier$j]) / D$norm[classifier$j], classifier$slope))
        }
    }
    else if (method == "bgam") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain) return(classifier$prob)
            if (is.null(classifier$fits))
                return(matrix(classifier$ybar, nrow(Z), length(classifier$ybar), byrow = TRUE))
            D <- classifier$design
            X <- .marginal_matrix(Z, D$prep)[, D$keep, drop = FALSE]
            X <- .bgam_columns(sweep(sweep(X, 2L, D$center), 2L, D$norm, "/"))
            .bgam_probs(vapply(classifier$fits, function(fit)
                as.numeric(stats::predict(fit, X, type = "response")), numeric(nrow(X))), nrow(X))
        }
    }
    else if (method == "rpart") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # class probabilities, columns in factor-level order
            stats::predict(classifier, newdata = .covariate_frame(Z, frames, data.frame), type = "prob")
        }
    }
    else if (method == "lda") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # predict() returns the K-column posterior matrix in level order.
            # A fit made on the matrix Z itself takes a matrix.
            if (isTRUE(classifier$fastcpt.matrix))
                return(stats::predict(classifier, Z))
            stats::predict(classifier, .covariate_frame(Z, frames, data.frame))
        }
    }
    else if (method == "qda") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            stats::predict(classifier, .covariate_frame(Z, frames, data.frame))
        }
    }
    else {
        stop("Unknown classification method: ", method, call. = FALSE)
    }
    return(rval)
}

#' @keywords internal
#' @noRd
.gettestmethods <-
function (class.methods, classifier.args = list(), ferns.classes = FALSE, raw.fit = FALSE)
{
    test.methods = list()
    for (i in seq_along(class.methods))
        test.methods[[i]] = .gettestmethod(class.methods[i], classifier.args, ferns.classes, raw.fit)
    return(test.methods)
}

#' @keywords internal
#' @noRd
.getteststat <-
function (Z, T, leaveout, train.methods, test.methods, metric,
    ensemble.metric, leaveout.N, frames = NULL)
{
    if (leaveout == 0) {
        classifiers = .train(Z, T, train.methods, frames = frames)
        return(.applyclassifiers(Z, T, classifiers, test.methods,
            metric, ensemble.metric, testistrain = TRUE, frames = frames))
    }
    else if ((leaveout == 1) & (leaveout.N == nrow(Z))) {
        metric.mat = matrix(NA, leaveout.N, length(train.methods) +
            1)
        for (leaveout.i in seq_len(leaveout.N)) {
            trnZ = Z[-leaveout.i, , drop = FALSE]
            trnT = T[-leaveout.i]
            tstZ = Z[leaveout.i, , drop = FALSE]
            tstT = T[leaveout.i]
            classifiers = .train(trnZ, trnT, train.methods)
            metric.mat[leaveout.i, ] = .applyclassifiers(tstZ,
                tstT, classifiers, test.methods, metric, ensemble.metric)
        }
        return(apply(metric.mat, 2, mean))
    }
    else {
        metric.mat = matrix(NA, leaveout.N, length(train.methods) +
            1)
        for (leaveout.i in seq_len(leaveout.N)) {
            testset = rep(FALSE, length(T))
            for (i in seq_along(levels(T))) {
                arm.idx = which(levels(T)[i] == T)
                testset[arm.idx[sample.int(length(arm.idx), leaveout)]] = TRUE
            }
            trnZ = Z[!testset, , drop = FALSE]
            trnT = T[!testset]
            tstZ = Z[testset, , drop = FALSE]
            tstT = T[testset]
            classifiers = .train(trnZ, trnT, train.methods)
            metric.mat[leaveout.i, ] = .applyclassifiers(tstZ,
                tstT, classifiers, test.methods, metric, ensemble.metric)
        }
        return(apply(metric.mat, 2, mean))
    }
}

#' @keywords internal
#' @noRd
.gettrainmethod <-
function (method, classifier.args = list(), leaveout = 0)
{
    if (method %in% c("forest", "forest.gini")) {
        forest_args <- .forest_args(method, classifier.args)
        rval = function(Z, T, frames = NULL) {
            n_threads <- .fastcpt_threads()
            fit <- do.call(roadrunner::frf, c(
                list(x = .forest_covariates(Z, frames), y = T, num.threads = n_threads,
                     oob.error = (leaveout == 0),
                     write.forest = (leaveout != 0)),   # OOB path needs no stored forest
                forest_args))
            if (leaveout == 0) {
                # Out-of-bag class probabilities, columns in level order. A row
                # that was in every tree's sample has none (NA) and gets
                # equal shares.
                prob <- fit$probabilities
                never <- is.na(prob[, 1])
                if (any(never)) prob[never, ] <- 1 / ncol(prob)
                fit$oob.prob <- prob
            }
            fit
        }
    }
    else if (method == "ferns") {
        n_ferns <- if (!is.null(classifier.args$ferns)) classifier.args$ferns else 500L
        fern_depth <- if (!is.null(classifier.args$depth)) classifier.args$depth else 5L
        rval = function(Z, T, frames = NULL) {
            n_threads <- .fastcpt_threads()
            return(roadrunner::ferns(x = .ferns_x(.covariate_frame(Z, frames, data.frame)), y = T,
                                     ferns = n_ferns, depth = fern_depth,
                                     nthreads = n_threads))
        }
    }
    else if (method == "glmnet2") {
        n_folds <- if (!is.null(classifier.args$nfolds)) classifier.args$nfolds else 5L
        en_alpha <- if (!is.null(classifier.args$alpha)) classifier.args$alpha else 0.5
        rval = function(Z, T, frames = NULL) {
            if (length(levels(T)) != 2)
                stop("glmnet2 supports binary T only.")
            # model.matrix() drops a row with a missing value, so missing values
            # are filled first, as "lm" fills them.
            X <- .covariate_frame(Z, frames, as.data.frame)
            fill <- lapply(X, .fill_value)
            X <- stats::model.matrix(~.^2, data = .fill_missing(X, fill))[, -1, drop = FALSE]
            y <- as.integer(T) - 1L
            # Folds are drawn from R's random number stream, so R.seed
            # reproduces them. One thread: the fits are small.
            fit <- roadrunner::enet(x = X, y = y, family = "binomial", alpha = en_alpha,
                                    nfolds = n_folds, nthreads = 1L)
            list(fit = fit, cols = colnames(X), fill = fill)
        }
    }
    else if (method == "lm") {
        rval = function(Z, T, frames = NULL) {
            # One least-squares fit per arm's 0/1 indicator on the design
            # matrix. At leaveout = 0 only the response changes between fits,
            # so the fitted values come from the QR that .fit_frames()
            # factored once for the call.
            K <- nlevels(T)
            y <- if (K == 2L) as.numeric(as.integer(T) == 2L)
                 else outer(as.integer(T), seq_len(K), "==") + 0
            if (!is.null(frames$lm.qr))
                return(list(fitted = y - qr.resid(frames$lm.qr, y)))
            prep <- .lm_prep(Z)
            lm.qr <- qr(.lm_matrix(Z, prep), tol = 1e-07)
            coef <- qr.coef(lm.qr, y)
            coef[is.na(coef)] <- 0          # aliased columns, as lm() drops them
            list(fitted = y - qr.resid(lm.qr, y), coef = coef, prep = prep)
        }
    }
    else if (method %in% c("marginal", "marginal2")) {
        # "marginal2" is "marginal" on another set of columns: the squares and
        # pairwise products of the first-order columns.
        design <- if (method == "marginal2") .marginal2_design else .marginal_design
        slot <- method
        rval = function(Z, T, frames = NULL) {
            # Least squares of every arm's 0/1 indicator on each column alone:
            # with centred, unit-length columns the slopes are one cross
            # product, and the column with the largest explained sum of
            # squares is the one whose fit scores highest under "probability".
            cached <- !is.null(frames[[slot]])
            D <- if (cached) frames[[slot]] else design(Z)
            K <- nlevels(T)
            Y <- outer(as.integer(T), seq_len(K), "==") + 0
            ybar <- colMeans(Y)
            fitted <- matrix(ybar, nrow(Y), K, byrow = TRUE)
            if (ncol(D$Xs) == 0L)
                return(list(fitted = fitted, ybar = ybar, j = NA_integer_, design = D))
            slopes <- crossprod(D$Xs, Y)
            j <- which.max(rowSums(slopes^2))
            list(fitted = fitted + outer(D$Xs[, j], slopes[j, ]), ybar = ybar, j = j,
                 slope = slopes[j, ], design = if (cached) NULL else D)
        }
    }
    else if (method == "bgam") {
        steps <- if (!is.null(classifier.args$mstop)) classifier.args$mstop else 50L
        rval = function(Z, T, frames = NULL) {
            # The columns are centred and have one scale: bgam() compares the
            # columns' variances, and would treat a share next to an income as
            # constant. The number of steps is fixed, so nothing is
            # cross-validated and no random number is drawn. One thread: the
            # fits are small.
            cached <- !is.null(frames$bgam)
            D <- if (cached) frames$bgam else .marginal_design(Z)
            K <- nlevels(T)
            if (ncol(D$Xs) == 0L) {
                ybar <- tabulate(T, K) / length(T)
                return(list(prob = matrix(ybar, length(T), K, byrow = TRUE), ybar = ybar))
            }
            X <- .bgam_columns(D$Xs)
            # Two arms take one model; more take one per arm against the rest.
            arms <- if (K == 2L) 2L else seq_len(K)
            fits <- lapply(arms, function(k)
                roadrunner::bgam(X, as.numeric(as.integer(T) == k), family = "binomial",
                                 mstop = steps, nthreads = 1L))
            prob <- .bgam_probs(vapply(fits, function(fit) as.numeric(fit$fitted.values),
                                       numeric(length(T))), length(T))
            if (cached) list(prob = prob) else list(prob = prob, fits = fits, design = D)
        }
    }
    else if (method == "rpart") {
        cp_val    <- if (!is.null(classifier.args$cp)) classifier.args$cp else 0.01
        minbucket <- if (!is.null(classifier.args$minbucket)) classifier.args$minbucket else 7L
        rval = function(Z, T, frames = NULL) {
            # As in rpart, the minimum node size to split is three times
            # minbucket. One thread: the fits are small.
            roadrunner::cart(T ~ ., data = .training_frame(Z, T, frames),
                             cp = cp_val, minbucket = minbucket, nthreads = 1L)
        }
    }
    else if (method == "lda") {
        rval = function(Z, T, frames = NULL) {
            gn <- length(levels(T))
            # A double matrix without NA goes in as it is; data frames
            # (factor columns) and NA take the formula method, which builds
            # the model matrix and applies roadrunner's rule for NA.
            if (.is_plain_matrix(Z)) {
                fit <- roadrunner::lda(x = Z, y = T, prior = rep(1 / gn, gn),
                                       tol = 1e-05, nthreads = 1L)
                fit$fastcpt.matrix <- TRUE
                return(fit)
            }
            roadrunner::lda(T ~ ., data = .training_frame(Z, T, frames),
                            prior = rep(1 / gn, gn), tol = 1e-05, nthreads = 1L)
        }
    }
    else if (method == "qda") {
        rval = function(Z, T, frames = NULL) {
            gn <- length(levels(T))
            roadrunner::qda(T ~ ., data = .training_frame(Z, T, frames),
                            prior = rep(1 / gn, gn), nthreads = 1L)
        }
    }
    else {
        stop("Unknown classification method: ", method, call. = FALSE)
    }
    return(rval)
}

#' The arguments a forest method passes to roadrunner::frf()
#' @keywords internal
#' @noRd
.forest_args <- function(method, classifier.args = list()) {
    # `alpha` is not forwarded: classifier.args uses it for the elastic net's
    # mixing parameter, and the forest's `alpha` means something else.
    forest_keys <- setdiff(names(formals(roadrunner::frf)),
                           c("formula", "data", "x", "y", "num.threads", "oob.error",
                             "write.forest", "alpha"))
    user_args <- as.list(classifier.args[intersect(names(classifier.args), forest_keys)])
    # A probability forest of extremely-randomized trees by default, with
    # roadrunner's minimum node size of 10 and one random split per
    # candidate variable. Its extratrees takes missing values.
    forest_args <- utils::modifyList(list(num.trees = 500L, probability = TRUE,
                                          splitrule = "extratrees"), user_args)
    # "forest.gini" shares every setting with "forest" but the split rule.
    if (method == "forest.gini") forest_args$splitrule <- "gini"
    forest_args
}

#' Whether, and how, the forests of the labellings can be grown many at a time
#'
#' At leaveout = 0 a forest method needs one forest per labelling of the same
#' covariates, and only its out-of-bag class probabilities.
#' `roadrunner::frf_many()` grows many such forests in one call, one fit per
#' thread, each identical to the `roadrunner::frf()` fit with the same seed.
#' Returns NULL when the loop of single fits has to stay: no forest method, a
#' forwarded forest argument that `frf_many()` does not have (weights, honesty, a "0x" seed,
#' ...) or refuses (`respect.unordered.factors = "order"`, class-wise
#' `sample.fraction` or `min.bucket`, other split rules, an invalid value:
#' the loop then reports it as before), or data so large that fewer fits than
#' threads fit in one call. Otherwise a list: `idx` the forest methods'
#' positions in `class.methods`, `args` their `frf_many()` arguments,
#' `train.methods` with a stand-in at each forest's position, `deferred`
#' whether the ensemble waits for the forests, `keep` the other classifiers
#' whose predictions it then needs, `cols` the statistics the forests fill in,
#' `B` the number of labellings, `chunk` how many are grown per call, `store`
#' what the loop records.
#' @keywords internal
#' @noRd
.forest_batch_plan <- function(class.methods, classifier.args, ensemble.methods, train.methods,
                               Z, T, frames, perm.N) {
    idx <- which(class.methods %in% c("forest", "forest.gini"))
    if (!length(idx)) return(NULL)
    frf_many <- roadrunner::frf_many

    n <- nrow(Z); K <- nlevels(T); B <- perm.N + 1L
    ens <- match(ensemble.methods, class.methods)
    deferred <- any(idx %in% ens)
    keep <- if (deferred) setdiff(ens, idx) else integer(0)
    # Labellings per frf_many() call: 256, which costs about 2% against one
    # call for all of them and keeps the progress bar moving, or fewer so that
    # the class probabilities held at once (n x K per labelling, forest method
    # and kept classifier) stay within about 256 MB. A fit runs on one thread,
    # so data so large that this leaves fewer fits than threads stay with the
    # loop, whose forests spread their trees over the threads.
    threads <- .fastcpt_threads()
    chunk <- min(B, 256, floor(2^28 / (8 * n * K * (length(idx) + length(keep)))))
    if (chunk < min(B, threads)) return(NULL)

    allowed <- setdiff(names(formals(frf_many)), c("x", "y", "seeds", "num.threads", "na.action"))
    x <- .forest_covariates(Z, frames)
    args <- vector("list", length(idx))
    for (f in seq_along(idx)) {
        a <- .forest_args(class.methods[idx[f]], classifier.args)
        # A seed in classifier.args is the seed of every fit, and frf() then
        # draws nothing from R's stream.
        seed <- a$seed
        a$seed <- NULL
        if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1L && is.finite(seed) &&
                                seed == round(seed) && abs(seed) <= 2^53))
            return(NULL)
        if (!all(names(a) %in% allowed)) return(NULL)
        # Arguments beyond the defaults: frf_many() must take them. One fit of
        # the data's labels with a fixed seed asks it (no random number drawn).
        if (!is.null(seed) || !identical(a, .forest_args(class.methods[idx[f]]))) {
            probe <- tryCatch(do.call(frf_many, c(list(x = x, y = list(T), num.threads = 1L,
                                                       seeds = if (is.null(seed)) 1 else seed), a)),
                              error = function(e) NULL)
            if (!identical(dim(probe), c(n, K, 1L))) return(NULL)
        }
        args[[f]] <- a
        # The stand-in: draws the forest's seed as frf() does, fits nothing.
        train.methods[[idx[f]]] <- .forest_standin(seed)
    }
    # The loop's record: `b` labellings seen, `done` of them with their forests
    # grown, the labels, seeds and kept predictions of those still waiting,
    # and `out`, the statistics the forests fill in (one row per labelling).
    store <- new.env(parent = emptyenv())
    store$b <- 0L
    store$done <- 0L
    store$T <- list()
    store$kept <- list()
    store$seeds <- matrix(NA_real_, chunk, length(idx))
    store$out <- matrix(NA_real_, B, length(class.methods) + 1L)
    list(idx = idx, args = args, train.methods = train.methods, deferred = deferred, keep = keep,
         cols = c(idx, if (deferred) length(class.methods) + 1L), frf_many = frf_many,
         B = B, chunk = as.integer(chunk), threads = threads, store = store)
}

#' A forest method's stand-in for the loop: the seed its fit would have used
#'
#' `roadrunner::frf()` without a seed draws one from R's stream with
#' `sample.int(.Machine$integer.max, 1L)`; with a seed it draws nothing.
#' @keywords internal
#' @noRd
.forest_standin <- function(seed = NULL) {
    if (is.null(seed))
        return(function(Z, T, frames = NULL) list(seed = as.double(sample.int(.Machine$integer.max, 1L))))
    seed <- as.double(seed)
    function(Z, T, frames = NULL) list(seed = seed)
}

#' One labelling's statistics without its forests
#'
#' What `.getteststat()` does at leaveout = 0, in the same order (every
#' classifier trained, then every prediction, then the statistics), except
#' that a forest method only draws its seed. Records the labels, the seeds and
#' the predictions the ensemble will need; the forests' statistics, and the
#' ensemble's when it averages a forest, are returned as NA and go to the
#' store's `out` once `.forest_batch_grow()` has grown the forests: every
#' `chunk` labellings, and at the last one.
#' @keywords internal
#' @noRd
.forest_batch_collect <- function(Z, T, batch, test.methods, metric, ensemble.metric, frames) {
    classifiers <- .train(Z, T, batch$train.methods, frames = frames)
    n.class <- length(classifiers)
    rval <- rep(NA, n.class + 1)
    class.output <- rep(NA, nrow(Z) * n.class * length(levels(T)))
    dim(class.output) <- c(nrow(Z), n.class, length(levels(T)))
    others <- setdiff(seq_len(n.class), batch$idx)
    for (i in others) class.output[, i, ] <- test.methods[[i]](Z, classifiers[[i]],
                                                             testistrain = TRUE, frames = frames)
    for (i in others) rval[i] <- metric(class.output[, i, ], T)
    if (!batch$deferred) rval[n.class + 1] <- ensemble.metric(class.output, T)
    store <- batch$store
    b <- store$b <- store$b + 1L
    k <- b - store$done
    store$T[[k]] <- T
    store$seeds[k, ] <- vapply(classifiers[batch$idx], function(fit) fit$seed, 0)
    if (length(batch$keep)) store$kept[[k]] <- class.output[, batch$keep, , drop = FALSE]
    if (k == batch$chunk || b == batch$B)
        .forest_batch_grow(Z, batch, metric, ensemble.metric, frames)
    rval
}

#' The forests of the labellings that wait, and the statistics that need them
#'
#' One `roadrunner::frf_many()` call per forest method, then for each
#' labelling the same array of predictions and the same statistics as
#' `.applyclassifiers()`, written to the store's `out` (the forest methods'
#' columns and, when it averages a forest, the ensemble's). The seeds are
#' given, so no random number is drawn.
#' @keywords internal
#' @noRd
.forest_batch_grow <- function(Z, batch, metric, ensemble.metric, frames) {
    store <- batch$store
    m <- store$b - store$done
    n.class <- length(batch$train.methods)
    # The class codes are what a forest sees; the paired test's permuted labels
    # are named "0" and "1" whatever the data's are.
    if (is.null(store$lev)) store$lev <- levels(store$T[[1L]])
    lev <- store$lev
    labels <- lapply(store$T[seq_len(m)], function(t) { levels(t) <- lev; t })
    x <- .forest_covariates(Z, frames)
    prob <- lapply(seq_along(batch$idx), function(f)
        do.call(batch$frf_many, c(list(x = x, y = labels, seeds = store$seeds[seq_len(m), f],
                                       num.threads = batch$threads), batch$args[[f]])))
    for (k in seq_len(m)) {
        T <- store$T[[k]]
        class.output <- rep(NA, nrow(Z) * n.class * length(lev))
        dim(class.output) <- c(nrow(Z), n.class, length(lev))
        if (length(batch$keep)) class.output[, batch$keep, ] <- store$kept[[k]]
        for (f in seq_along(batch$idx)) {
            # Out-of-bag class probabilities, columns in level order. A row
            # that was in every tree's sample has none (NA) and gets equal
            # shares.
            p <- prob[[f]][, , k]
            never <- is.na(p[, 1])
            if (any(never)) p[never, ] <- 1 / ncol(p)
            class.output[, batch$idx[f], ] <- p
        }
        row <- store$done + k
        for (i in batch$idx) store$out[row, i] <- metric(class.output[, i, ], T)
        if (batch$deferred) store$out[row, n.class + 1L] <- ensemble.metric(class.output, T)
    }
    store$done <- store$b
    store$T <- list()
    store$kept <- list()
    invisible(NULL)
}

#' @keywords internal
#' @noRd
.gettrainmethods <-
function (class.methods, classifier.args = list(), leaveout = 0)
{
    train.methods = list()
    for (i in seq_along(class.methods)) train.methods[[i]] = .gettrainmethod(class.methods[i], classifier.args, leaveout)
    return(train.methods)
}

#' @keywords internal
#' @noRd
.train <-
function (trnZ, trnT, train.methods, frames = NULL)
{
    rval = list()
    for (i in seq_along(train.methods)) rval[[i]] = train.methods[[i]](trnZ,
        trnT, frames = frames)
    return(rval)
}

#' Data frames for fitting on all of Z
#'
#' At leaveout = 0 every classifier is fitted and evaluated on all rows of Z,
#' once per permutation. `xy` is `data.frame(T = T, Z)` (its treatment column
#' is replaced on each fit) and `x` is `data.frame(Z)`, built once per call.
#' With `lm = TRUE`, `lm.qr` is the QR of the linear probability model's design
#' matrix (`.lm_matrix()`), the factorization `lm()` would repeat on every fit.
#' @keywords internal
#' @noRd
.fit_frames <- function(Z, T, lm = FALSE, marginal = FALSE, marginal2 = FALSE, bgam = FALSE) {
    frames <- list(xy = data.frame(T = T, Z), x = data.frame(Z))
    if (lm)
        frames$lm.qr <- qr(if (.is_plain_matrix(Z)) cbind(1, Z) else .lm_matrix(Z, .lm_prep(Z)),
                           tol = 1e-07)
    if (marginal) frames$marginal <- .marginal_design(Z)
    if (marginal2) frames$marginal2 <- .marginal2_design(Z)
    if (bgam) frames$bgam <- if (marginal) frames$marginal else .marginal_design(Z)
    frames
}

#' The columns for roadrunner::bgam(), under names of their own: bgam() matches
#' new data by name, and the covariates' names may be missing or repeated.
#' @keywords internal
#' @noRd
.bgam_columns <- function(X) {
    dimnames(X) <- list(NULL, paste0("x", seq_len(ncol(X))))
    X
}

#' Class probabilities from the "bgam" models' fitted ones: one column (two
#' arms: the second arm's) or one per arm, rescaled to sum to one by row.
#' @keywords internal
#' @noRd
.bgam_probs <- function(p, n) {
    dim(p) <- c(n, length(p) / n)
    if (ncol(p) == 1L) return(cbind(1 - p, p))
    p / rowSums(p)
}

#' The "marginal2" classifier's design: second moments of the "marginal" columns
#'
#' The columns are the squares and the pairwise products of the centred,
#' unit-length first-order columns (`.marginal_design()`), themselves centred
#' and scaled to unit length. A product's mean differs between arms when a
#' covariance does, a square's when a variance does. The square of a
#' two-valued column repeats its first moment and is left out. With more than
#' `cap` columns only the squares are kept. `first` and `spec` are what
#' held-out rows need to get the same columns.
#' @keywords internal
#' @noRd
.marginal2_design <- function(Z, cap = 5000L) {
    first <- .marginal_design(Z)
    X <- first$Xs
    q <- ncol(X)
    sq <- which(apply(X, 2L, function(v) length(unique(v)) > 2L))
    ij <- if (q >= 2L && q * (q - 1L) / 2L + length(sq) <= cap) utils::combn(q, 2L) else NULL
    spec <- list(sq = sq, ij = ij)
    P <- .marginal2_columns(X, spec)
    center <- colMeans(P)
    Pc <- sweep(P, 2L, center)
    norm <- sqrt(colSums(Pc^2))
    keep <- norm > 1e-10
    list(Xs = sweep(Pc[, keep, drop = FALSE], 2L, norm[keep], "/"), first = first, spec = spec,
         keep = keep, center = center[keep], norm = norm[keep])
}

#' Squares and pairwise products of the columns of X, laid out by `spec`
#' @keywords internal
#' @noRd
.marginal2_columns <- function(X, spec) {
    cbind(X[, spec$sq, drop = FALSE]^2,
          if (!is.null(spec$ij)) X[, spec$ij[1L, ], drop = FALSE] * X[, spec$ij[2L, ], drop = FALSE])
}

#' How the "marginal" classifier turns each covariate into columns: an
#' unordered factor gives one 0/1 indicator per level, anything else one
#' numeric column (an ordered factor its level number) with missing values at
#' the median, and a covariate with missing values adds a 0/1 indicator of
#' being missing.
#' @keywords internal
#' @noRd
.marginal_prep <- function(Z) {
    if (!is.data.frame(Z)) Z <- data.frame(Z)
    lapply(Z, function(x) {
        if (is.factor(x) && !is.ordered(x))
            return(list(levels = levels(droplevels(x)), na = anyNA(x)))
        fill <- stats::median(as.numeric(x), na.rm = TRUE)
        list(fill = if (is.na(fill)) 0 else fill, na = anyNA(x))
    })
}

#' The "marginal" classifier's columns for the rows of Z, laid out by `prep`
#' @keywords internal
#' @noRd
.marginal_matrix <- function(Z, prep) {
    if (!is.data.frame(Z)) Z <- data.frame(Z)
    cols <- vector("list", length(prep))
    for (j in seq_along(prep)) {
        s <- prep[[j]]; x <- Z[[j]]; miss <- is.na(x)
        if (!is.null(s$levels)) {
            x <- as.character(x)
            out <- vapply(s$levels, function(l) as.numeric(!miss & x == l), numeric(length(x)))
            dim(out) <- c(length(x), length(s$levels))
        } else {
            out <- as.numeric(x)
            out[miss] <- s$fill
        }
        cols[[j]] <- if (s$na) cbind(out, as.numeric(miss)) else out
    }
    do.call(cbind, cols)
}

#' The "marginal" classifier's design for all of Z: its columns centred and
#' scaled to unit length (`Xs`), constant columns dropped (`keep`), and what
#' is needed to give held-out rows the same columns.
#' @keywords internal
#' @noRd
.marginal_design <- function(Z) {
    prep <- .marginal_prep(Z)
    M <- if (.is_plain_matrix(Z)) Z else .marginal_matrix(Z, prep)
    center <- colMeans(M)
    Xc <- sweep(M, 2L, center)
    norm <- sqrt(colSums(Xc^2))
    keep <- norm > 1e-8 * pmax(1, abs(center))
    list(Xs = sweep(Xc[, keep, drop = FALSE], 2L, norm[keep], "/"), prep = prep, keep = keep,
         center = center[keep], norm = norm[keep])
}

#' What the linear probability model needs to turn covariates into a design
#' matrix: per column, the value that replaces a missing one (the median of a
#' numeric column, the most frequent level of a factor: the rule roadrunner's
#' fitters apply) and a factor's levels. A column with nothing to estimate (a
#' factor with one level, a numeric column that is all missing) is dropped.
#' @keywords internal
#' @noRd
.lm_prep <- function(Z) {
    if (!is.data.frame(Z)) Z <- data.frame(Z)
    p <- ncol(Z)
    fill <- vector("list", p); xlev <- vector("list", p); keep <- rep(TRUE, p)
    for (j in seq_len(p)) {
        x <- Z[[j]]
        if (is.factor(x)) {
            tab <- table(droplevels(x))
            if (length(tab) < 2L) { keep[j] <- FALSE; next }
            xlev[[j]] <- names(tab)
            fill[[j]] <- names(tab)[which.max(tab)]
        } else {
            fill[[j]] <- stats::median(x, na.rm = TRUE)
            if (is.na(fill[[j]])) keep[j] <- FALSE
        }
    }
    list(fill = fill, xlev = xlev, keep = keep)
}

#' The linear probability model's design matrix for the rows of Z: intercept,
#' numeric columns, and dummies for every factor (ordered ones are coded as
#' unordered: the fitted values do not depend on the coding). Missing values
#' and factor levels that `prep` has not seen take `prep`'s fill values.
#' @keywords internal
#' @noRd
.lm_matrix <- function(Z, prep) {
    if (!is.data.frame(Z)) Z <- data.frame(Z)
    for (j in which(prep$keep)) {
        x <- Z[[j]]
        if (!is.null(prep$xlev[[j]]))
            x <- factor(as.character(x), levels = prep$xlev[[j]])
        miss <- is.na(x)
        if (any(miss)) x[miss] <- prep$fill[[j]]
        Z[[j]] <- x
    }
    if (!any(prep$keep)) return(matrix(1, nrow(Z), 1L))
    stats::model.matrix(~ ., data = Z[prep$keep])
}

#' The value that replaces a missing one in a column: the median of a numeric
#' column, otherwise the most frequent value (0 when a numeric column is all
#' missing)
#' @keywords internal
#' @noRd
.fill_value <- function(x) {
    if (is.numeric(x)) {
        m <- stats::median(x, na.rm = TRUE)
        return(if (is.na(m)) 0 else m)
    }
    tab <- table(x)
    v <- names(tab)[which.max(tab)]
    if (is.logical(x)) as.logical(v) else v
}

#' The data frame X with each missing value replaced by its column's entry in
#' `fill` (one per column, from `.fill_value()`). A frame without missing
#' values comes back as it is.
#' @keywords internal
#' @noRd
.fill_missing <- function(X, fill) {
    if (!anyNA(X)) return(X)
    for (j in seq_along(X)) {
        miss <- is.na(X[[j]])
        if (any(miss) && length(fill[[j]])) X[[j]][miss] <- fill[[j]]
    }
    X
}

#' Class probabilities from the linear probability model's fitted values: a
#' vector (two arms: the second arm's) or one column per arm. Values are
#' clamped to [0, 1], since a linear fit can leave that range, and rows are
#' rescaled to sum to one.
#' @keywords internal
#' @noRd
.lm_probs <- function(fitted) {
    if (is.null(dim(fitted)) || ncol(fitted) == 1L) {
        p1 <- pmin(pmax(as.numeric(fitted), 0), 1)
        return(cbind(1 - p1, p1))
    }
    prob <- pmin(pmax(fitted, 0), 1)
    prob / rowSums(prob)
}

#' `data.frame(T = T, Z)`, from the prebuilt frame when there is one
#' @keywords internal
#' @noRd
.training_frame <- function(Z, T, frames = NULL) {
    if (is.null(frames)) return(data.frame(T = T, Z))
    xy <- frames$xy
    xy[[1L]] <- T
    xy
}

#' Whether Z is a double matrix without NA, which a classifier can take as it
#' is in place of the model matrix its formula method would build
#' @keywords internal
#' @noRd
.is_plain_matrix <- function(Z) {
    is.matrix(Z) && is.double(Z) && !anyNA(Z)
}

#' The covariates as a data frame: the prebuilt `data.frame(Z)` when there is
#' one, otherwise `convert(Z)`
#' @keywords internal
#' @noRd
.covariate_frame <- function(Z, frames = NULL, convert = data.frame) {
    if (is.null(frames)) convert(Z) else frames$x
}

# Covariates for the ferns: roadrunner's ferns take unordered factors of up to
# 30 levels, so a factor with more levels (a US state, say) becomes one 0/1
# column per level, missing where the factor is missing.
#' @keywords internal
#' @noRd
.ferns_x <- function(X) {
    if (!is.data.frame(X)) return(X)
    big <- vapply(X, function(v) is.factor(v) && !is.ordered(v) && nlevels(v) > 30L, logical(1))
    if (!any(big)) return(X)
    out <- lapply(names(X), function(nm) {
        v <- X[[nm]]
        if (!big[[nm]]) return(stats::setNames(list(v), nm))
        stats::setNames(lapply(levels(v), function(l) as.numeric(v == l)), paste0(nm, "=", levels(v)))
    })
    as.data.frame(unlist(out, recursive = FALSE), check.names = FALSE)
}

# Covariates for the forest backend: a numeric matrix as it is (the forest
# takes missing values), anything else as the covariate data frame.
#' @keywords internal
#' @noRd
.forest_covariates <- function(Z, frames = NULL) {
    if (is.matrix(Z) && is.numeric(Z)) Z else .covariate_frame(Z, frames, data.frame)
}

#' @keywords internal
#' @noRd
.softmax <- function(fern.fit, newdata = NULL){
    if (is.null(newdata)) {
        S <- stats::predict(fern.fit, type = "scores")
    } else {
        S <- stats::predict(fern.fit, data.frame(newdata), type = "scores")
    }
    # Work on the scores as a matrix: the same subtraction, exp, row sum and
    # division as on the data frame, without its per-column Ops methods.
    S <- as.matrix(S)
    rowmax <- S[, 1]
    for (k in seq_len(ncol(S))[-1]) rowmax <- pmax(rowmax, S[, k])
    # max() and pmax() can disagree on rows mixing NA and NaN: take those
    # rows' maximum with max() itself.
    miss <- is.na(rowmax)
    if (any(miss))
        rowmax[miss] <- apply(S[miss, , drop = FALSE], 1, max)
    probs <- exp(S - rowmax)
    probs <- probs / rowSums(probs)
    return(probs)
}
