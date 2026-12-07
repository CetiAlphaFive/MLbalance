# Suppress R CMD check notes for non-standard evaluation in internal functions
utils::globalVariables(c("pkgs", "rng_kind"))

#' (fast) Classification Permutation Test
#'
#' @description
#' Non-parametric test for equality of multivariate distributions. Trains
#' classifiers to distinguish observations by treatment label; if classification
#' beats chance under permutation inference, the null of equal distributions is
#' rejected. Derived from the \code{cpt} package (Gagnon-Bartsch), reworked for
#' speed via \code{ranger}, random ferns, regularized logit (\code{glmnet2}), and
#' an optional \code{mirai} parallel backend.
#'
#' Supported classifiers (\code{class.methods}):
#' \itemize{
#'   \item \code{"ferns"} — random ferns (default; fast, native interactions)
#'   \item \code{"forest"} — ranger random forest
#'   \item \code{"glmnet2"} — elastic-net logit with 2-way interactions (binary only)
#'   \item \code{"lm"} — linear probability model
#'   \item \code{"rpart"} — CART decision tree (Suggests: rpart)
#'   \item \code{"lda"} — linear discriminant analysis (Suggests: MASS)
#'   \item \code{"qda"} — quadratic discriminant analysis (Suggests: MASS)
#'   \item \code{"frf"} — \strong{experimental}: random forest from the
#'     development package \pkg{frf} (not on CRAN; must be installed separately)
#' }
#'
#' The \code{"frf"} backend is experimental and may change or be removed.
#' It grows a probability forest of 100 extremely-randomized trees
#' (\code{probability = TRUE}, \code{splitrule = "extratrees"}), the same
#' kind of forest as the \code{"forest"} backend, and handles missing values
#' and factor covariates itself. Its class probabilities
#' are leaf class proportions averaged over an observation's out-of-bag trees
#' at \code{leaveout = 0}, and over all trees for held-out rows. It needs
#' \pkg{frf} 0.0.4 or later.
#'
#' @param Z The data. An n by p matrix, where n is the number of observations, and p is the number of covariates.
#' @param T The treatment variable. Is converted to a factor; unused factor levels are dropped.
#' @param leaveout The number of observations from each treatment group to include in the test set. If 0, no data is left out and the in-sample test statistic is used. (See note below.) If an integer greater than or equal to 1, the number of observations from each treatment group to leave out. Values between 0 and 1 are converted to \code{ceiling(min(table(T))*leaveout)}. Must be smaller than the smallest treatment group.
#' @param class.methods A character vector of the different classification methods to use. Can be "forest", "ferns", "glmnet2", "lm", "rpart", "lda", "qda", or "frf" (experimental). Default is "ferns" which is fast and handles interactions well. "rpart", "lda", and "qda" require their respective Suggests packages to be installed.
#' @param metric Which test statistic to use. Can be "rate" (classification
#'   accuracy), "mse", "logscore", or "probability". If left \code{NULL} (the
#'   default) the metric is auto-selected: out-of-bag backends ("forest" and
#'   "ferns") at \code{leaveout = 0} use "rate" (the out-of-bag classification
#'   accuracy rate), and every other case uses the softer, recommended
#'   "probability". Pass an explicit value to override. A function taking the
#'   matrix of predicted class probabilities and the treatment factor, and
#'   returning a single number (larger meaning better classification), may also
#'   be supplied.
#' @param ensemble.metric Which test statistic to use for an ensemble classifier composed of all of the individual classifiers. Can be "vote", "mean.mse", "mean.log", or "mean.prob" (default, recommended).
#' @param paired Do a paired permutation test. The data Z must be ordered such that the first observation with T==1 is paired with the first observation with T==2, the second observation with T==1 is paired with the second observation with T==2, etc. This can be accomplished by either letting the first n/2 rows be the treatment observations, and last n/2 rows being the control observations (in the same order), or by using the first two rows for the first pair, the second two rows for the second pair, etc.
#' @param perm.N The number of permutations.
#' @param leaveout.N The number of training set / test set iterations. In each iteration, a random test set is generated. Thus, test sets will typically overlap somewhat. There is one exception: If leaveout = 1 and leaveout.N = n, then a traditional leave-one-out procedure is used (each observation is left out exactly once).
#' @param comb.methods Which of the classifiers to include in the combined, overall p-value. Can be any subset of the classifiers specified in \code{class.methods} in addition to "ensemble" for the ensemble classifier.
#' @param comb.method The method for combining p-values from the individual classifiers in order to produce an overall p-value. The default ("fisher") is recommended. The other possible option is "min" which uses the minimum p-value. Note that in both cases, the combined p-value itself is not returned; rather, the combined p-value is treated as a test statistic, which is itself then subject to permutation analysis; what is returned is the resulting p-value from this analysis. The "fisher" option computes \code{mean(log(p))}, a monotone transformation of the classical Fisher statistic; since comparison is against a permutation null rather than chi-squared, the scaling is immaterial.
#' @param R.seed Random seed for R's set.seed (for reproducibility).
#' @param ranger.seed Deprecated and ignored. Reproducibility is controlled by
#'   \code{R.seed}; to fix ranger's own seed, pass
#'   \code{classifier.args = list(seed = ...)}.
#' @param parallel Logical. If TRUE, uses mirai for parallel processing across permutations.
#'   Results are identical to \code{parallel = FALSE} for the same \code{R.seed}. Workers run
#'   in a private mirai compute profile, so daemons you have set up yourself are left untouched.
#'   Ignored (permutations run sequentially) when \code{paired = TRUE}.
#' @param alpha Significance level for pass/fail determination. Default is 0.05, which is appropriate for experimental contexts where even slight classification ability is concerning. For observational studies, a lower threshold may be more appropriate.
#' @param progress Logical. If TRUE, displays a progress bar during permutation testing.
#'   Defaults to \code{interactive()}.
#' @param classifier.args Optional named list of hyperparameters forwarded to the
#'   classifier training functions. Supported keys: \code{num.trees} (for ranger forest
#'   and for the experimental frf forest, default 100; other \code{frf::frf} arguments
#'   except \code{alpha} are forwarded to frf too), \code{ferns} (number of ferns for rFerns, default 500),
#'   \code{depth} (fern depth for rFerns, default 5), \code{nfolds} (for cv.glmnet,
#'   default 5), \code{alpha} (elastic net mixing for cv.glmnet, default 0.5),
#'   \code{cp} (rpart complexity parameter, default 0.01), \code{minbucket}
#'   (rpart minimum leaf size, default 7). LDA and QDA take no tunable
#'   hyperparameters in this wrapper.
#'   For \code{class.methods = "forest"}, any argument accepted by
#'   \code{ranger::ranger} may additionally be supplied (e.g. \code{splitrule},
#'   \code{num.random.splits}, \code{min.node.size}, \code{sample.fraction},
#'   \code{replace}); keys not recognized by \code{ranger} are ignored for the
#'   forest backend, and \code{formula}, \code{data}, \code{x}, \code{y},
#'   \code{probability} and \code{num.threads} are set internally. The forest backend defaults to 100 extremely-randomized trees
#'   (\code{splitrule = "extratrees"}, \code{num.random.splits = 1}); it
#'   automatically falls back to \code{splitrule = "gini"} when the data contain
#'   missing values (extratrees cannot handle \code{NA}) and the user has not set a
#'   splitrule. \code{write.forest} is managed automatically and cannot be
#'   overridden: it is \code{FALSE} when \code{leaveout = 0} (the out-of-bag path
#'   stores no forest) and \code{TRUE} otherwise.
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
    ensemble.metric = "mean.prob", paired = FALSE, clusters = NULL, blocks = NULL,
    perm.N = 1000,
    leaveout.N = 100, comb.methods = c(class.methods, "ensemble"),
    comb.method = "fisher", R.seed = 1995, ranger.seed = 1995, parallel = FALSE,
    alpha = 0.05, progress = interactive(), classifier.args = list())
{
    # Save and restore RNG state
    old_seed <- .save_rng_state()
    on.exit(.restore_rng_state(old_seed), add = TRUE)

    # Check required packages based on what's needed
    if (parallel && !requireNamespace("mirai", quietly = TRUE)) {
        stop("Package 'mirai' is required for parallel processing.", call. = FALSE)
    }
    if ("ferns" %in% class.methods && !requireNamespace("rFerns", quietly = TRUE)) {
        stop("Package 'rFerns' is required for ferns classifier.", call. = FALSE)
    }
    if ("forest" %in% class.methods) {
        if (!requireNamespace("ranger", quietly = TRUE)) {
            stop("Package 'ranger' is required for forest classifier.", call. = FALSE)
        }
    }
    if ("glmnet2" %in% class.methods && !requireNamespace("glmnet", quietly = TRUE)) {
        stop("Package 'glmnet' is required for glmnet2 classifier.", call. = FALSE)
    }
    if ("rpart" %in% class.methods && !requireNamespace("rpart", quietly = TRUE)) {
        stop("Package 'rpart' is required for rpart classifier.", call. = FALSE)
    }
    if (any(c("lda", "qda") %in% class.methods) && !requireNamespace("MASS", quietly = TRUE)) {
        stop("Package 'MASS' is required for lda / qda classifiers.", call. = FALSE)
    }
    if ("frf" %in% class.methods) {
        if (!requireNamespace("frf", quietly = TRUE))
            stop("Package 'frf' is required for the experimental frf classifier. It is a development package that is not on CRAN and must be installed separately.", call. = FALSE)
        if (utils::packageVersion("frf") < "0.0.4")
            stop("The experimental frf classifier needs frf 0.0.4 or later (probability forests); the installed version is ",
                 as.character(utils::packageVersion("frf")), ".", call. = FALSE)
    }
    if (!missing(ranger.seed))
        warning("'ranger.seed' is deprecated and has no effect; reproducibility is controlled by 'R.seed'. ",
                "To set ranger's own seed use classifier.args = list(seed = ...).", call. = FALSE)
    # Input validation
    if (!is.numeric(leaveout) || length(leaveout) != 1L || is.na(leaveout) || leaveout < 0)
        stop("leaveout must be a single non-negative number.", call. = FALSE)
    if (!is.matrix(Z) && !is.data.frame(Z))
        stop("Z must be a matrix or data frame.", call. = FALSE)
    if (!is.numeric(perm.N) || length(perm.N) != 1L || is.na(perm.N) || perm.N < 1)
        stop("perm.N must be a positive integer.", call. = FALSE)
    if (length(T) != nrow(Z))
        stop("T must have the same length as the number of rows of Z.", call. = FALSE)
    if (any(is.na(Z)))
        warning("Z contains NA or NaN values. Results may be unreliable; consider imputing before running fastcpt().", call. = FALSE)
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

    # Convert character/Date/logical columns for rFerns/ranger (require numeric or factor)
    if (is.matrix(Z) && is.logical(Z)) storage.mode(Z) <- "numeric"
    if (is.data.frame(Z)) {
      for (j in seq_along(Z)) {
        if (is.character(Z[[j]])) Z[[j]] <- as.factor(Z[[j]])
        if (is.logical(Z[[j]])) Z[[j]] <- as.numeric(Z[[j]])
        if (inherits(Z[[j]], "Date") || inherits(Z[[j]], "POSIXt")) Z[[j]] <- as.numeric(Z[[j]])
      }
    }

    # The model frames built for training put the treatment in a column named
    # "T"; rename a covariate of that name so the two cannot be confused.
    if ("T" %in% colnames(Z))
        colnames(Z)[colnames(Z) == "T"] <- make.unique(c(colnames(Z), "T.covariate"))[ncol(Z) + 1L]

    # rFerns hard limit: unordered factors with >30 levels
    if ("ferns" %in% class.methods && is.data.frame(Z)) {
      high_card <- vapply(Z, function(x) is.factor(x) && !is.ordered(x) && nlevels(x) > 30, logical(1))
      if (any(high_card)) {
        stop(sprintf(
          "rFerns requires unordered factors with <= 30 levels. Offending covariate(s): %s. Collapse levels, convert to ordered factor, or use class.method = 'forest'.",
          paste(names(Z)[high_card], collapse = ", ")), call. = FALSE)
      }
    }

    .validate_clusters_blocks(clusters, blocks, length(T), paired)
    if (!is.null(clusters)) .validate_clusters_treatment(T, clusters)

    # Drop unused factor levels: an empty class would otherwise be scored as a
    # treatment arm (e.g. a multi-arm factor subset to two arms).
    T = droplevels(as.factor(T))
    if (nlevels(T) < 2L)
        stop("T must have at least two distinct values.", call. = FALSE)
    set.seed(R.seed)
    train.methods = .gettrainmethods(class.methods, classifier.args, leaveout)
    test.methods = .gettestmethods(class.methods)
    # Auto-select the test statistic when the user leaves `metric` unset.
    # Out-of-bag backends (forest, ferns, frf) at leaveout = 0 use the OOB
    # classification accuracy "rate" (matching cpt's OOB-rate behaviour);
    # everything else defaults to the softer, recommended "probability".
    if (is.null(metric)) {
        oob.default <- (leaveout == 0) && all(class.methods %in% c("forest", "ferns", "frf"))
        metric <- if (oob.default) "rate" else "probability"
    }
    metric_name <- if (is.character(metric)) metric else "custom"
    if (is.character(metric))
        metric = .getmetric(metric)
    if (is.character(ensemble.metric))
        ensemble.metric = .getensemble.metric(ensemble.metric)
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
    frames <- if (leaveout == 0) .fit_frames(Z, T, lm = "lm" %in% class.methods) else NULL

    # Get test statistic for real data
    teststat <- .getteststat(Z, T, leaveout, train.methods, test.methods, metric, ensemble.metric, leaveout.N,
                             frames = frames)

    if (paired) {
        # Note: paired permutation test does not support parallel execution.
        # If parallel = TRUE with paired = TRUE, permutations run sequentially.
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
            nulldist[i, ] = .getteststat(Z, newT, leaveout, train.methods,
                test.methods, metric, ensemble.metric, leaveout.N, frames = frames)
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

        if (parallel) {
            # Chunk permutations across workers (1 chunk per core, not 1 perm per task)
            n_workers <- parallel::detectCores() - 1L
            if (is.na(n_workers) || n_workers < 1L) n_workers <- 1L
            n_workers <- max(1L, min(n_workers, perm.N))
            chunk_ids <- split(seq_len(perm.N), ceiling(seq_len(perm.N) * n_workers / perm.N))

            # Private compute profile: leaves any daemons the user has set up alone
            mirai::daemons(n_workers, dispatcher = FALSE, .compute = "fastcpt")
            on.exit(mirai::daemons(0, .compute = "fastcpt"), add = TRUE)

            # Each worker processes a chunk of pre-generated permutations
            results <- mirai::mirai_map(chunk_ids, function(ids) {
                # Load packages in worker
                for (pkg in pkgs) require(pkg, character.only = TRUE, quietly = TRUE)
                # Prevent ranger thread oversubscription inside workers
                options(fastcpt.num.threads = 1L)
                # Daemons start with their own RNG kind; match the calling
                # session so set.seed() below reproduces the serial streams.
                do.call(RNGkind, as.list(rng_kind))

                out <- matrix(NA, length(ids), length(train.methods) + 1)
                for (j in seq_along(ids)) {
                    set.seed(perm_seeds[ids[j]])
                    out[j, ] <- .getteststat(Z, perm_Ts[[ids[j]]], leaveout, train.methods,
                        test.methods, metric, ensemble.metric, leaveout.N, frames = frames)
                }
                out
            }, Z = Z, frames = frames, leaveout = leaveout, train.methods = train.methods,
               test.methods = test.methods, metric = metric,
               ensemble.metric = ensemble.metric, leaveout.N = leaveout.N,
               .getteststat = .getteststat, .train = .train,
               .applyclassifiers = .applyclassifiers, .softmax = .softmax,
               pkgs = .packages(), perm_Ts = perm_Ts, perm_seeds = perm_seeds,
               rng_kind = RNGkind(), .compute = "fastcpt")[]

            # A failed worker returns an error value instead of a matrix; stop
            # (as the serial path does) rather than fill nulldist with it.
            failed <- vapply(results, mirai::is_error_value, logical(1))
            if (any(failed))
                stop("fastcpt() parallel worker failed: ",
                     as.character(results[[which(failed)[1L]]]), call. = FALSE)

            # Reassemble results
            for (k in seq_along(chunk_ids)) {
                nulldist[chunk_ids[[k]], ] <- results[[k]]
            }
        } else {
            if (progress) pb <- utils::txtProgressBar(min = 0, max = perm.N, style = 3)
            for (i in seq_len(perm.N)) {
                set.seed(perm_seeds[i])
                nulldist[i, ] = .getteststat(Z, perm_Ts[[i]], leaveout, train.methods,
                    test.methods, metric, ensemble.metric, leaveout.N, frames = frames)
                if (progress) utils::setTxtProgressBar(pb, i)
            }
            if (progress) close(pb)
        }
    }
    pvals = rep(NA, ncol(nulldist))
    names(pvals) = colnames(nulldist)
    nullpvaldist = matrix(NA, perm.N, ncol(nulldist))
    colnames(nullpvaldist) = names(pvals)
    # Compute p-values with +1 correction to avoid p = 0 (Phipson & Smyth 2010)
    for (method.i in seq_len(ncol(nulldist))) {
        pvals[method.i] = (sum(nulldist[, method.i] >= teststat[method.i]) + 1) / (perm.N + 1)
        nullpvaldist[, method.i] = 1 - (rank(nulldist[, method.i],
            ties.method = "min") - 1)/perm.N
    }
    nullcombpvaldist = apply(nullpvaldist[, comb.methods, drop = FALSE],
        1, comb.method)
    pval = (sum(nullcombpvaldist <= comb.method(pvals[comb.methods])) + 1) / (perm.N + 1)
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
            class.methods = class.methods, metric = metric,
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
function (method)
{
    if (method == "forest") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain)
                return(classifier$predictions)
            if (is.null(colnames(Z)))
                colnames(Z) <- classifier$forest$independent.variable.names
            return(stats::predict(classifier, Z)$predictions)
        }
    }
    else if (method == "ferns") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain)
                return(.softmax(classifier))
            else return(.softmax(classifier, Z))
        }
    }
    else if (method == "glmnet2") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            X <- stats::model.matrix(~.^2, data = .covariate_frame(Z, frames, as.data.frame))[, -1, drop = FALSE]

            # ensure test matrix matches training columns
            miss <- setdiff(classifier$cols, colnames(X))
            if (length(miss)) {
                X <- cbind(X, matrix(0, nrow(X), length(miss),
                                     dimnames = list(NULL, miss)))
            }
            X <- X[, classifier$cols, drop = FALSE]

            p1 <- as.numeric(stats::predict(classifier$fit, newx = X,
                                             s = "lambda.min",
                                             type = "response"))
            cbind(1 - p1, p1)
        }
    }
    else if (method == "lm") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # Fitted values from the design matrix factored once per call.
            if (!is.null(classifier$fitted)) {
                p1 <- pmin(pmax(classifier$fitted, 0), 1)
                return(cbind(1 - p1, p1))
            }
            fit <- classifier$fit
            # At leaveout = 0 the test rows are the training rows: when lm kept
            # every row and the fit is of full rank, its fitted values are the
            # predictions, without rebuilding the model frame and matrix.
            if (testistrain && is.null(fit$na.action) &&
                fit$rank == length(fit$coefficients)) {
                p1 <- pmin(pmax(as.numeric(fit$fitted.values), 0), 1)
                return(cbind(1 - p1, p1))
            }
            X <- .covariate_frame(Z, frames, as.data.frame)
            # Align columns with training data
            miss <- setdiff(classifier$cols, colnames(X))
            if (length(miss)) {
                for (m in miss) X[[m]] <- 0
            }
            X <- X[, classifier$cols, drop = FALSE]
            p1 <- stats::predict(classifier$fit, newdata = X)
            # Clamp to [0,1] — LPM can exceed bounds
            p1 <- pmin(pmax(as.numeric(p1), 0), 1)
            cbind(1 - p1, p1)
        }
    }
    else if (method == "rpart") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # rpart predict with type = "prob" returns matrix in factor-level order
            stats::predict(classifier, newdata = .covariate_frame(Z, frames, data.frame), type = "prob")
        }
    }
    else if (method == "lda") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            # cpt-style: predict$posterior is K-column probability matrix in level order
            # A fit without terms was made on the matrix Z itself.
            if (is.null(classifier$terms))
                return(stats::predict(classifier, newdata = Z)$posterior)
            stats::predict(classifier, newdata = .covariate_frame(Z, frames, data.frame))$posterior
        }
    }
    else if (method == "qda") {
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            stats::predict(classifier, newdata = .covariate_frame(Z, frames, data.frame))$posterior
        }
    }
    else if (method == "frf") {
        # Experimental. Out-of-bag class probabilities on the training rows,
        # probabilities from all trees for held-out rows.
        rval = function(Z, classifier, testistrain = FALSE, frames = NULL) {
            if (testistrain && !is.null(classifier$oob.prob))
                return(classifier$oob.prob)
            n_threads <- getOption("fastcpt.num.threads", parallel::detectCores() - 1L)
            stats::predict(classifier, .frf_covariates(Z, frames), type = "prob",
                           num.threads = n_threads)$predictions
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
function (class.methods)
{
    test.methods = list()
    for (i in seq_along(class.methods)) test.methods[[i]] = .gettestmethod(class.methods[i])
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
    if (method == "forest") {
        ranger_keys <- names(formals(ranger::ranger))
        user_args <- as.list(classifier.args[intersect(names(classifier.args), ranger_keys)])
        user_args <- user_args[setdiff(names(user_args), "write.forest")]
        user_set_splitrule <- "splitrule" %in% names(user_args)
        forest_defaults <- list(
            num.trees         = 100L,
            splitrule         = "extratrees",
            num.random.splits = 1L,
            write.forest      = (leaveout != 0)   # OOB path (leaveout==0) needs no stored forest
        )
        ranger_args <- utils::modifyList(forest_defaults, user_args)
        ranger_args <- ranger_args[setdiff(names(ranger_args),
                          c("formula", "data", "probability", "num.threads", "x", "y"))]
        # At leaveout = 0 only the OOB predictions are used: fit on the level
        # codes of T, which ranger grows into the same probability forest as
        # the factor without its per-fit factor handling. A factor is kept
        # where ranger reads its levels: predict() on a stored forest
        # (leaveout > 0), class.weights (checked against nlevels(y)) and
        # respect.unordered.factors (recodes covariates by the response).
        codes_y <- leaveout == 0 &&
            !any(c("class.weights", "respect.unordered.factors") %in% names(user_args))
        rval = function(Z, T, frames = NULL) {
            n_threads <- getOption("fastcpt.num.threads", parallel::detectCores() - 1L)
            args_i <- ranger_args
            # ranger's extratrees splitrule cannot handle missing values; fall back to
            # gini (NA-capable) when the data has NAs and the user did not pick a splitrule.
            if (!user_set_splitrule && identical(args_i$splitrule, "extratrees") && anyNA(Z)) {
                args_i$splitrule <- "gini"
                args_i$num.random.splits <- NULL
            }
            if (!codes_y)
                return(do.call(ranger::ranger, c(
                    list(formula = T ~ ., data = .training_frame(Z, T, frames),
                         probability = TRUE, num.threads = n_threads),
                    args_i)))
            # The x/y interface on the covariate data frame (the columns
            # `T ~ .` selects, in the same order). ranger names the
            # probability columns by the codes in order of first appearance;
            # put them back in level order, as it does for a factor.
            y <- as.integer(T)
            fit <- do.call(ranger::ranger, c(
                list(x = .covariate_frame(Z, frames, data.frame), y = y,
                     probability = TRUE, num.threads = n_threads),
                args_i))
            pred <- fit$predictions[, match(seq_len(nlevels(T)), unique(y)), drop = FALSE]
            colnames(pred) <- levels(T)
            fit$predictions <- pred
            fit
        }
    }
    else if (method == "ferns") {
        n_ferns <- if (!is.null(classifier.args$ferns)) classifier.args$ferns else 500L
        fern_depth <- if (!is.null(classifier.args$depth)) classifier.args$depth else 5L
        rval = function(Z, T, frames = NULL) {
            # rFerns' x/y interface on the covariate frame: its formula
            # method would rebuild this same frame and response from
            # data.frame(T = T, Z).
            return(rFerns::rFerns(x = .covariate_frame(Z, frames, data.frame), y = T,
                                  importance = "none", ferns = n_ferns, depth = fern_depth))
        }
    }
    else if (method == "glmnet2") {
        n_folds <- if (!is.null(classifier.args$nfolds)) classifier.args$nfolds else 5L
        en_alpha <- if (!is.null(classifier.args$alpha)) classifier.args$alpha else 0.5
        rval = function(Z, T, frames = NULL) {
            if (length(levels(T)) != 2)
                stop("glmnet2 supports binary T only.")
            X <- stats::model.matrix(~.^2, data = .covariate_frame(Z, frames, as.data.frame))[, -1, drop = FALSE]
            y <- as.integer(T) - 1L
            fit <- glmnet::cv.glmnet(x = X, y = y, family = "binomial",
                                      alpha = en_alpha, nfolds = n_folds)
            list(fit = fit, cols = colnames(X))
        }
    }
    else if (method == "lm") {
        rval = function(Z, T, frames = NULL) {
            if (length(levels(T)) != 2)
                stop("lm supports binary T only.")
            # At leaveout = 0 only the response changes between fits: take the
            # fitted values from the QR of cbind(1, Z) that .fit_frames()
            # factored once, the same LINPACK least squares lm() runs.
            if (!is.null(frames$lm.qr)) {
                y <- as.integer(T) - 1
                return(list(fitted = as.numeric(y - qr.resid(frames$lm.qr, y))))
            }
            X <- .covariate_frame(Z, frames, as.data.frame)
            cols <- colnames(X)
            # Keep the response inside the data under a reserved name, so a
            # covariate that happens to be called `y` cannot stand in for it.
            X[[".fastcpt.y"]] <- as.integer(T) - 1L
            fit <- stats::lm(.fastcpt.y ~ ., data = X)
            list(fit = fit, cols = cols)
        }
    }
    else if (method == "rpart") {
        cp_val    <- if (!is.null(classifier.args$cp)) classifier.args$cp else 0.01
        minbucket <- if (!is.null(classifier.args$minbucket)) classifier.args$minbucket else 7L
        rval = function(Z, T, frames = NULL) {
            rpart::rpart(T ~ ., data = .training_frame(Z, T, frames),
                         method = "class",
                         control = rpart::rpart.control(cp = cp_val, minbucket = minbucket))
        }
    }
    else if (method == "lda") {
        rval = function(Z, T, frames = NULL) {
            gn <- length(levels(T))
            # A double matrix without NA is the matrix the formula method would
            # build from it: fit on it directly and skip the model frame. Data
            # frames (factor columns) and NA (dropped by na.omit) keep the
            # formula path.
            if (.is_plain_matrix(Z))
                return(MASS::lda(Z, grouping = T, prior = rep(1 / gn, gn),
                                 tol = 1e-05))
            MASS::lda(T ~ ., data = .training_frame(Z, T, frames),
                      prior = rep(1 / gn, gn), tol = 1e-05)
        }
    }
    else if (method == "qda") {
        rval = function(Z, T, frames = NULL) {
            gn <- length(levels(T))
            MASS::qda(T ~ ., data = .training_frame(Z, T, frames),
                      prior = rep(1 / gn, gn))
        }
    }
    else if (method == "frf") {
        # Experimental: frf is a development package that is not on CRAN.
        # `alpha` is not forwarded: classifier.args uses it for cv.glmnet's
        # mixing parameter, and frf's `alpha` means something else.
        frf_keys <- setdiff(names(formals(frf::frf)),
                            c("formula", "data", "x", "y", "num.threads", "oob.error",
                              "write.forest", "alpha"))
        user_args <- as.list(classifier.args[intersect(names(classifier.args), frf_keys)])
        # A probability forest of extremely-randomized trees by default, as
        # the ranger backend grows; frf then uses a minimum node size of 10
        # and one random split per candidate variable. frf's extratrees takes
        # missing values, so there is no fallback to gini.
        frf_args <- utils::modifyList(list(num.trees = 100L, probability = TRUE,
                                           splitrule = "extratrees"), user_args)
        rval = function(Z, T, frames = NULL) {
            n_threads <- getOption("fastcpt.num.threads", parallel::detectCores() - 1L)
            fit <- do.call(frf::frf, c(
                list(x = .frf_covariates(Z, frames), y = T, num.threads = n_threads,
                     oob.error = (leaveout == 0),
                     write.forest = (leaveout != 0)),   # OOB path needs no stored forest
                frf_args))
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
    else {
        stop("Unknown classification method: ", method, call. = FALSE)
    }
    return(rval)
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
#' With `lm = TRUE` and a double matrix Z without NA, `lm.qr` is the QR of the
#' design matrix `cbind(1, Z)` that `lm()` would factor on every fit, kept only
#' when it is of full rank (otherwise the lm backend calls `lm()` itself).
#' @keywords internal
#' @noRd
.fit_frames <- function(Z, T, lm = FALSE) {
    frames <- list(xy = data.frame(T = T, Z), x = data.frame(Z))
    if (lm && .is_plain_matrix(Z)) {
        lm.qr <- qr(cbind(1, Z), tol = 1e-07)
        if (lm.qr$rank == ncol(lm.qr$qr)) frames$lm.qr <- lm.qr
    }
    frames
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

# Covariates for the experimental frf backend: a numeric matrix as it is
# (frf takes missing values), anything else as the covariate data frame.
#' @keywords internal
#' @noRd
.frf_covariates <- function(Z, frames = NULL) {
    if (is.matrix(Z) && is.numeric(Z)) Z else .covariate_frame(Z, frames, data.frame)
}

#' @keywords internal
#' @noRd
.softmax <- function(fern.fit, newdata = NULL){
    if (is.null(newdata)) {
        S <- stats::predict(fern.fit, scores = TRUE)
    } else {
        S <- stats::predict(fern.fit, data.frame(newdata), scores = TRUE)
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
