# Suppress R CMD check notes for non-standard evaluation
utils::globalVariables(c("estimator", "estimate", "val", ".dist", "arm", "comparison",
                         "testval", "pval", "status_text", "color",
                         "weight", "arm_group", "mean_control", "mean_treated"))

#' Complete Balance Assessment and Treatment Effect Estimation
#'
#' @description
#' A unified function for covariate balance assessment and treatment effect estimation.
#' Combines a formal balance test (via classification permutation test), visual diagnostics
#' (propensity score distributions), and treatment effect estimates using both difference-in-means
#' and AIPW (augmented inverse propensity weighting).
#'
#' Supports both binary and multi-arm treatments. For multi-arm treatments, pairwise comparisons
#' are made between each treatment arm and the control group.
#'
#' @param Y Outcome vector (numeric) or \code{NULL}. If \code{NULL}, treatment effect
#'   estimation (and the treatment effect plot) is skipped.
#' @param W Treatment assignment vector. Can be binary (0/1, logical) or multi-arm (factor, character, or integer with >2 levels).
#' @param X Pre-treatment covariate matrix or data frame.
#' @param alpha Significance level for balance test. Default is 0.05.
#' @param perm.N Number of permutations for the balance test. Default is 1000.
#' @param class.method Classification method for balance test. Can be "ferns" (default),
#'   "forest", "forest.gini", "glmnet2", "lm", "rpart", "lda", or "qda". See \code{\link{fastcpt}}
#'   for the authoritative list and details on each backend. To use an ensemble of
#'   classifiers, pass \code{fastcpt.args = list(class.methods = c("ferns", "forest"))}.
#' @param seed Random seed for reproducibility. Default is 1995.
#' @param control Optional. The value in \code{W} to use as the control group. If \code{NULL} (default),
#'   the first factor level is used as control. A message is displayed indicating the control assumption.
#' @param clusters Optional vector of cluster identifiers (same length as \code{W}). When provided,
#'   permutations in the balance test shuffle treatment labels at the cluster level, and treatment
#'   effect standard errors use cluster-robust variance estimators. Treatment must be constant
#'   within each cluster.
#' @param blocks Optional vector of block identifiers (same length as \code{W}). When provided,
#'   permutations in the balance test are restricted to within each block, the
#'   difference-in-means is the blocked estimator, and propensity scores start from the
#'   treated share of units within each block (see Details). If \code{clusters} is also
#'   given, each cluster must lie within a single block.
#' @param num.trees Number of trees in the causal forests used for treatment
#'   effect estimation. Default is 2000.
#' @param overlap.threshold Numeric vector of length 2 giving the lower and upper propensity
#'   score thresholds for flagging overlap issues. Default is \code{c(0.05, 0.95)}.
#'   When any propensity scores fall outside these bounds, overlap-weighted estimates
#'   are automatically computed.
#' @param pscore.bounds Numeric vector of length 2, strictly inside (0, 1), giving the
#'   lower and upper bounds applied to the estimated propensity scores before they are
#'   used as weights. Default is \code{c(0.01, 0.99)}, which caps inverse propensity
#'   weights at 100. A warning is issued when any score is moved.
#' @param fastcpt.args A named list of additional arguments to pass to \code{\link{fastcpt}}.
#'   For example, \code{fastcpt.args = list(metric = "probability", leaveout = 0.2)}.
#'   You can also pass classifier-specific hyperparameters through this list, e.g.,
#'   \code{fastcpt.args = list(classifier.args = list(num.trees = 1000))} for the forest,
#'   \code{list(classifier.args = list(ferns = 1000))} for the ferns, or
#'   \code{list(classifier.args = list(nfolds = 10))} for the elastic net.
#'   You can also use this to run an ensemble of classifiers:
#'   \code{fastcpt.args = list(class.methods = c("ferns", "forest"))}.
#'   \code{Z}, \code{T}, \code{clusters} and \code{blocks} cannot be set here (use
#'   \code{W}, \code{X}, \code{clusters} and \code{blocks}). An \code{alpha} given
#'   here takes precedence over the \code{alpha} argument.
#'
#' @details
#' Propensity scores are out-of-bag predictions from an honest, tuned
#' \code{roadrunner::boosted_regression_frf}. When \code{blocks} is supplied, assignment
#' probabilities differ across blocks by design, so the propensity score is instead
#' the treated share of units within the block plus an honest
#' \code{roadrunner::frf} regression-forest estimate of covariate-driven deviations from that
#' share. Neither model is constrained to \code{[0, 1]}, so scores are bounded to
#' \code{pscore.bounds} before they enter the IPW and AIPW estimators. The outcome
#' model is also a tuned \code{roadrunner::boosted_regression_frf}.
#'
#' In small samples the forest-based estimates are unreliable. When the smaller
#' arm of a comparison has fewer than 20 units, \code{balance()} warns that the
#' IPW and AIPW estimates can be far from the truth and that the difference in
#' means is the safer estimate. The balance test is not affected.
#'
#' \code{summary()} compares the four estimators descriptively, reporting each
#' difference divided by the two estimators' combined standard error
#' (\code{sqrt(SE1^2 + SE2^2)}). The estimators are positively correlated, so
#' this ratio is conservative. These are not formal tests.
#'
#' @return A list of class "balance" containing:
#' \item{balance_test}{The \code{\link{fastcpt}} result (p-value, test statistic, null distribution). For multi-arm treatments this is a single joint K-class test.}
#' \item{dim}{Difference-in-means estimate with standard error and confidence interval (only if \code{Y} is provided). For multi-arm, a named list.}
#' \item{ipw}{IPW estimate using the estimated propensity scores, with SE and CI (only if \code{Y} is provided). For multi-arm, a named list.}
#' \item{aipw}{AIPW (doubly robust) estimate from causal forest (with propensity weighting) with standard error and CI (only if \code{Y} is provided). For multi-arm, a named list.}
#' \item{oadj}{Outcome-adjusted estimate from causal forest (no propensity weighting) with SE and CI (only if \code{Y} is provided). For multi-arm, a named list.}
#' \item{passed}{Logical indicating whether the balance test passed (for multi-arm, the joint test).}
#' \item{alpha}{The significance level used.}
#' \item{cf}{The fitted causal forest(s), of class \code{causal_frf}, with \code{print} and \code{predict} methods (only if \code{Y} is provided). For multi-arm, a named list.}
#' \item{imp.predictors}{Variable importance scores from the propensity model, computed via \code{\link{vip}}. For multi-arm, a named list.}
#' \item{control}{The control level used.}
#' \item{arms}{Character vector of treatment arm names (excluding control).}
#' \item{multiarm}{Logical indicating whether this is a multi-arm analysis.}
#' \item{overlap_flag}{Logical indicating whether overlap issues were detected (scores outside \code{overlap.threshold}, counted before bounding).}
#' \item{overlap}{Overlap-weighted estimates (if \code{overlap_flag} is \code{TRUE}).}
#' \item{n_extreme}{Number of observations with extreme propensity scores.}
#' \item{pscores_real}{Propensity scores from the real treatment assignment, bounded to \code{pscore.bounds}. For multi-arm, a named list.}
#' \item{pscores_null}{Propensity scores from a permuted treatment assignment. For multi-arm, a named list.}
#' \item{pscores_arm}{Arm membership (0 = control, 1 = treated) aligned with \code{pscores_real}. For multi-arm, a named list.}
#' \item{n}{Number of observations.}
#' \item{n_treated}{Number of treated units (binary case).}
#' \item{n_control}{Number of control units (binary case).}
#' \item{n_per_arm}{Named list with the control and treated sample sizes of each pairwise comparison (multi-arm case).}
#' \item{clusters}{Cluster identifiers (if provided).}
#' \item{blocks}{Block identifiers (if provided).}
#' \item{overlap.threshold}{The overlap thresholds used.}
#' \item{pscore.bounds}{The propensity score bounds used.}
#'
#' @examples
#' \donttest{
#' # Generate example data (binary treatment)
#' n <- 500
#' p <- 10
#' X <- matrix(rnorm(n * p), n, p)
#' W <- rbinom(n, 1, 0.5)
#' Y <- W * 0.5 + X[,1] * 0.3 + rnorm(n)
#'
#' # Run complete balance assessment
#' result <- balance(Y, W, X)
#' result
#' summary(result)
#' plot(result)
#'
#' # Multi-arm example
#' W_multi <- sample(c("Control", "Treatment A", "Treatment B"), n, replace = TRUE)
#' Y_multi <- (W_multi == "Treatment A") * 0.3 + (W_multi == "Treatment B") * 0.6 + rnorm(n)
#' result_multi <- balance(Y_multi, W_multi, X, control = "Control")
#' plot(result_multi)
#' }
#'
#' @export
balance <- function(Y = NULL, W, X, alpha = 0.05, perm.N = 1000, class.method = "ferns", seed = 1995,
                    control = NULL, clusters = NULL, blocks = NULL,
                    num.trees = 2000, overlap.threshold = c(0.05, 0.95),
                    pscore.bounds = c(0.01, 0.99),
                    fastcpt.args = list()) {

  # Save and restore RNG state
  old_seed <- .save_rng_state()
  on.exit(.restore_rng_state(old_seed), add = TRUE)


  # Input validation
  if (!is.matrix(X) && !is.data.frame(X))
    stop("X must be a matrix or data frame.", call. = FALSE)
  if (ncol(X) < 1)
    stop("X must have at least one column.", call. = FALSE)
  if (!is.character(class.method) || length(class.method) != 1L)
    stop("class.method must be a single string. For an ensemble of classifiers use fastcpt.args = list(class.methods = c(...)).",
         call. = FALSE)
  if (!is.null(control) && length(control) != 1L)
    stop("control must be a single value of W.", call. = FALSE)
  W_levels <- unique(W)
  n_arms <- length(W_levels)

  if (n_arms < 2) stop("W must have at least 2 unique values.", call. = FALSE)
  if (length(W) != nrow(X)) {
    stop("W and X must have the same number of observations.", call. = FALSE)
  }
  # NA/NaN checks
  if (any(is.na(W)))
    stop("W contains NA values.", call. = FALSE)
  if (any(is.na(as.matrix(X))))
    warning("X contains NA or NaN values. Results may be unreliable; consider imputing before running balance().", call. = FALSE)

  # Inf check — catches log(0), 1/0, etc.
  X_df_tmp <- as.data.frame(X)
  num_cols <- vapply(X_df_tmp, is.numeric, logical(1))
  if (any(num_cols) && any(is.infinite(as.matrix(X_df_tmp[num_cols]))))
    stop("X contains Inf or -Inf values. Remove or replace before running balance().", call. = FALSE)

  if (!is.null(Y)) {
    if (!is.numeric(Y)) stop("Y must be a numeric vector.", call. = FALSE)
    if (length(Y) != length(W)) {
      stop("Y and W must have the same number of observations.", call. = FALSE)
    }
    if (any(is.na(Y)))
      stop("Y contains NA values. Remove or impute before running balance().", call. = FALSE)
    if (any(is.infinite(Y)))
      stop("Y contains Inf or -Inf values. Remove or replace before running balance().", call. = FALSE)
  }

  .validate_clusters_blocks(clusters, blocks, length(W), paired = FALSE)
  if (!is.null(clusters)) .validate_clusters_treatment(W, clusters)

  .check_interval <- function(x, name) {
    if (!is.numeric(x) || length(x) != 2L || anyNA(x) || x[1] < 0 || x[2] > 1 || x[1] >= x[2])
      stop(sprintf("'%s' must be two increasing numbers between 0 and 1, e.g. c(%s).",
                   name, paste(format(eval(formals(balance)[[name]])), collapse = ", ")),
           call. = FALSE)
  }
  .check_interval(overlap.threshold, "overlap.threshold")
  .check_interval(pscore.bounds, "pscore.bounds")
  if (pscore.bounds[1] <= 0 || pscore.bounds[2] >= 1)
    stop("'pscore.bounds' must lie strictly inside (0, 1): inverse propensity weights are undefined at 0 and 1.",
         call. = FALSE)

  if (!is.list(fastcpt.args))
    stop("'fastcpt.args' must be a named list.", call. = FALSE)
  reserved <- intersect(names(fastcpt.args), c("Z", "T", "clusters", "blocks"))
  if (length(reserved) > 0)
    stop(sprintf("fastcpt.args cannot set %s; use balance()'s own W, X, clusters and blocks arguments so the test and the estimators use the same design.",
                 paste(reserved, collapse = ", ")), call. = FALSE)
  # One significance level for the test object and the pass/fail verdict
  if (!is.null(fastcpt.args$alpha)) alpha <- fastcpt.args$alpha

  # Determine control level (unused factor levels are not treatment arms)
  W_factor <- droplevels(as.factor(W))
  all_levels <- levels(W_factor)

  if (is.null(control)) {
    control <- all_levels[1]
    if (n_arms > 2 && getOption("MLbalance.verbose", TRUE)) {
      message(sprintf("Multi-arm treatment detected (%d arms). Using '%s' as control (first factor level).\n  To specify a different control, use the 'control' argument.",
                      n_arms, control))
    }
  } else {
    if (!(control %in% all_levels)) {
      stop(sprintf("Specified control '%s' not found in W. Available levels: %s",
                   control, paste(all_levels, collapse = ", ")), call. = FALSE)
    }
    # Reorder factor levels so control is first
    W_factor <- factor(W, levels = c(control, setdiff(all_levels, control)))
    all_levels <- levels(W_factor)
    if (getOption("MLbalance.verbose", TRUE)) {
      message(sprintf("Using '%s' as control group.", control))
    }
  }

  # Treatment arms (excluding control)
  treatment_arms <- setdiff(all_levels, control)
  multiarm <- n_arms > 2

  # Convert X to data frame; X_df is passed to fastcpt (the forest and ferns handle factors natively)
  X_df <- as.data.frame(X)

  # Convert Date/POSIXt columns to numeric (days since epoch) — the forests and ferns need numeric/factor
  for (j in seq_along(X_df)) {
    if (inherits(X_df[[j]], "Date") || inherits(X_df[[j]], "POSIXt"))
      X_df[[j]] <- as.numeric(X_df[[j]])
    if (is.logical(X_df[[j]])) X_df[[j]] <- as.numeric(X_df[[j]])
  }

  # Build numeric matrix for the forests: ordered factors → numeric, unordered → one-hot
  X_matrix <- .prepare_covariates_for_grf(X_df)
  if (ncol(X_matrix) > ncol(X_df) * 5) {
    warning("Factor expansion created many columns. Consider collapsing high-cardinality factors.",
            call. = FALSE)
  }

  # Set seed
  set.seed(seed)

  # Initialize storage for results
  balance_test_joint <- NULL
  balance_tests <- list()
  pscores_real_list <- list()
  pscores_null_list <- list()
  arm_indicator_list <- list()
  dim_results <- list()
  ipw_results <- list()
  aipw_results <- list()
  oadj_results <- list()
  cf_list <- list()
  overlap_flag_list <- list()
  overlap_results <- list()
  n_extreme_list <- list()
  passed_vec <- c()
  n_per_arm <- list()
  vip_list <- list()

  # For multi-arm: single joint K-class balance test on full data
  if (multiarm) {
    if (class.method == "glmnet2") {
      stop(paste0(class.method, " only supports binary treatment. Use 'ferns' or 'forest' for multi-arm."), call. = FALSE)
    }
    fastcpt_base_args <- list(
      Z = X_df, T = W_factor,
      class.methods = class.method,
      perm.N = perm.N, alpha = alpha, R.seed = seed,
      clusters = clusters, blocks = blocks
    )
    fastcpt_all_args <- utils::modifyList(fastcpt_base_args, fastcpt.args)
    balance_test_joint <- do.call(fastcpt, fastcpt_all_args)
    passed_joint <- balance_test_joint$pval > alpha
  }

  # Loop over each treatment arm (pairwise vs control)
  for (arm in treatment_arms) {
    arm_name <- if (multiarm) arm else "treated"

    # Subset to control + this arm
    idx <- W_factor %in% c(control, arm)
    W_binary <- as.integer(W_factor[idx] == arm)  # 1 = treatment arm, 0 = control
    X_sub <- X_df[idx, , drop = FALSE]
    X_matrix_sub <- X_matrix[idx, , drop = FALSE]
    Y_sub <- if (!is.null(Y)) Y[idx] else NULL
    clusters_sub <- if (!is.null(clusters)) clusters[idx] else NULL
    # The forests take integer-valued numeric cluster IDs (and re-codes them
    # internally in sorted order), so hand it integer codes of the same ordering.
    clusters_grf <- if (!is.null(clusters_sub)) as.integer(factor(clusters_sub)) else NULL
    blocks_sub <- if (!is.null(blocks)) blocks[idx] else NULL

    # Covariates for the propensity model: block membership enters through the
    # design propensity (below), not as covariates.
    X_prop_sub <- X_matrix_sub

    # Augment covariate matrix with block dummies for the outcome model and the
    # causal forests (the forests have no blocks argument). Nothing to add for a single block.
    if (!is.null(blocks_sub)) {
      block_f <- factor(blocks_sub)   # drops unused block levels
      if (nlevels(block_f) > 1) {
        block_dummies <- stats::model.matrix(~ block_f - 1)[, -1, drop = FALSE]
        colnames(block_dummies) <- paste0(".block_", seq_len(ncol(block_dummies)))
        X_matrix_sub <- cbind(X_matrix_sub, block_dummies)
      }
    }

    n_per_arm[[arm_name]] <- list(
      control = sum(W_binary == 0),
      treated = sum(W_binary == 1)
    )

    # 1. Run fastcpt for formal balance test (binary only; multi-arm uses joint test above)
    if (!multiarm) {
      fastcpt_base_args <- list(
        Z = X_sub,
        T = W_binary,
        class.methods = class.method,
        perm.N = perm.N,
        alpha = alpha,
        R.seed = seed,
        clusters = clusters_sub,
        blocks = blocks_sub
      )
      fastcpt_all_args <- utils::modifyList(fastcpt_base_args, fastcpt.args)
      balance_test <- do.call(fastcpt, fastcpt_all_args)
      balance_tests[[arm_name]] <- balance_test
      passed_vec[arm_name] <- balance_test$pval > alpha
    }

    # 2. Fit honest propensity models
    # Without blocks: an honest, tuned boosted regression forest of W on X.
    # Boosting can push predictions outside [0, 1]; they are bounded below.
    # With blocks: assignment probabilities differ across blocks by design, so
    # the propensity is the within-block treated share plus a regression-forest
    # estimate of covariate-driven deviations from it.
    .fit_propensity <- function(w) {
      if (is.null(blocks_sub)) {
        boosted <- .boosted_forest(X_prop_sub, w, seed = seed, clusters = clusters_grf)
        forest <- boosted$forests[[1]]   # first boosting step, for variable importance
        scores <- as.numeric(boosted$predictions)
      } else {
        design_share <- stats::ave(as.numeric(w), blocks_sub, FUN = mean)
        forest <- .regression_forest(X_prop_sub, w - design_share, seed = seed,
                                     clusters = clusters_grf)
        scores <- design_share + as.numeric(forest$predictions)
      }
      list(forest = forest, scores = scores)
    }

    prop_real <- .fit_propensity(W_binary)
    ps_raw <- prop_real$scores
    # Per-unit arm membership aligned to pscores_real (same idx subset, same order):
    # 0 = control, 1 = this treatment arm. Used by plot.balance() to overlay
    # propensity scores by treatment arm.
    arm_indicator_list[[arm_name]] <- W_binary

    # Bound the propensity scores used for weighting. Scores at (or beyond) 0
    # and 1 give unbounded inverse propensity weights, and neither model above
    # is constrained to [0, 1].
    n_below <- sum(ps_raw < pscore.bounds[1])
    n_above <- sum(ps_raw > pscore.bounds[2])
    if (n_below + n_above > 0) {
      warning(sprintf(
        "Propensity scores for arm '%s' were bounded to [%g, %g] (%d below, %d above; raw range [%.4f, %.4f]). IPW and AIPW weights are capped as a result; see the overlap-weighted estimates. Change the bounds with 'pscore.bounds'.",
        arm_name, pscore.bounds[1], pscore.bounds[2], n_below, n_above, min(ps_raw), max(ps_raw)),
        call. = FALSE)
    }
    pscores_real_list[[arm_name]] <- pmin(pmax(ps_raw, pscore.bounds[1]), pscore.bounds[2])

    # Variable importance from the propensity model
    vip_list[[arm_name]] <- vip(prop_real$forest)

    # Null (permuted) treatment propensities
    set.seed(seed + which(treatment_arms == arm))
    W_null <- .permute_treatment(W_binary, clusters_sub, blocks_sub)
    pscores_null_list[[arm_name]] <- .fit_propensity(W_null)$scores

    # Detect extreme propensity scores (before bounding, so that bounds tighter
    # than the overlap threshold cannot hide them)
    n_extreme <- sum(ps_raw < overlap.threshold[1]) + sum(ps_raw > overlap.threshold[2])
    has_overlap_issue <- n_extreme > 0
    overlap_flag_list[[arm_name]] <- has_overlap_issue
    n_extreme_list[[arm_name]] <- n_extreme

    # 3. Optional treatment effect estimation (only if Y provided)
    if (!is.null(Y_sub)) {
      # Compute difference-in-means via estimatr (handles clusters automatically)
      dim_fit <- estimatr::difference_in_means(
        Y_sub ~ W_binary,
        clusters = clusters_sub,
        blocks = blocks_sub
      )
      dim_est <- dim_fit$coefficients[[1]]
      dim_se  <- dim_fit$std.error[[1]]

      dim_results[[arm_name]] <- list(
        estimate = dim_est,
        std.err = dim_se,
        ci = .make_ci(dim_est, dim_se)
      )

      e_hat <- pscores_real_list[[arm_name]]

      # Shared outcome model (boosted RF), used by all outcome-adjusting forests
      outcome_forest <- .boosted_forest(X_matrix_sub, Y_sub, seed = seed,
                                        clusters = clusters_grf)
      Y_hat <- as.numeric(outcome_forest$predictions)

      # IPW: estimated propensity, flat outcome model
      cf_ipw <- .causal_forest(
        X     = X_matrix_sub,
        Y     = Y_sub,
        W     = W_binary,
        W.hat = e_hat,
        Y.hat = rep(mean(Y_sub), length(Y_sub)),
        seed  = seed,
        num.trees = num.trees,
        clusters = clusters_grf
      )
      ate_ipw <- .average_treatment_effect(cf_ipw, target.sample = "all")
      ipw_results[[arm_name]] <- list(
        estimate = ate_ipw["estimate"],
        std.err  = ate_ipw["std.err"],
        ci       = .make_ci(ate_ipw["estimate"], ate_ipw["std.err"])
      )

      # Outcome-adjusted: constant propensity, boosted-RF outcome model
      cf_const <- .causal_forest(
        X     = X_matrix_sub,
        Y     = Y_sub,
        W     = W_binary,
        W.hat = rep(mean(W_binary), length(W_binary)),
        Y.hat = Y_hat,
        seed  = seed,
        num.trees = num.trees,
        clusters = clusters_grf
      )
      ate_const <- .average_treatment_effect(cf_const, target.sample = "all")
      oadj_results[[arm_name]] <- list(
        estimate = ate_const["estimate"],
        std.err  = ate_const["std.err"],
        ci       = .make_ci(ate_const["estimate"], ate_const["std.err"])
      )

      # AIPW: estimated propensity + boosted-RF outcome model
      cf <- .causal_forest(
        X     = X_matrix_sub,
        Y     = Y_sub,
        W     = W_binary,
        W.hat = e_hat,
        Y.hat = Y_hat,
        seed  = seed,
        num.trees = num.trees,
        clusters = clusters_grf
      )
      cf_list[[arm_name]] <- cf
      ate <- .average_treatment_effect(cf, target.sample = "all")
      aipw_results[[arm_name]] <- list(
        estimate = ate["estimate"],
        std.err  = ate["std.err"],
        ci       = .make_ci(ate["estimate"], ate["std.err"])
      )

      # Overlap-weighted estimates when extreme propensity scores detected
      if (has_overlap_issue) {
        ate_ipw_ow  <- .average_treatment_effect(cf_ipw,   target.sample = "overlap")
        ate_oadj_ow <- .average_treatment_effect(cf_const, target.sample = "overlap")
        ate_aipw_ow <- .average_treatment_effect(cf,       target.sample = "overlap")
        overlap_results[[arm_name]] <- list(
          ipw = list(
            estimate = ate_ipw_ow["estimate"],
            std.err  = ate_ipw_ow["std.err"],
            ci       = .make_ci(ate_ipw_ow["estimate"], ate_ipw_ow["std.err"])
          ),
          oadj = list(
            estimate = ate_oadj_ow["estimate"],
            std.err  = ate_oadj_ow["std.err"],
            ci       = .make_ci(ate_oadj_ow["estimate"], ate_oadj_ow["std.err"])
          ),
          aipw = list(
            estimate = ate_aipw_ow["estimate"],
            std.err  = ate_aipw_ow["std.err"],
            ci       = .make_ci(ate_aipw_ow["estimate"], ate_aipw_ow["std.err"])
          )
        )
      }
    }
  }

  # Build result object
  # Small arms. In a sweep of randomized designs with a known effect (60 draws
  # per cell, n from 12 to 300), the IPW and AIPW estimates had two to four
  # times the root mean squared error of the difference in means in most cells
  # where the smaller arm had fewer than 20 units, and were no worse from 20 up.
  if (!is.null(Y)) {
    small_arm <- vapply(n_per_arm, function(a) min(a$control, a$treated), numeric(1))
    small_arm <- small_arm[small_arm < 20]
    if (length(small_arm) > 0) {
      where <- if (multiarm) {
        paste(sprintf("'%s' vs '%s': %d units", names(small_arm), control, small_arm), collapse = "; ")
      } else {
        sprintf("%d units", small_arm[[1]])
      }
      warning(sprintf(
        "Small sample: the smaller arm has fewer than 20 units (%s). The IPW and AIPW estimates can be far from the truth in samples this small; the difference in means is the safer estimate. The balance test is not affected.",
        where), call. = FALSE)
    }
  }

  # For binary treatment, unwrap single-element lists for backward compatibility
  if (!multiarm) {
    result <- list(
      balance_test = balance_tests[[1]],
      dim = if (length(dim_results) > 0) dim_results[[1]] else NULL,
      ipw = if (length(ipw_results) > 0) ipw_results[[1]] else NULL,
      aipw = if (length(aipw_results) > 0) aipw_results[[1]] else NULL,
      oadj = if (length(oadj_results) > 0) oadj_results[[1]] else NULL,
      passed = unname(passed_vec[1]),
      alpha = alpha,
      cf = if (length(cf_list) > 0) cf_list[[1]] else NULL,
      overlap_flag = overlap_flag_list[[1]],
      overlap = if (length(overlap_results) > 0) overlap_results[[1]] else NULL,
      n_extreme = n_extreme_list[[1]],
      pscores_real = pscores_real_list[[1]],
      pscores_null = pscores_null_list[[1]],
      pscores_arm = arm_indicator_list[[1]],
      imp.predictors = vip_list[[1]],
      n = length(W),
      n_treated = n_per_arm[[1]]$treated,
      n_control = n_per_arm[[1]]$control,
      control = control,
      arms = treatment_arms,
      multiarm = FALSE,
      clusters = clusters,
      blocks = blocks,
      overlap.threshold = overlap.threshold,
      pscore.bounds = pscore.bounds
    )
  } else {
    result <- list(
      balance_test = balance_test_joint,
      dim = if (length(dim_results) > 0) dim_results else NULL,
      ipw = if (length(ipw_results) > 0) ipw_results else NULL,
      aipw = if (length(aipw_results) > 0) aipw_results else NULL,
      oadj = if (length(oadj_results) > 0) oadj_results else NULL,
      passed = passed_joint,
      alpha = alpha,
      cf = if (length(cf_list) > 0) cf_list else NULL,
      overlap_flag = overlap_flag_list,
      overlap = if (length(overlap_results) > 0) overlap_results else NULL,
      n_extreme = n_extreme_list,
      pscores_real = pscores_real_list,
      pscores_null = pscores_null_list,
      pscores_arm = arm_indicator_list,
      imp.predictors = vip_list,
      n = length(W),
      n_per_arm = n_per_arm,
      control = control,
      arms = treatment_arms,
      multiarm = TRUE,
      clusters = clusters,
      blocks = blocks,
      overlap.threshold = overlap.threshold,
      pscore.bounds = pscore.bounds
    )
  }

  class(result) <- "balance"
  return(result)
}

#' @rdname balance
#' @export
print.balance <- function(x, ...) {
  LINE <- "------------------------------------------------------------\n"

  cat("\nBalance Assessment\n")
  cat(LINE)

  if (!x$multiarm) {
    status <- ifelse(x$passed, "PASS", "FAIL")
    cat(sprintf("  Control:  '%s'\n", x$control))
    if (!is.null(x$clusters) || !is.null(x$blocks)) {
      design_parts <- character(0)
      if (!is.null(x$clusters)) design_parts <- c(design_parts, sprintf("%d clusters", length(unique(x$clusters))))
      if (!is.null(x$blocks)) design_parts <- c(design_parts, sprintf("%d blocks", length(unique(x$blocks))))
      cat(sprintf("  Design:   %s\n", paste(design_parts, collapse = ", ")))
    }
    cat(sprintf("  Balance:  p = %.4f  [%s]\n", x$balance_test$pval, status))
    if (!is.null(x$dim)) {
      cat("\nTreatment Effect Estimates\n")
      cat(LINE)
      cat(sprintf("  %-28s %8.4f  (SE: %7.4f)\n", "DiM:", x$dim$estimate, x$dim$std.err))
      cat(sprintf("  %-28s %8.4f  (SE: %7.4f)\n", "IPW:", x$ipw$estimate, x$ipw$std.err))
      cat(sprintf("  %-28s %8.4f  (SE: %7.4f)\n", "Outcome-adjusted:", x$oadj$estimate, x$oadj$std.err))
      cat(sprintf("  %-28s %8.4f  (SE: %7.4f)\n", "AIPW:", x$aipw$estimate, x$aipw$std.err))
    } else {
      cat("  No outcome Y provided: treatment effect estimates skipped.\n")
    }
    if (isTRUE(x$overlap_flag)) {
      cat(sprintf("\n  OVERLAP WARNING: %d observations have extreme propensity scores.\n", x$n_extreme))
    }
  } else {
    cat(sprintf("  Control: '%s'  |  %d treatment arms\n", x$control, length(x$arms)))
    if (!is.null(x$clusters) || !is.null(x$blocks)) {
      design_parts <- character(0)
      if (!is.null(x$clusters)) design_parts <- c(design_parts, sprintf("%d clusters", length(unique(x$clusters))))
      if (!is.null(x$blocks)) design_parts <- c(design_parts, sprintf("%d blocks", length(unique(x$blocks))))
      cat(sprintf("  Design:  %s\n", paste(design_parts, collapse = ", ")))
    }
    status <- ifelse(x$passed, "PASS", "FAIL")
    cat(sprintf("  Balance (joint):  p = %.4f  [%s]\n", x$balance_test$pval, status))
    cat("\n")
    has_effects <- !is.null(x$dim)
    if (has_effects) {
      for (arm in x$arms) {
        cat(sprintf("  [%s vs %s]\n", arm, x$control))
        cat(sprintf("    DiM: %8.4f   IPW: %8.4f   AIPW: %8.4f\n",
                    x$dim[[arm]]$estimate, x$ipw[[arm]]$estimate, x$aipw[[arm]]$estimate))
        if (isTRUE(x$overlap_flag[[arm]])) {
          cat(sprintf("    OVERLAP WARNING: %d extreme propensity scores\n", x$n_extreme[[arm]]))
        }
      }
    } else {
      cat("  No outcome Y provided: treatment effect estimates skipped.\n")
      for (arm in x$arms) {
        if (isTRUE(x$overlap_flag[[arm]])) {
          cat(sprintf("  [%s vs %s] OVERLAP WARNING: %d extreme propensity scores\n",
                      arm, x$control, x$n_extreme[[arm]]))
        }
      }
    }
  }

  cat("\nUse summary() for full details, plot() to visualize.\n\n")
  invisible(x)
}

#' @param object A balance result object (for summary method).
#' @rdname balance
#' @export
summary.balance <- function(object, ...) {

  SEP  <- "========================================================================\n"
  LINE <- "------------------------------------------------------------------------\n"
  has_effects <- !is.null(object$dim)

  # ── Helper: test statistic, null summary and p-value ─────────────────────
  # With several classifiers, teststat is a vector and nulldist a matrix (one
  # column per classifier plus the ensemble); pval is the combined p-value.
  print_cpt_stats <- function(bt) {
    if (is.matrix(bt$nulldist)) {
      cat("   Per classifier (statistic; null mean (SD); p-value):
")
      for (j in seq_len(ncol(bt$nulldist))) {
        cat(sprintf("     %-12s %.4f; %.4f (%.4f); %.4f\n",
                    paste0(colnames(bt$nulldist)[j], ":"), bt$teststat[j],
                    mean(bt$nulldist[, j]), stats::sd(bt$nulldist[, j]), bt$pvals[j]))
      }
      cat(sprintf("   Combined p-value:    %.4f\n", bt$pval))
    } else {
      cat(sprintf("   Test statistic:      %.4f\n", bt$teststat))
      cat(sprintf("   Null mean (SD):      %.4f (%.4f)\n",
                  mean(bt$nulldist), stats::sd(bt$nulldist)))
      cat(sprintf("   P-value:             %.4f\n", bt$pval))
    }
  }

  # ── Helper: number of propensity scores outside the overlap thresholds ───
  print_extreme <- function(n_ext) {
    thr <- if (!is.null(object$overlap.threshold)) object$overlap.threshold else c(0.05, 0.95)
    cat(sprintf("   Extreme scores:      %d (below %g or above %g)\n", n_ext, thr[1], thr[2]))
  }

  # ── Helper: balance test block (test stats + PS diagnostics) ─────────────
  print_balance_block <- function(bt, ps_real, ps_null, passed, alpha) {
    status <- ifelse(passed, "PASS", "FAIL")
    cat(sprintf("   Classifier:          %s\n", paste(bt$class.methods, collapse = ", ")))
    cat(sprintf("   Permutations:        %d\n", bt$perm.N))
    print_cpt_stats(bt)
    cat(sprintf("   Alpha:               %s\n", format(alpha)))
    cat(sprintf("   Result:              %s\n", status))
    cat("\n")
    cat("   Propensity scores:\n")
    cat(sprintf("   %-16s  %10s  %10s\n", "", "Real", "Null"))
    cat(sprintf("   %s\n", strrep("-", 40)))
    cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Mean:",
                mean(ps_real), mean(ps_null)))
    cat(sprintf("   %-16s  %10.4f  %10.4f\n", "SD:",
                stats::sd(ps_real), stats::sd(ps_null)))
    cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Min:",
                min(ps_real), min(ps_null)))
    cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Max:",
                max(ps_real), max(ps_null)))
    cat(sprintf("   %s\n", strrep("-", 40)))
    cat(sprintf("   Diff. in means:      %.4f\n",
                mean(ps_real) - mean(ps_null)))
    cat(sprintf("   Ratio of SDs:        %.4f\n",
                stats::sd(ps_real) / stats::sd(ps_null)))
    print_extreme(object$n_extreme)
    cat("\n")
  }

  # ── Helper: estimates table rows ──────────────────────────────────────────
  # Format: label (26), estimate (9), SE (8), CI (20) = 66 chars after "   "
  EST_ROW <- "   %-26s  %9.4f  %8.4f  [%8.4f, %8.4f]\n"

  print_estimates_rows <- function(dim_res, ipw_res, aipw_res, oadj_res) {
    cat(sprintf(EST_ROW, "DiM",
                dim_res$estimate,        dim_res$std.err,
                dim_res$ci[1],           dim_res$ci[2]))
    cat(sprintf(EST_ROW, "IPW",
                ipw_res$estimate,        ipw_res$std.err,
                ipw_res$ci[1],           ipw_res$ci[2]))
    cat(sprintf(EST_ROW, "Outcome-adjusted",
                oadj_res$estimate, oadj_res$std.err,
                oadj_res$ci[1],    oadj_res$ci[2]))
    cat(sprintf(EST_ROW, "AIPW",
                aipw_res$estimate,       aipw_res$std.err,
                aipw_res$ci[1],          aipw_res$ci[2]))
  }

  # ── Helper: estimator comparison (descriptive) ────────────────────────────
  # Each difference is divided by the two estimators' combined standard error,
  # sqrt(SE_1^2 + SE_2^2). The estimators share data and are positively
  # correlated, so this overstates the standard error of the difference and the
  # ratio is conservative. No valid standard error for the differences is
  # computed, so these are not formal tests.
  CMP_ROW  <- "   %-28s  %10.4f  %9s%s\n"
  CMP_FLAG <- 2
  print_comparison_rows <- function(dim_res, ipw_res, aipw_res, oadj_res) {
    pairs <- list(
      list(label = "DiM vs IPW",          a = dim_res, b = ipw_res),
      list(label = "DiM vs Outcome-adj.", a = dim_res, b = oadj_res),
      list(label = "DiM vs AIPW",         a = dim_res, b = aipw_res),
      list(label = "IPW vs AIPW",         a = ipw_res, b = aipw_res)
    )
    flagged <- character(0)
    any_unscaled <- FALSE
    for (p in pairs) {
      d <- p$a$estimate - p$b$estimate
      se <- sqrt(p$a$std.err^2 + p$b$std.err^2)
      ratio <- if (isTRUE(is.finite(se) && se > 0)) d / se else NA_real_
      if (is.na(ratio)) any_unscaled <- TRUE
      big <- isTRUE(abs(ratio) > CMP_FLAG)
      if (big) flagged <- c(flagged, p$label)
      cat(sprintf(CMP_ROW, p$label, d,
                  if (is.na(ratio)) "NA" else sprintf("%.2f", ratio),
                  if (big) " *" else ""))
    }
    cat("\n")
    if (any_unscaled) {
      cat("   Some standard errors are zero or undefined, so those differences\n")
      cat("   cannot be scaled.\n\n")
    }
    if (length(flagged) > 0) {
      cat(sprintf("   * More than %g combined standard errors apart:\n     %s.\n",
                  CMP_FLAG, paste(flagged, collapse = "; ")))
      cat("   The estimators disagree by more than their sampling noise would\n")
      cat("   suggest. Inspect covariate balance and the propensity scores before\n")
      cat("   relying on any single estimator.\n\n")
    } else if (!any_unscaled) {
      cat(sprintf("   No two estimates are more than %g combined standard errors apart.\n\n",
                  CMP_FLAG))
    }
    invisible(NULL)
  }

  # ══════════════════════════════════════════════════════════════════════════
  # PART I: COVARIATE BALANCE ASSESSMENT
  # ══════════════════════════════════════════════════════════════════════════
  cat("\n")
  cat(SEP)
  cat("                   COVARIATE BALANCE ASSESSMENT                        \n")
  cat(SEP)
  cat("\n")

  # Section 1: Sample
  cat("1. SAMPLE\n")
  cat(LINE)
  cat(sprintf("   Observations:    %d\n", object$n))
  if (!is.null(object$clusters))
    cat(sprintf("   Clusters:        %d\n", length(unique(object$clusters))))
  if (!is.null(object$blocks))
    cat(sprintf("   Blocks:          %d\n", length(unique(object$blocks))))
  if (!object$multiarm) {
    cat(sprintf("   Control ('%s'):  %d (%.1f%%)\n",
                object$control, object$n_control,
                100 * object$n_control / object$n))
    cat(sprintf("   Treatment:       %d (%.1f%%)\n",
                object$n_treated, 100 * object$n_treated / object$n))
  } else {
    n_ctrl <- object$n_per_arm[[1]]$control
    cat(sprintf("   Control ('%s'):  %d (%.1f%%)\n",
                object$control, n_ctrl, 100 * n_ctrl / object$n))
    for (arm in object$arms) {
      n_arm <- object$n_per_arm[[arm]]$treated
      cat(sprintf("   Arm ('%s'):  %d (%.1f%%)\n",
                  arm, n_arm, 100 * n_arm / object$n))
    }
  }
  cat("\n")

  if (!object$multiarm) {
    # ── Binary: section 2 = balance test, section 3 = interpretation ─────
    cat("2. CLASSIFICATION PERMUTATION TEST\n")
    cat(LINE)
    print_balance_block(object$balance_test, object$pscores_real, object$pscores_null,
                        object$passed, object$alpha)

    cat("3. INTERPRETATION\n")
    cat(LINE)
    if (object$passed) {
      cat("   The classification permutation test does not reject the null\n")
      cat("   hypothesis that treatment and control groups are drawn from the\n")
      cat("   same covariate distribution. The classifier cannot distinguish\n")
      cat("   between groups better than chance.\n")
    } else {
      cat("   The classification permutation test rejects the null hypothesis,\n")
      cat("   indicating that treatment and control groups differ in their\n")
      cat("   covariate distributions. The classifier can distinguish between\n")
      cat("   groups better than random chance.\n")
    }
    cat("\n")
    next_sec <- 4L

  } else {
    # ── Multi-arm: section 2 = joint K-class test, section 3 = per-arm PS diagnostics ──
    bt <- object$balance_test
    cat("2. CLASSIFICATION PERMUTATION TEST (JOINT)\n")
    cat(LINE)
    status <- ifelse(object$passed, "PASS", "FAIL")
    cat(sprintf("   Type:                Joint %d-class test\n", length(object$arms) + 1L))
    cat(sprintf("   Classifier:          %s\n", paste(bt$class.methods, collapse = ", ")))
    cat(sprintf("   Permutations:        %d\n", bt$perm.N))
    print_cpt_stats(bt)
    cat(sprintf("   Alpha:               %s\n", format(object$alpha)))
    cat(sprintf("   Result:              %s\n", status))
    cat("\n")

    sec <- 3L
    for (arm in object$arms) {
      cat(sprintf("%d. PROPENSITY DIAGNOSTICS: %s vs %s\n", sec, arm, object$control))
      cat(LINE)
      ps_real <- object$pscores_real[[arm]]
      ps_null <- object$pscores_null[[arm]]
      cat("   Propensity scores:\n")
      cat(sprintf("   %-16s  %10s  %10s\n", "", "Real", "Null"))
      cat(sprintf("   %s\n", strrep("-", 40)))
      cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Mean:", mean(ps_real), mean(ps_null)))
      cat(sprintf("   %-16s  %10.4f  %10.4f\n", "SD:", stats::sd(ps_real), stats::sd(ps_null)))
      cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Min:", min(ps_real), min(ps_null)))
      cat(sprintf("   %-16s  %10.4f  %10.4f\n", "Max:", max(ps_real), max(ps_null)))
      cat(sprintf("   %s\n", strrep("-", 40)))
      cat(sprintf("   Diff. in means:      %.4f\n", mean(ps_real) - mean(ps_null)))
      cat(sprintf("   Ratio of SDs:        %.4f\n", stats::sd(ps_real) / stats::sd(ps_null)))
      print_extreme(object$n_extreme[[arm]])
      cat("\n")
      sec <- sec + 1L
    }

    cat(sprintf("%d. INTERPRETATION\n", sec))
    cat(LINE)
    if (object$passed) {
      cat("   The joint classification permutation test does not reject the null\n")
      cat("   hypothesis that all treatment groups are drawn from the same\n")
      cat("   covariate distribution. The classifier cannot distinguish between\n")
      cat("   groups better than chance.\n")
    } else {
      cat("   The joint classification permutation test rejects the null\n")
      cat("   hypothesis, indicating that at least one treatment group differs\n")
      cat("   in its covariate distribution. The classifier can distinguish\n")
      cat("   between groups better than random chance.\n")
    }
    cat("\n")
    next_sec <- sec + 1L
  }

  # ══════════════════════════════════════════════════════════════════════════
  # PART II: TREATMENT EFFECT ESTIMATION
  # ══════════════════════════════════════════════════════════════════════════
  if (!has_effects) {
    return(invisible(object))
  }

  cat(SEP)
  cat("                   TREATMENT EFFECT ESTIMATION                         \n")
  cat(SEP)
  cat("\n")

  # Shared table header/separator strings
  # EST_ROW: 3 + 26 + 2 + 9 + 2 + 8 + 2 + [1+8+2+8+1] = 72 chars
  EST_HEAD <- sprintf("   %-26s  %9s  %8s  %20s\n",
                      "Estimator", "Estimate", "SE", "95% CI")
  EST_SEP  <- sprintf("   %s\n", strrep("-", 69))
  CMP_HEAD <- sprintf("   %-28s  %10s  %9s\n",
                      "Comparison", "Difference", "Diff/SE")
  CMP_SEP  <- sprintf("   %s\n", strrep("-", 53))
  CMP_NOTE <- paste0("   Descriptive only, not formal tests. Diff/SE divides each difference\n",
                     "   by the two estimators' combined standard error, sqrt(SE1^2 + SE2^2).\n",
                     "   The estimators are positively correlated, so this is conservative.\n\n")

  # ── Helper: overlap warning block ────────────────────────────────────────
  OW_ROW <- "   %-26s  %9.4f  %8.4f  [%8.4f, %8.4f]\n"
  print_overlap_block <- function(n_ext, ov) {
    cat(sprintf("\n   OVERLAP WARNING: %d observations have extreme propensity scores\n", n_ext))
    thr <- if (!is.null(object$overlap.threshold)) object$overlap.threshold else c(0.05, 0.95)
    cat(sprintf("   (< %g or > %g). Overlap-weighted estimates down-weight these:\n\n",
                thr[1], thr[2]))
    cat(EST_HEAD)
    cat(EST_SEP)
    cat(sprintf(OW_ROW, "IPW (OW)",
                ov$ipw$estimate, ov$ipw$std.err, ov$ipw$ci[1], ov$ipw$ci[2]))
    cat(sprintf(OW_ROW, "Outcome-adj. (OW)",
                ov$oadj$estimate, ov$oadj$std.err, ov$oadj$ci[1], ov$oadj$ci[2]))
    cat(sprintf(OW_ROW, "AIPW (OW)",
                ov$aipw$estimate, ov$aipw$std.err, ov$aipw$ci[1], ov$aipw$ci[2]))
    cat("\n")
  }

  if (!object$multiarm) {
    # Section N: Estimates
    cat(sprintf("%d. ESTIMATES\n", next_sec))
    cat(LINE)
    cat(EST_HEAD)
    cat(EST_SEP)
    print_estimates_rows(object$dim, object$ipw, object$aipw, object$oadj)
    if (isTRUE(object$overlap_flag) && !is.null(object$overlap)) {
      print_overlap_block(object$n_extreme, object$overlap)
    }
    cat("\n")

    # Section N+1: Estimator comparison
    cat(sprintf("%d. ESTIMATOR COMPARISON\n", next_sec + 1L))
    cat(LINE)
    cat(CMP_NOTE)
    cat(CMP_HEAD)
    cat(CMP_SEP)
    print_comparison_rows(object$dim, object$ipw, object$aipw, object$oadj)

    next_sec <- next_sec + 2L

  } else {
    # Estimates: one section, arm sub-headers inside the table
    cat(sprintf("%d. ESTIMATES\n", next_sec))
    cat(LINE)
    cat(EST_HEAD)
    cat(EST_SEP)
    for (arm in object$arms) {
      cat(sprintf("   --- %s vs %s ---\n", arm, object$control))
      print_estimates_rows(object$dim[[arm]], object$ipw[[arm]],
                           object$aipw[[arm]], object$oadj[[arm]])
      if (isTRUE(object$overlap_flag[[arm]]) && !is.null(object$overlap[[arm]])) {
        print_overlap_block(object$n_extreme[[arm]], object$overlap[[arm]])
      }
    }
    cat("\n")

    # Estimator comparison: one section, arm sub-headers inside
    cat(sprintf("%d. ESTIMATOR COMPARISON\n", next_sec + 1L))
    cat(LINE)
    cat(CMP_NOTE)
    for (arm in object$arms) {
      cat(sprintf("   --- %s vs %s ---\n", arm, object$control))
      cat(CMP_HEAD)
      cat(CMP_SEP)
      print_comparison_rows(object$dim[[arm]], object$ipw[[arm]],
                            object$aipw[[arm]], object$oadj[[arm]])
    }

    next_sec <- next_sec + 2L
  }

  # Final section: Guide
  cat(sprintf("%d. ESTIMATOR GUIDE\n", next_sec))
  cat(LINE)
  cat("   All adjusted estimators use the causal forest's AIPW framework.\n")
  cat("   They differ in which nuisance models (propensity and/or outcome)\n")
  cat("   are estimated vs. held at uninformative constants.\n")
  cat("\n")
  cat("   We present four ATE estimates as a robustness decomposition.\n")
  cat("   Agreement across estimators signals robustness to modeling choices.\n")
  cat("   Divergence reveals which adjustment component (propensity vs.\n")
  cat("   outcome) most affects the estimate and warrants investigation.\n")
  cat("\n")
  if (is.null(object$blocks)) {
    cat("   Propensity scores are out-of-bag predictions from an honest, tuned\n")
    cat("   boosted regression forest (roadrunner::boosted_regression_frf).\n")
  } else {
    cat("   Propensity scores are the within-block treated share plus an honest\n")
    cat("   regression-forest estimate (roadrunner::frf, out-of-bag) of\n")
    cat("   covariate-driven deviations from it.\n")
  }
  if (!is.null(object$pscore.bounds)) {
    cat(sprintf("   They are bounded to [%g, %g] before weighting.\n",
                object$pscore.bounds[1], object$pscore.bounds[2]))
  }
  cat("   The outcome model is also an honest, tuned boosted regression\n")
  cat("   forest; its predictions are out-of-bag.\n")
  cat("   Treatment effects are estimated via a causal forest (the frf\n")
  cat("   engine) and its AIPW average treatment effect (target = \"all\"), whose standard\n")
  cat("   errors come from the variance of the doubly robust scores.\n")
  if (is.null(object$clusters) && is.null(object$blocks)) {
    cat("   DiM SEs use Neyman's separate-variance (Welch) formula.\n")
  } else {
    cat("   The DiM and its SE come from estimatr::difference_in_means for the\n")
    cat("   clustered and/or blocked design.\n")
  }
  if (!is.null(object$clusters)) {
    cat("   The forests and their standard errors account for clustering.\n")
  }
  cat("   All confidence intervals use a normal approximation.\n")
  cat("\n")
  cat("   DiM (difference-in-means)\n")
  cat("     E[Y|W=1] - E[Y|W=0]. No covariate adjustment.\n")
  if (!is.null(object$blocks)) {
    cat("     With blocks, a block-size-weighted average of within-block differences.\n")
  }
  cat("\n")
  cat("   IPW (inverse propensity weighted)\n")
  cat("     W.hat = estimated propensity; Y.hat = mean(Y) (constant).\n")
  cat("     Isolates the effect of propensity score reweighting.\n")
  cat("\n")
  cat("   Outcome-adjusted (regression adjustment)\n")
  cat("     W.hat = mean(W) (constant); Y.hat = boosted-RF outcome predictions.\n")
  cat("     Isolates the effect of outcome regression adjustment.\n")
  cat("\n")
  cat("   AIPW (augmented IPW / doubly robust)\n")
  cat("     Both nuisance models estimated. Consistent if either is correct.\n")
  cat("\n")

  # Check if any overlap warnings were triggered
  has_overlap <- if (!object$multiarm) {
    isTRUE(object$overlap_flag) && !is.null(object$overlap)
  } else {
    !is.null(object$overlap) &&
      any(vapply(object$arms, function(a) isTRUE(object$overlap_flag[[a]]), logical(1L)))
  }
  if (has_overlap) {
    cat("   Overlap-Weighted (OW) Estimates\n")
    cat("     When propensity scores approach 0 or 1, AIPW estimators become\n")
    cat("     unstable. Overlap-weighted estimates (Li, Morgan & Zaslavsky, 2018)\n")
    cat("     target the ATE for the overlap population by down-weighting units\n")
    cat("     with extreme propensity scores. Computed via\n")
    cat("     the average treatment effect with target.sample = \"overlap\".\n")
    cat("\n")
  }

  invisible(object)
}

#' Plot method for balance objects
#'
#' @description
#' Diagnostic plots for a fitted \code{balance} object.
#'
#' @param x A balance result object.
#' @param which Character vector specifying which plots to create. Options are
#'   "pscores", "null_dist", "effects", or "all". "pscores" shows the propensity
#'   score distributions compared between treatment arms (control vs treated);
#'   "null_dist" shows the classification permutation test null distribution;
#'   "effects" shows the treatment effect estimates (only when \code{Y} was
#'   supplied). "all" resolves to all available panels.
#' @param combined Logical. If TRUE (the default), the selected panels are returned as a
#'   single combined plot (requires \code{patchwork}). If FALSE, they are returned as a
#'   named list of ggplot objects, or a single ggplot when only one panel is selected.
#' @param breaks Number of breaks for histograms. Default is 25.
#' @param ... Additional arguments (currently unused).
#' @rdname balance
#' @export
plot.balance <- function(x, which = "all", combined = TRUE, breaks = 25, ...) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  if (!requireNamespace("ggdist", quietly = TRUE)) {
    stop("Package 'ggdist' is required for plotting.", call. = FALSE)
  }

  # Color palette (consistent across plots)
  col_null <- "#4575B4"      # Blue for null/reference
  col_real <- "#D73027"      # Red-orange for real/observed
  col_pass <- "#1A9850"      # Green for pass
  col_fail <- "#D73027"      # Red for fail

  # Dynamic x-axis label from metric name
  metric_labels <- c("probability" = "Probability", "rate" = "Classification Rate",
                      "mse" = "Negative MSE", "logscore" = "Log Score")
  mn <- x$balance_test$metric_name
  stat_label <- if (!is.null(mn) && mn %in% names(metric_labels))
    paste("Test Statistic -", metric_labels[mn]) else "Test Statistic"

  # What the null-distribution panel draws. With several classifiers, nulldist
  # is a matrix; show the ensemble classifier (last column), whose statistic is
  # the ensemble metric, alongside the combined p-value that decides pass/fail.
  if (is.matrix(x$balance_test$nulldist)) {
    k <- ncol(x$balance_test$nulldist)
    cpt <- list(null = x$balance_test$nulldist[, k], testval = x$balance_test$teststat[k],
                p_label = "combined p",
                caption = "\nEnsemble statistic shown; the p-value combines all classifiers.")
    stat_label <- "Test Statistic - Ensemble"
  } else {
    cpt <- list(null = x$balance_test$nulldist, testval = x$balance_test$teststat,
                p_label = "p", caption = "")
  }

  # Shared theme (matching pdp style)
  g_theme <- function() {
    ggplot2::theme(
      text = ggplot2::element_text(size = 12, family = "serif"),
      plot.title = ggplot2::element_text(size = 14, hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = 11, hjust = 0.5),
      panel.background = ggplot2::element_rect(fill = "#f0f0f0"),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5),
      axis.title = ggplot2::element_text(size = ggplot2::rel(1.1)),
      axis.text = ggplot2::element_text(color = "grey30", size = 10),
      plot.caption = ggplot2::element_text(hjust = 0, size = 9, color = "grey40"),
      legend.position = c(0.12, 0.88),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey90", color = "black"),
      strip.text = ggplot2::element_text(size = 10, face = "bold"),
      panel.spacing = ggplot2::unit(1, "lines"),
      complete = TRUE
    )
  }

  has_effects <- !is.null(x$dim) && !is.null(x$ipw) && !is.null(x$aipw) && !is.null(x$oadj)

  which <- match.arg(which, c("all", "pscores", "null_dist", "effects"), several.ok = TRUE)
  if ("all" %in% which) {
    which <- if (has_effects) c("pscores", "null_dist", "effects") else c("pscores", "null_dist")
  }
  if ("effects" %in% which && !has_effects) {
    warning("Outcome Y not provided: skipping treatment effect plot.", call. = FALSE)
    which <- setdiff(which, "effects")
  }
  if ("effects" %in% which && !requireNamespace("distributional", quietly = TRUE)) {
    stop("Package 'distributional' is required for the treatment effect plot.", call. = FALSE)
  }

  plots <- list()

  # ============================================================================
  # BINARY TREATMENT PLOTS
  # ============================================================================
  if (!x$multiarm) {

    # Panel A: Propensity score overlap by treatment arm (control vs treated)
    if ("pscores" %in% which && !is.null(x$pscores_real)) {
      arm_grp <- factor(ifelse(x$pscores_arm == 1L, "Treated", "Control"),
                        levels = c("Control", "Treated"))
      plot_df <- data.frame(arm_group = arm_grp, val = x$pscores_real)
      mean_control <- mean(x$pscores_real[x$pscores_arm == 0L])
      mean_treated <- mean(x$pscores_real[x$pscores_arm == 1L])

      plots$pscores <- ggplot2::ggplot(plot_df, ggplot2::aes(x = val, fill = arm_group)) +
        ggdist::stat_histinterval(
          slab_color = "gray70",
          outline_bars = TRUE,
          alpha = 0.75,
          point_alpha = 0,
          slab_linewidth = 0.5,
          breaks = breaks,
          interval_alpha = 0
        ) +
        ggplot2::geom_vline(xintercept = mean_control, color = "dodgerblue1", linetype = "dotdash", linewidth = 0.5) +
        ggplot2::geom_vline(xintercept = mean_treated, color = "darkorange1", linetype = "dotdash", linewidth = 0.5) +
        g_theme() +
        ggplot2::labs(
          title = "A. Propensity Score Overlap by Treatment Arm",
          x = "Treatment Propensity Scores",
          y = "Density",
          caption = expression(italic("Note: Dotted lines represent mean propensity scores for the control and treated groups."))
        ) +
        ggplot2::scale_fill_manual(values = c("Control" = "dodgerblue1", "Treated" = "darkorange1"), name = "") +
        ggplot2::guides(fill = ggplot2::guide_legend(title = "")) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        if (max(plot_df$val) > 1 || min(plot_df$val) < 0) {
          ggplot2::scale_x_continuous(expand = c(0, 0))
        } else {
          ggplot2::scale_x_continuous(limits = c(0, 1.01), expand = c(0, 0))
        }
    }

    # Panel B: Classification permutation test null distribution
    if ("null_dist" %in% which) {
      test_pass <- x$balance_test$pval > x$alpha
      color_select <- ifelse(test_pass, col_pass, col_fail)
      status_text <- ifelse(test_pass, "Pass", "Fail")
      testval <- cpt$testval
      null_df <- data.frame(val = cpt$null)

      x_min <- floor(min(c(cpt$null, testval)) * 10) / 10
      x_max <- ceiling(max(c(cpt$null, testval)) * 10) / 10

      plots$null_dist <- ggplot2::ggplot(null_df, ggplot2::aes(x = val)) +
        ggdist::stat_histinterval(
          fill = "grey70",
          slab_color = "gray50",
          outline_bars = TRUE,
          alpha = 0.75,
          point_alpha = 0,
          slab_linewidth = 0.5,
          breaks = breaks,
          interval_alpha = 0
        ) +
        ggplot2::geom_vline(xintercept = testval, color = color_select, linewidth = 1.5) +
        ggplot2::annotate("text", x = testval, y = 0.95,
                          label = sprintf("%s = %.3f (%s)", cpt$p_label, x$balance_test$pval, status_text),
                          # keep the label inside the panel: left of the line when the
                          # statistic sits in the right half
                          hjust = if (testval > (x_min + x_max) / 2) 1.1 else -0.1,
                          size = 3.5, fontface = "bold", color = color_select) +
        g_theme() +
        ggplot2::labs(
          title = "B. Classification Permutation Test",
          x = stat_label,
          y = "Density",
          caption = sprintf("Note: Classifier = %s, alpha = %s.%s",
                            paste(x$balance_test$class.methods, collapse = ", "), format(x$alpha),
                            cpt$caption)
        ) +
        ggplot2::scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(expand = c(0, 0))
    }

    # Panel C: Treatment effect estimates with ggdist
    if ("effects" %in% which && has_effects) {
      # Colors for estimators
      col_dim        <- "#506D27"
      col_ipw        <- "#F9E79F"
      col_oadj       <- "#B2C0DA"
      col_aipw       <- "#9C4643"

      has_ow <- isTRUE(x$overlap_flag) && !is.null(x$overlap)

      # Labels matching summary output
      est_labels <- c("DiM", "IPW", "Outcome-\nadjusted", "AIPW")

      # Build data frame with weight type for shape mapping
      effect_df <- data.frame(
        estimator = factor(est_labels, levels = est_labels),
        estimate  = c(x$dim$estimate, x$ipw$estimate, x$oadj$estimate, x$aipw$estimate),
        se        = c(x$dim$std.err, x$ipw$std.err, x$oadj$std.err, x$aipw$std.err),
        weight    = "ATE"
      )

      if (has_ow) {
        ow_df <- data.frame(
          estimator = factor(est_labels[2:4], levels = est_labels),
          estimate  = c(x$overlap$ipw$estimate, x$overlap$oadj$estimate, x$overlap$aipw$estimate),
          se        = c(x$overlap$ipw$std.err, x$overlap$oadj$std.err, x$overlap$aipw$std.err),
          weight    = "ATO"
        )
        effect_df <- rbind(effect_df, ow_df)
      }
      effect_df$weight <- factor(effect_df$weight, levels = c("ATE", "ATO"))

      # Create distributional data for ggdist
      effect_df$.dist <- lapply(seq_len(nrow(effect_df)), function(i) {
        distributional::dist_normal(effect_df$estimate[i], effect_df$se[i])
      })
      effect_df$.dist <- do.call(c, effect_df$.dist)

      ow_caption <- "Note: Point estimates with 80%, 95%, 99% CIs. Intervals based on normal approximation."
      if (has_ow) ow_caption <- paste0(ow_caption, "\nOverlap-weighted estimates down-weight extreme propensity scores.")

      p <- ggplot2::ggplot(effect_df, ggplot2::aes(
        x = estimator, ydist = .dist, color = estimator, fill = estimator,
        shape = weight, group = interaction(estimator, weight)
      )) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
        ggdist::stat_pointinterval(
          .width = c(0.80, 0.95, 0.99),
          point_size = 3,
          point_colour = "black",
          stroke = 0.6,
          interval_size_range = c(0.8, 2.5),
          interval_alpha = 0.8,
          position = if (has_ow) ggplot2::position_dodge(width = 0.5) else "identity"
        ) +
        ggplot2::scale_color_manual(values = c(col_dim, col_ipw, col_oadj, col_aipw), guide = "none") +
        ggplot2::scale_fill_manual(values = c(col_dim, col_ipw, col_oadj, col_aipw), guide = "none") +
        ggplot2::guides(color = "none", fill = "none") +
        g_theme() +
        ggplot2::labs(
          title = "C. Treatment Effect Estimates",
          x = NULL,
          y = "Effect Estimate",
          caption = ow_caption
        ) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(size = 9, color = "black"),
          panel.grid.major.y = ggplot2::element_blank(),
          panel.grid.major.x = ggplot2::element_blank()
        )

      if (has_ow) {
        p <- p +
          ggplot2::scale_shape_manual(values = c("ATE" = 21, "ATO" = 24), name = "Weighting") +
          ggplot2::theme(
            legend.position = c(0.12, 0.88),
            legend.background = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank()
          )
      } else {
        p <- p +
          ggplot2::scale_shape_manual(values = c("ATE" = 21), guide = "none") +
          ggplot2::theme(legend.position = "none")
      }

      plots$effects <- p
    }

  } else {
    # ============================================================================
    # MULTI-ARM TREATMENT PLOTS (with facets)
    # ============================================================================

    # Panel A: Propensity score overlap by treatment arm (control vs treated), faceted
    if ("pscores" %in% which && !is.null(x$pscores_real)) {
      plot_df_list <- lapply(x$arms, function(arm) {
        ps  <- x$pscores_real[[arm]]
        ind <- x$pscores_arm[[arm]]
        data.frame(
          arm = sprintf("%s vs %s", arm, x$control),
          arm_group = factor(ifelse(ind == 1L, "Treated", "Control"),
                             levels = c("Control", "Treated")),
          val = ps
        )
      })
      plot_df <- do.call(rbind, plot_df_list)
      plot_df$arm <- factor(plot_df$arm, levels = unique(plot_df$arm))

      # Per-arm control/treated means for vertical lines
      mean_df <- do.call(rbind, lapply(x$arms, function(arm) {
        ps  <- x$pscores_real[[arm]]
        ind <- x$pscores_arm[[arm]]
        data.frame(
          arm = sprintf("%s vs %s", arm, x$control),
          mean_control = mean(ps[ind == 0L]),
          mean_treated = mean(ps[ind == 1L])
        )
      }))
      mean_df$arm <- factor(mean_df$arm, levels = levels(plot_df$arm))

      plots$pscores <- ggplot2::ggplot(plot_df, ggplot2::aes(x = val, fill = arm_group)) +
        ggdist::stat_histinterval(
          slab_color = "gray70",
          outline_bars = TRUE,
          alpha = 0.75,
          point_alpha = 0,
          slab_linewidth = 0.5,
          breaks = breaks,
          interval_alpha = 0
        ) +
        ggplot2::geom_vline(data = mean_df, ggplot2::aes(xintercept = mean_control),
                            color = "dodgerblue1", linetype = "dotdash", linewidth = 0.5) +
        ggplot2::geom_vline(data = mean_df, ggplot2::aes(xintercept = mean_treated),
                            color = "darkorange1", linetype = "dotdash", linewidth = 0.5) +
        ggplot2::facet_wrap(~ arm, scales = "free_x") +
        g_theme() +
        ggplot2::labs(
          title = "A. Propensity Score Overlap by Treatment Arm",
          x = "Treatment Propensity Scores",
          y = "Density",
          caption = expression(italic("Note: Dotted lines represent mean propensity scores for the control and treated groups."))
        ) +
        ggplot2::scale_fill_manual(values = c("Control" = "dodgerblue1", "Treated" = "darkorange1"), name = "") +
        ggplot2::guides(fill = ggplot2::guide_legend(title = "")) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::theme(legend.position = "bottom")
    }

    # Panel B: Classification permutation test null distribution (joint)
    if ("null_dist" %in% which) {
      test_pass <- x$balance_test$pval > x$alpha
      color_select <- ifelse(test_pass, col_pass, col_fail)
      status_text <- ifelse(test_pass, "Pass", "Fail")
      testval <- cpt$testval
      null_df <- data.frame(val = cpt$null)

      x_min <- floor(min(c(cpt$null, testval)) * 10) / 10
      x_max <- ceiling(max(c(cpt$null, testval)) * 10) / 10

      plots$null_dist <- ggplot2::ggplot(null_df, ggplot2::aes(x = val)) +
        ggdist::stat_histinterval(
          fill = "grey70",
          slab_color = "gray50",
          outline_bars = TRUE,
          alpha = 0.75,
          point_alpha = 0,
          slab_linewidth = 0.5,
          breaks = breaks,
          interval_alpha = 0
        ) +
        ggplot2::geom_vline(xintercept = testval, color = color_select, linewidth = 1.5) +
        ggplot2::annotate("text", x = testval, y = 0.95,
                          label = sprintf("%s = %.3f (%s)", cpt$p_label, x$balance_test$pval, status_text),
                          # keep the label inside the panel: left of the line when the
                          # statistic sits in the right half
                          hjust = if (testval > (x_min + x_max) / 2) 1.1 else -0.1,
                          size = 3.5, fontface = "bold", color = color_select) +
        g_theme() +
        ggplot2::labs(
          title = "B. Joint Classification Permutation Test",
          x = stat_label,
          y = "Density",
          caption = sprintf("Note: Joint %d-class test. Classifier = %s, alpha = %s.%s",
                            length(x$arms) + 1L,
                            paste(x$balance_test$class.methods, collapse = ", "), format(x$alpha),
                            cpt$caption)
        ) +
        ggplot2::scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(expand = c(0, 0))
    }

    # Panel C: Treatment effect estimates (faceted by arm)
    if ("effects" %in% which && has_effects) {
      # Colors for estimators
      col_dim        <- "#506D27"
      col_ipw        <- "#F9E79F"
      col_oadj       <- "#B2C0DA"
      col_aipw       <- "#9C4643"

      any_overlap <- any(vapply(x$arms, function(arm) isTRUE(x$overlap_flag[[arm]]), logical(1L)))

      # Labels matching summary output
      est_labels <- c("DiM", "IPW", "Outcome-\nadjusted", "AIPW")

      # Build combined data frame for all arms with weight type
      effect_df_list <- lapply(x$arms, function(arm) {
        base_df <- data.frame(
          arm       = sprintf("%s vs %s", arm, x$control),
          estimator = factor(est_labels, levels = est_labels),
          estimate  = c(x$dim[[arm]]$estimate, x$ipw[[arm]]$estimate, x$oadj[[arm]]$estimate, x$aipw[[arm]]$estimate),
          se        = c(x$dim[[arm]]$std.err, x$ipw[[arm]]$std.err, x$oadj[[arm]]$std.err, x$aipw[[arm]]$std.err),
          weight    = "ATE"
        )
        if (isTRUE(x$overlap_flag[[arm]]) && !is.null(x$overlap) && !is.null(x$overlap[[arm]])) {
          ow <- x$overlap[[arm]]
          ow_df <- data.frame(
            arm       = sprintf("%s vs %s", arm, x$control),
            estimator = factor(est_labels[2:4], levels = est_labels),
            estimate  = c(ow$ipw$estimate, ow$oadj$estimate, ow$aipw$estimate),
            se        = c(ow$ipw$std.err, ow$oadj$std.err, ow$aipw$std.err),
            weight    = "ATO"
          )
          base_df <- rbind(base_df, ow_df)
        }
        base_df
      })
      effect_df <- do.call(rbind, effect_df_list)
      effect_df$arm <- factor(effect_df$arm, levels = unique(effect_df$arm))
      effect_df$weight <- factor(effect_df$weight, levels = c("ATE", "ATO"))

      # Create distributional data for ggdist
      effect_df$.dist <- lapply(seq_len(nrow(effect_df)), function(i) {
        distributional::dist_normal(effect_df$estimate[i], effect_df$se[i])
      })
      effect_df$.dist <- do.call(c, effect_df$.dist)

      ow_caption <- "Note: Point estimates with 80%, 95%, 99% CIs. Intervals based on normal approximation."
      if (any_overlap) ow_caption <- paste0(ow_caption, "\nOverlap-weighted estimates down-weight extreme propensity scores.")

      p <- ggplot2::ggplot(effect_df, ggplot2::aes(
        x = estimator, ydist = .dist, color = estimator, fill = estimator,
        shape = weight, group = interaction(estimator, weight)
      )) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
        ggdist::stat_pointinterval(
          .width = c(0.80, 0.95, 0.99),
          point_size = 3,
          point_colour = "black",
          stroke = 0.6,
          interval_size_range = c(0.8, 2.5),
          interval_alpha = 0.8,
          position = if (any_overlap) ggplot2::position_dodge(width = 0.5) else "identity"
        ) +
        ggplot2::scale_color_manual(values = c(col_dim, col_ipw, col_oadj, col_aipw), guide = "none") +
        ggplot2::scale_fill_manual(values = c(col_dim, col_ipw, col_oadj, col_aipw), guide = "none") +
        ggplot2::guides(color = "none", fill = "none") +
        ggplot2::facet_wrap(~ arm) +
        g_theme() +
        ggplot2::labs(
          title = "C. Treatment Effect Estimates by Arm",
          x = NULL,
          y = "Effect Estimate",
          caption = ow_caption
        ) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(size = 8, color = "black", angle = 45, hjust = 1),
          panel.grid.major.y = ggplot2::element_blank(),
          panel.grid.major.x = ggplot2::element_blank()
        )

      if (any_overlap) {
        p <- p +
          ggplot2::scale_shape_manual(values = c("ATE" = 21, "ATO" = 24), name = "Weighting") +
          ggplot2::theme(
            legend.position = "bottom",
            legend.background = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank()
          )
      } else {
        p <- p +
          ggplot2::scale_shape_manual(values = c("ATE" = 21), guide = "none") +
          ggplot2::theme(legend.position = "none")
      }

      plots$effects <- p
    }
  }

  # Combined multi-panel display
  if (combined && length(plots) > 1) {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
      stop("Package 'patchwork' is required for combined plots.", call. = FALSE)
    }
    # For multi-arm, stack vertically since each plot is already wide with facets
    if (x$multiarm) {
      return(patchwork::wrap_plots(plotlist = unname(plots), ncol = 1))
    } else {
      return(patchwork::wrap_plots(plotlist = unname(plots)))
    }
  }

  if (length(plots) == 1) {
    return(plots[[1]])
  }

  return(plots)
}

