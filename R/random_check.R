# MAIN RANDOM CHECK FUNCTION FOR BINARY TREATMENTS ####
#
# Suppress R CMD check notes for non-standard evaluation in ggplot
utils::globalVariables(c("val", "var"))
#
#
# This measure of variable importance is explained in the appendix: grf's split-frequency measure. Function to arrange scores
#
#' Variable Importance Function
#' @param model A forest fitted by \code{roadrunner::frf} with
#'   \code{honesty = TRUE}, such as the first boosting step of the propensity
#'   model in a \code{\link{random_check}} result
#'   (\code{result$prop.model.real$forests[[1]]}).
#' @description
#' This convenience function takes a fitted forest and returns a data frame of
#' variable importance scores: the depth-weighted share of splits on each
#' covariate.
#'
#' @return A data frame with columns `varname` (column names of the input data) and
#'   `vip` (variable importance scores), sorted in decreasing order of importance.
#'
#' @examples
#' \donttest{
#' x <- data.frame(X1 = rnorm(1000), X2 = rnorm(1000))
#' y <- x$X1 + rnorm(1000)
#' model <- roadrunner::frf(x = x, y = y, honesty = TRUE)
#' vip(model)
#' }
#' @export
vip <- function(model){
  if (!inherits(model, "frf"))
    stop("vip() needs a forest fitted by roadrunner::frf() with honesty = TRUE.", call. = FALSE)
  scores <- roadrunner::variable_importance(model)
  varnames <- model$independent.variable.names
  vip_scores <- data.frame(varname = varnames, vip = as.numeric(scores))
  vip_scores[order(vip_scores$vip, decreasing = TRUE),]
}
#
#' Balance Permutation Test
#
#' @param W_real Real treatment assignment vector.
#' @param W_sim Simulated treatment assignment vector. If not provided, permuted W_real is used.
#' @param X Pre-treatment covariate matrix or data frame.
#' @param R.seed Random seed used in set.seed (for replicability).
#' @param forest.seed Random seed for the forests (for replicability).
#' @param breaks Number of breaks in output histogram. Default is 25.
#' @param facet facet by treatment assignment. Default is FALSE.
#' @description
#' This is the main balance permutation test function. First, the function attempts to model treatment assignment (W_real) as a function of pre-treatment covariates (X). It does so using an honest, boosted random forest (see Ghosal and Hooker 2018) with built-in hyperparameter tuning. This model is used to generate real treatment propensity scores. Then, we build a second boosted random forest model using the same pre-treatment covariates and tuning parameter settings but with either simulated, or randomly permuted, treatment assignment as the outcome variable. The function proceeds to output both the real and null treatment propensity scores as well as diagnostics and a plot comparing the distributions.
#'
#' The purpose of this exercise is to compare the real treatment propensity distribution to a null distribution where treatment assignment is correctly orthogonal to pre-treatment covariates. To interpret the results, it's advisable to notice any extreme, deterministic treatment propensity scores near zero or one, or any other divergences from design expectations. In general, if randomization succeeded the two distributions should closely overlap with similar means and variances. If the results are at all unclear, it's advisable to estimate average treatment effects via a method that accounts for propensity to treatment (e.g., augmented inverse propensity weighting, overlap weighting, etc.).
#'
#' @return A named list containing:
#' \item{prop.model.real}{Fitted boosted regression forest for real treatment assignment.}
#' \item{prop.model.real.tuning}{Tuning parameters from the real propensity model.}
#' \item{treat.props.real}{Predicted treatment propensity scores for real assignment.}
#' \item{imp.predictors}{Variable importance scores from the real propensity model.}
#' \item{prop.model.sim}{Fitted boosted regression forest for simulated/permuted assignment.}
#' \item{prop.model.sim.tuning}{Tuning parameters from the simulated propensity model.}
#' \item{treat.props.sim}{Predicted treatment propensity scores for simulated assignment.}
#' \item{plot.df}{Data frame used to generate the diagnostic plot.}
#' \item{plot}{ggplot object showing overlapping propensity score distributions.}
#'
#' @examples
#' \donttest{
#' n <- 1000
#' p <- 20
#' X <- matrix(rnorm(n*p,0,1),n,p)
#' w_real <- rbinom(n, 1, ifelse(.021 + abs(.4*X[,4] - .5*X[,8]) < 1,
#'                  .021 + abs(.4*X[,4] - .5*X[,8]), 1))
#' df <- data.frame(w_real,X)
#' r.check <- random_check(W_real = df$w_real,
#'                         X = subset(df, select = -w_real))
#' r.check$plot
#' }
#' @param clusters Optional vector of cluster identifiers (same length as \code{W_real}). When
#'   provided, the null permutation shuffles treatment labels at the cluster level and the
#'   propensity models receive cluster information. Treatment must be constant within each cluster.
#' @param blocks Optional vector of block identifiers (same length as \code{W_real}). When
#'   provided, the null permutation is restricted to within each block.
#' @param grf.seed Deprecated: the old name of `forest.seed`. Its value is used, with a warning,
#'   when `forest.seed` is not given.
#' @export
random_check <- function(W_real, W_sim = NULL, X, R.seed = 1995, forest.seed = 1995, breaks = 25, facet = FALSE,
                         clusters = NULL, blocks = NULL, grf.seed = NULL){

  # `grf.seed` was the forests' seed before the forests came from roadrunner
  if (!is.null(grf.seed)) {
    warning("'grf.seed' is deprecated; use 'forest.seed'.", call. = FALSE)
    if (missing(forest.seed)) forest.seed <- grf.seed
  }

  # Save and restore RNG state
  old_seed <- .save_rng_state()
  on.exit(.restore_rng_state(old_seed), add = TRUE)

  #Set the seed, default is 1995
  set.seed(R.seed)

  #Check inputs for correct formats
  if(!is.vector(W_real))
    stop("Error: W_real must be a vector")

  if(!is.vector(W_sim) && !is.null(W_sim))
    stop("Error: W_sim must be a vector or NULL.")

  if(!is.matrix(X) && !is.data.frame(X))
    stop("Error: X must be a matrix or data frame.")

  # NA/NaN checks
  if (any(is.na(W_real)))
    stop("W_real contains NA values. Remove or impute before running random_check().", call. = FALSE)

  if (!is.null(W_sim) && any(is.na(W_sim)))
    stop("W_sim contains NA values. Remove or impute before running random_check().", call. = FALSE)

  if (any(is.na(as.matrix(X))))
    warning("X contains NA or NaN values. Results may be unreliable; consider imputing before running random_check().", call. = FALSE)

  # Inf check — catches log(0), 1/0, etc.
  X_df_tmp <- as.data.frame(X)
  num_cols <- vapply(X_df_tmp, is.numeric, logical(1))
  if (any(num_cols) && any(is.infinite(as.matrix(X_df_tmp[num_cols]))))
    stop("X contains Inf or -Inf values. Remove or replace before running random_check().", call. = FALSE)

  .validate_clusters_blocks(clusters, blocks, length(W_real), paired = FALSE)
  if (!is.null(clusters)) .validate_clusters_treatment(W_real, clusters)

  #Print message if permutation selected
  if (getOption("MLbalance.verbose", TRUE)) {
    if(is.null(W_sim)){
      message("No Simulated Assignment Vector Provided, Null Distribution Generated Using Permutated Treatment Assignment.\n")} else {
        message("Simulated Assignment Vector Provided, Null Distribution Generated Using Simulated Treatment Assignment.\n")
      }

    #Print simple count table(s)
    if(length(unique(W_real)) <= 2 & !is.null(W_sim)){message("Simple Count Table(s)\n"); message(paste(utils::capture.output(print(table(W_real))), collapse = "\n")); message(paste(utils::capture.output(print(table(W_sim))), collapse = "\n"))}
  }

  # Build numeric matrix for the forests: ordered factors → numeric, unordered → one-hot
  X_matrix <- .prepare_covariates_for_grf(X)

  # Coerce treatment to numeric for the forests (consistent with balance())
  if (!is.numeric(W_real)) {
    W_real <- as.numeric(as.factor(W_real)) - 1
  }
  if (!is.null(W_sim) && !is.numeric(W_sim)) {
    W_sim <- as.numeric(as.factor(W_sim)) - 1
  }

  #Check if simulated treatment assignments provided, if not, permute the real treatment assignment vector.
  if(is.null(W_sim)){
    set.seed(R.seed + 1L)
    W_sim <- .permute_treatment(W_real, clusters, blocks)
  }

  # Build a treatment propensity model with the real treatment assignment vector: an honest, tuned boosted regression forest.
  g.real  <- .boosted_forest(X_matrix, W_real, seed = forest.seed, clusters = clusters)

  # Build a treatment propensity model with the simulated treatment assignment vector.
  g.sim   <- .boosted_forest(X_matrix, W_sim, seed = forest.seed, clusters = clusters)

  # Build a data frame for the diagnostics plot
  plot.df <- data.frame(var = factor(c(rep("Real",NROW(g.real$predictions)),rep("Null",NROW(g.sim$predictions))),
                                     levels = c("Null", "Real")),
                        treat = c(W_real, W_sim),
                        val = c(g.real$predictions,g.sim$predictions))

  #Create the overlapping histogram ggplot2 (only if optional plotting deps installed)
  if (requireNamespace("ggplot2", quietly = TRUE) &&
      requireNamespace("ggdist", quietly = TRUE)) {
    g <- ggplot2::ggplot(plot.df, ggplot2::aes(x = val, fill = var)) +
      ggdist::stat_histinterval(slab_color = "gray70",
                                outline_bars = TRUE,
                                alpha = .75,
                                point_alpha = 0,
                                slab_linewidth = .5,
                                breaks = breaks,
                                interval_alpha = 0) +
      ggplot2::geom_vline(xintercept = mean(g.real$predictions), color = "darkorange1", linetype = "dotdash", linewidth = .5) +
      ggplot2::geom_vline(xintercept = mean(g.sim$predictions),  color = "dodgerblue1", linetype = "dotdash", linewidth = .5) +
      .g_theme() +
      ggplot2::xlab("Treatment Propensity Scores") +
      ggplot2::ylab("Density") +
      ggplot2::labs(caption = expression(italic("Note: Dotted lines represent mean values for the null and real treatment propensity distributions."))) +
      ggplot2::scale_fill_manual(values = c("dodgerblue1", "darkorange1")) +
      ggplot2::guides(fill = ggplot2::guide_legend(title = "")) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      if (max(plot.df$val) > 1 | min(plot.df$val) < 0) {
        ggplot2::scale_x_continuous(expand = c(0, 0))
      } else {
        ggplot2::scale_x_continuous(limits = c(0, 1.01), expand = c(0, 0))
      }

    if (isTRUE(facet)) g <- g + ggplot2::facet_wrap(~treat)
  } else {
    g <- NULL
    warning("Packages 'ggplot2' and 'ggdist' are required to build the diagnostic plot. Returning plot = NULL.", call. = FALSE)
  }

  #Create the results object list
  results <- list(
    "prop.model.real"        = g.real,
    "prop.model.real.tuning" = g.real$forests[[1]]$tunable.params,
    "treat.props.real"       = g.real$predictions,
    "imp.predictors"         = vip(g.real$forests[[1]]),
    "prop.model.sim"         = g.sim,
    "prop.model.sim.tuning"  = g.sim$forests[[1]]$tunable.params,
    "treat.props.sim"        = g.sim$predictions,
    "plot.df"                = plot.df,
    "plot"                   = g,
    "clusters"               = clusters,
    "blocks"                 = blocks)

  #return the results
  return(results)
}
#
