# Internal helpers shared across plot functions

# Suppress R CMD check notes
utils::globalVariables(character(0))

#' @keywords internal
#' @noRd
.save_rng_state <- function() {
  if (exists(".Random.seed", envir = globalenv()))
    get(".Random.seed", envir = globalenv())
  else NULL
}

#' @keywords internal
#' @noRd
.restore_rng_state <- function(old_seed) {
  if (is.null(old_seed)) {
    # No seed existed on entry: remove one only if the call created it
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else
    assign(".Random.seed", old_seed, envir = globalenv())
}

#' @keywords internal
#' @noRd
.g_theme <- function(subtitle_color = NULL) {
  base <- ggplot2::theme(
    plot.title        = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
    panel.background  = ggplot2::element_rect(fill = "white", colour = "white",
                                              linewidth = 0.5, linetype = "solid"),
    axis.line         = ggplot2::element_line(linewidth = 0.5, color = "black"),
    axis.title.x      = ggplot2::element_text(size = 12, face = "bold"),
    axis.title.y      = ggplot2::element_text(size = 12, face = "bold"),
    axis.text.x       = ggplot2::element_text(color = "grey30", size = 10),
    axis.text.y       = ggplot2::element_text(color = "grey30", size = 10),
    panel.grid.major.x = ggplot2::element_line(colour = "grey80"),
    plot.caption      = ggplot2::element_text(hjust = 0),
    text              = ggplot2::element_text(size = 12, family = "serif"),
    legend.position   = c(0.1, 0.75),
    axis.ticks        = ggplot2::element_blank(),
    legend.background = ggplot2::element_blank(),
    panel.spacing     = ggplot2::unit(2, "lines")
  )

  if (!is.null(subtitle_color)) {
    base <- base + ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 12, face = "bold",
                                            hjust = 0.5, color = subtitle_color)
    )
  }

  base
}

#' @keywords internal
#' @noRd
.make_ci <- function(estimate, se, alpha = 0.05) {
  estimate + c(-1, 1) * stats::qnorm(1 - alpha / 2) * se
}

#' @keywords internal
#' @noRd
.validate_clusters_blocks <- function(clusters, blocks, n, paired) {
  if (!is.null(clusters)) {
    if (length(clusters) != n)
      stop("'clusters' must have the same length as the number of observations.", call. = FALSE)
    if (any(is.na(clusters)))
      stop("'clusters' contains NA values.", call. = FALSE)
  }
  if (!is.null(blocks)) {
    if (length(blocks) != n)
      stop("'blocks' must have the same length as the number of observations.", call. = FALSE)
    if (any(is.na(blocks)))
      stop("'blocks' contains NA values.", call. = FALSE)
  }
  if (paired && !is.null(blocks))
    stop("Cannot use both 'paired' and 'blocks'.", call. = FALSE)
  if (paired && !is.null(clusters))
    stop("Cannot use both 'paired' and 'clusters'.", call. = FALSE)
  if (!is.null(clusters) && !is.null(blocks)) {
    # Cluster-level permutation within blocks is only defined when every
    # cluster lies inside one block.
    spans <- vapply(split(as.character(blocks), as.character(clusters)),
                    function(b) length(unique(b)) > 1L, logical(1))
    if (any(spans))
      stop(sprintf("Each cluster must be contained within a single block. Cluster(s) spanning blocks: %s",
                   paste(names(spans)[spans], collapse = ", ")), call. = FALSE)
  }
}

#' @keywords internal
#' @noRd
.validate_clusters_treatment <- function(T, clusters) {
  # factor() drops unused cluster levels, which tapply() would return as NA
  constant <- tapply(T, factor(clusters), function(x) length(unique(x)) == 1L)
  if (!all(constant)) {
    bad <- names(constant)[!constant]
    stop(sprintf("Treatment is not constant within cluster(s): %s",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
}

#' @keywords internal
#' @noRd
.prepare_covariates_for_grf <- function(X) {
  X_grf <- as.data.frame(X)
  for (j in seq_along(X_grf)) {
    if (is.character(X_grf[[j]])) X_grf[[j]] <- as.factor(X_grf[[j]])
    if (is.ordered(X_grf[[j]]))   X_grf[[j]] <- as.numeric(X_grf[[j]])
  }
  if (any(vapply(X_grf, is.factor, logical(1)))) {
    # na.pass keeps rows with missing values (the default drops them, which
    # would misalign X with W and Y); the forests handle NA in covariates.
    mf <- stats::model.frame(~ . - 1, data = X_grf, na.action = stats::na.pass)
    X_grf <- stats::model.matrix(attr(mf, "terms"), data = mf)
  } else {
    X_grf <- as.matrix(X_grf)
  }
  X_grf
}

# Honest, tuned forests from roadrunner, with out-of-bag predictions in
# $predictions. roadrunner's note about the subsampling it tunes with is
# silenced.
#' @keywords internal
#' @noRd
.boosted_forest <- function(X, Y, seed, clusters = NULL) {
  suppressMessages(roadrunner::boosted_regression_frf(
    X = X, Y = Y, honesty = TRUE, tune.parameters = "all", seed = seed, clusters = clusters))
}

#' @keywords internal
#' @noRd
.regression_forest <- function(X, Y, seed, clusters = NULL) {
  suppressMessages(roadrunner::frf(
    x = X, y = Y, honesty = TRUE, tune.parameters = "all", seed = seed, clusters = clusters))
}

#' @keywords internal
#' @noRd
.permute_treatment <- function(T, clusters = NULL, blocks = NULL) {
  n <- length(T)

  if (is.null(clusters) && is.null(blocks)) {
    return(T[sample(n)])
  }

  # Cluster-level shuffle among the rows `idx`: for each row, the row whose
  # label it receives. Callers index T by these rows, which keeps T's class and
  # factor levels (moving label values around does not: tapply() on a factor
  # returns integer codes). Source clusters are taken in level order and
  # assigned in order of first appearance; changing that pairing, or the number
  # of sample() calls, changes seeded results.
  perm_cluster_rows <- function(idx) {
    f <- factor(clusters[idx])              # drops unused cluster levels
    cl <- as.character(f)
    first <- idx[match(levels(f), cl)]      # first row of each cluster
    src <- first[sample(length(first))]
    src[match(cl, unique(cl))]
  }

  if (!is.null(clusters) && is.null(blocks)) {
    # Shuffle cluster-level labels, map back
    return(unname(T[perm_cluster_rows(seq_len(n))]))
  }
  if (is.null(clusters) && !is.null(blocks)) {
    # Within-block permutation of individual units
    newT <- T
    for (b in unique(blocks)) {
      idx <- which(blocks == b)
      newT[idx] <- T[idx[sample(length(idx))]]
    }
    return(newT)
  }
  # Both clusters and blocks
  newT <- T
  for (b in unique(blocks)) {
    b_idx <- which(blocks == b)
    newT[b_idx] <- T[perm_cluster_rows(b_idx)]
  }
  return(newT)
}

# Threads for the forest and ferns fitters: the `fastcpt.num.threads` option when
# set, otherwise all cores but one. parallel::detectCores() starts a shell command
# on Linux (about a millisecond), and the fitters ask once per permutation, so the
# count is looked up once per session and kept.
.fastcpt_cache <- new.env(parent = emptyenv())
.fastcpt_threads <- function() {
  n_threads <- getOption("fastcpt.num.threads")
  if (!is.null(n_threads)) return(n_threads)
  if (is.null(.fastcpt_cache$cores)) {
    # one thread on a single-core machine, or when the count cannot be read
    n_cores <- parallel::detectCores() - 1L
    .fastcpt_cache$cores <- if (is.na(n_cores) || n_cores < 1L) 1L else n_cores
  }
  .fastcpt_cache$cores
}
