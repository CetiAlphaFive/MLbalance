# The causal forest and its average treatment effect, from MLbalance's own
# copy of the frf forest engine (R/frf_engine.R, see dev/frf-engine/).

#' @keywords internal
#' @noRd
.causal_forest <- function(...) .frf$causal_frf(...)

#' @keywords internal
#' @noRd
.average_treatment_effect <- function(forest, target.sample = "all")
  .frf$average_treatment_effect(forest, target.sample = target.sample)

#' Methods for the causal forests returned by balance()
#'
#' \code{balance()} returns its fitted causal forests in \code{$cf}. They
#' are grown by MLbalance's own copy of the frf forest engine and have class
#' \code{causal_frf}.
#'
#' @param object,x A causal forest from \code{balance()$cf}.
#' @param ... Further arguments: for \code{predict}, \code{newdata} (a matrix
#'   with the columns the forest was grown on; out-of-bag predictions when
#'   omitted), \code{estimate.variance} and \code{num.threads}.
#' @return \code{predict} returns a data frame with the estimated conditional
#'   average treatment effects in \code{predictions}; \code{print} returns
#'   \code{x} invisibly.
#' @name causal_frf-methods
#' @export
predict.causal_frf <- function(object, ...) .frf$predict.causal_frf(object, ...)

#' @rdname causal_frf-methods
#' @export
print.causal_frf <- function(x, ...) .frf$print.causal_frf(x, ...)
