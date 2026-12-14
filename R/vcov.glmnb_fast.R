#' Covariance Matrix of the Coefficients of a glmnb_fast Fit
#'
#' @description
#' Returns the covariance matrix of the estimated coefficients, the inverse
#' of the expected information with theta held at its estimate, which is the
#' matrix that \code{vcov()} returns for a fit of \code{MASS::glm.nb()}.
#'
#' @param object An object of class \code{"glmnb_fast"}.
#' @param complete Logical; if \code{TRUE}, coefficients dropped because of
#'   linear dependence get rows and columns of \code{NA}, as in \code{vcov()}
#'   for \code{"glm"} objects. If \code{FALSE} (default), they are left out,
#'   as in \code{vcov()} for a fit of \code{MASS::glm.nb()}.
#' @param ... Not used.
#'
#' @return A square numeric matrix with the names of the coefficients as row
#'   and column names.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' vcov(fit)
#'
#' @importFrom stats vcov
#' @export
vcov.glmnb_fast <- function(object, complete = FALSE, ...) {
  v <- object$cov.unscaled
  if (!complete) {
    return(v)
  }
  nm <- names(object$coefficients)
  out <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
  out[rownames(v), colnames(v)] <- v
  out
}
