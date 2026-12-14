#' Summary of a glmnb_fast Fit
#'
#' @description
#' Summarizes a fit of \code{\link{glmnb_fast}} in the form of
#' \code{summary()} for a fit of \code{MASS::glm.nb()}: Wald z tests of the
#' coefficients with the dispersion taken to be 1, the deviances, the AIC,
#' the estimate of theta with its standard error, and twice the maximized
#' log-likelihood.
#'
#' @param object An object of class \code{"glmnb_fast"}.
#' @param ... Not used.
#'
#' @return An object of class \code{"summary.glmnb_fast"}, a list with
#'   elements \code{call}, \code{coefficients} (a matrix with columns
#'   \code{Estimate}, \code{Std. Error}, \code{z value} and
#'   \code{Pr(>|z|)}, without the coefficients dropped because of linear
#'   dependence), \code{aliased}, \code{dispersion} (1), \code{df},
#'   \code{deviance}, \code{null.deviance}, \code{df.residual},
#'   \code{df.null}, \code{aic}, \code{iter}, \code{theta}, \code{SE.theta},
#'   \code{twologlik}, \code{fixed.theta}, \code{converged} and
#'   \code{cov.unscaled}.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' summary(fit)
#' summary(fit)$coefficients
#'
#' @importFrom stats pnorm
#' @export
summary.glmnb_fast <- function(object, ...) {
  aliased <- is.na(object$coefficients)
  est <- object$coefficients[!aliased]
  se <- sqrt(diag(object$cov.unscaled))
  zval <- est / se
  coefficients <- cbind(est, se, zval, 2 * pnorm(-abs(zval)))
  dimnames(coefficients) <- list(names(est), c("Estimate", "Std. Error",
                                               "z value", "Pr(>|z|)"))
  out <- list(call = object$call,
              coefficients = coefficients,
              aliased = aliased,
              dispersion = 1,
              df = c(object$rank, object$df.residual, length(aliased)),
              deviance = object$deviance,
              null.deviance = object$null.deviance,
              df.residual = object$df.residual,
              df.null = object$df.null,
              aic = object$aic,
              iter = object$iter,
              theta = object$theta,
              SE.theta = object$SE.theta,
              twologlik = object$twologlik,
              fixed.theta = object$fixed.theta,
              converged = object$converged,
              cov.unscaled = object$cov.unscaled)
  class(out) <- "summary.glmnb_fast"
  out
}
