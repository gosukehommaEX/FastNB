#' Log-Likelihood of a glmnb_fast Fit
#'
#' @description
#' Returns the maximized log-likelihood. The number of parameters counts
#' theta unless it was held fixed, as in \code{logLik()} for a fit of
#' \code{MASS::glm.nb()}, so that \code{AIC()} and \code{BIC()} agree with
#' those of \code{MASS::glm.nb()}.
#'
#' @param object An object of class \code{"glmnb_fast"}.
#' @param ... Not used.
#'
#' @return An object of class \code{"logLik"} with attributes \code{df} (the
#'   rank of the model matrix plus 1 when theta is estimated) and \code{nobs}
#'   (the number of observations, including those with weight 0, as in
#'   \code{logLik()} for a fit of \code{MASS::glm.nb()}).
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' logLik(fit)
#' AIC(fit)
#'
#' @importFrom stats logLik
#' @export
logLik.glmnb_fast <- function(object, ...) {
  structure(object$twologlik / 2,
            df = object$rank + if (isTRUE(object$fixed.theta)) 0L else 1L,
            nobs = sum(!is.na(object$residuals)),
            class = "logLik")
}
