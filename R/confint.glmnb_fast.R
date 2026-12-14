#' Wald Confidence Intervals for the Coefficients of a glmnb_fast Fit
#'
#' @description
#' Computes Wald confidence intervals, \code{coef -/+ z * se}, where \code{z}
#' is the standard normal quantile for \code{level} and \code{se} the
#' standard error from \code{\link{vcov.glmnb_fast}}. These are the intervals
#' of \code{confint.default()}. (\code{confint()} for a fit of
#' \code{MASS::glm.nb()} gives profile likelihood intervals instead.)
#'
#' @param object An object of class \code{"glmnb_fast"}.
#' @param parm Optional names or indices of the coefficients. All
#'   coefficients by default.
#' @param level The confidence level, a single number in (0, 1). Defaults to
#'   0.95.
#' @param ... Not used.
#'
#' @return A matrix with one row per coefficient and columns for the lower
#'   and upper limits, labelled in percent (for example \code{"2.5 \%"} and
#'   \code{"97.5 \%"}).
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' confint(fit)
#' exp(confint(fit, "SexM"))
#'
#' @importFrom stats confint qnorm
#' @export
confint.glmnb_fast <- function(object, parm, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || !(level > 0) ||
      !(level < 1)) {
    stop("'level' must be a single number in (0, 1).", call. = FALSE)
  }
  cf <- object$coefficients
  pnames <- names(cf)
  if (missing(parm)) {
    parm <- pnames
  } else if (is.numeric(parm)) {
    parm <- pnames[parm]
  }
  if (anyNA(parm) || !all(parm %in% pnames)) {
    stop("'parm' must name or index coefficients of the model.",
         call. = FALSE)
  }
  a <- (1 - level) / 2
  a <- c(a, 1 - a)
  labels <- paste(format(100 * a, trim = TRUE, scientific = FALSE,
                         digits = 3), "%")
  se <- sqrt(diag(vcov.glmnb_fast(object, complete = TRUE)))[parm]
  z <- qnorm(a)
  ci <- cbind(cf[parm] + z[1L] * se, cf[parm] + z[2L] * se)
  dimnames(ci) <- list(parm, labels)
  ci
}
