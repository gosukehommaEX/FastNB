#' Print a glmnb_fast Fit
#'
#' @description
#' Prints the call, the coefficients, the degrees of freedom, the deviances,
#' the AIC and the estimate of theta of a fit of \code{\link{glmnb_fast}}, in
#' the layout of \code{print()} for a fit of \code{MASS::glm.nb()}.
#'
#' @param x An object of class \code{"glmnb_fast"}.
#' @param digits Number of significant digits. Defaults to
#'   \code{max(3, getOption("digits") - 3)}.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' print(fit)
#'
#' @export
print.glmnb_fast <- function(x, digits = max(3L, getOption("digits") - 3L),
                             ...) {
  cat("\nCall:  ", paste(deparse(x$call), sep = "\n", collapse = "\n"),
      "\n\n", sep = "")
  cat("Coefficients:\n")
  print.default(format(x$coefficients, digits = digits), print.gap = 2L,
                quote = FALSE)
  cat("\nDegrees of Freedom:", x$df.null, "Total (i.e. Null); ",
      x$df.residual, "Residual\n")
  cat("Null Deviance:\t   ", format(signif(x$null.deviance, digits)),
      "\nResidual Deviance:", format(signif(x$deviance, digits)), "\tAIC:",
      format(signif(x$aic, digits)), "\n")
  cat("Theta:", format(signif(x$theta, digits)),
      if (isTRUE(x$fixed.theta)) "(fixed)" else "", "\n")
  if (!isTRUE(x$converged)) {
    cat("Warning: the iteration did not converge\n")
  }
  invisible(x)
}
