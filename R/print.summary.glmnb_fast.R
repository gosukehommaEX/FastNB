#' Print the Summary of a glmnb_fast Fit
#'
#' @description
#' Prints the summary of a fit of \code{\link{glmnb_fast}} in the layout of
#' \code{summary()} for a fit of \code{MASS::glm.nb()}.
#'
#' @param x An object of class \code{"summary.glmnb_fast"}.
#' @param digits Number of significant digits. Defaults to
#'   \code{max(3, getOption("digits") - 3)}.
#' @param signif.stars Logical; whether significance stars are printed.
#'   Defaults to \code{getOption("show.signif.stars")}.
#' @param ... Further arguments passed to \code{\link[stats]{printCoefmat}}.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
#' print(summary(fit), digits = 4)
#'
#' @importFrom stats printCoefmat
#' @export
print.summary.glmnb_fast <- function(x,
                                     digits = max(3L, getOption("digits") - 3L),
                                     signif.stars = getOption("show.signif.stars"),
                                     ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"),
      "\n\n", sep = "")
  n_aliased <- sum(x$aliased)
  if (n_aliased > 0L) {
    cat("Coefficients: (", n_aliased,
        " not defined because of singularities)\n", sep = "")
  } else {
    cat("Coefficients:\n")
  }
  printCoefmat(x$coefficients, digits = digits, signif.stars = signif.stars,
               na.print = "NA", ...)
  cat("\n(Dispersion parameter for Negative Binomial(",
      format(round(x$theta, 4)), ") family taken to be 1)\n\n", sep = "")
  cat(apply(cbind(paste(format(c("Null", "Residual"), justify = "right"),
                        "deviance:"),
                  format(c(x$null.deviance, x$deviance),
                         digits = max(5L, digits + 1L)),
                  " on",
                  format(c(x$df.null, x$df.residual)),
                  " degrees of freedom\n"),
            1L, paste, collapse = " "), sep = "")
  cat("AIC: ", format(x$aic, digits = max(4L, digits + 1L)), "\n\n",
      "Number of Newton iterations: ", x$iter, "\n\n", sep = "")
  if (isTRUE(x$fixed.theta)) {
    cat("              Theta: ", format(round(x$theta, digits)),
        " (fixed)\n", sep = "")
  } else {
    cat("              Theta: ", format(round(x$theta, digits)), "\n",
        "          Std. Err.: ", format(round(x$SE.theta, digits)), "\n",
        sep = "")
  }
  if (!isTRUE(x$converged)) {
    cat("Warning: the iteration did not converge\n")
  }
  cat("\n 2 x log-likelihood: ", format(round(x$twologlik, digits)), "\n",
      sep = "")
  invisible(x)
}
