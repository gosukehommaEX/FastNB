#' Likelihood Ratio Tests for Negative Binomial Fits
#'
#' @description
#' Likelihood ratio tests for fits of \code{\link{glmnb_fast}}: of the terms
#' of one model added sequentially, or of a sequence of nested models.
#' Theta is re-estimated in every model unless it was held fixed.
#'
#' @details
#' With one fit, the terms of its formula are added one at a time, from the
#' first to the last, and each model of the sequence is refitted by
#' \code{\link{glmnb_fit_fast}} with the same response, prior weights, offset
#' and control, so that every row tests one term with theta re-estimated
#' under both models. (\code{anova()} for a fit of \code{MASS::glm.nb()}
#' holds theta at its estimate in the largest model instead, and says so in
#' a warning.) When theta was fixed in the fit (the argument \code{theta} of
#' \code{\link{glmnb_fast}}), it is held at the same value in every model,
#' and the table gives the statistics and P values of
#' \code{anova(glm(..., family = MASS::negative.binomial(theta)),
#' test = "Chisq", dispersion = 1)}.
#' The first row is the model with the intercept only, or the model with no
#' coefficient (the mean equal to the exponential of the offset) when the
#' formula has no intercept. Coefficients that are not estimable in the
#' full model (\code{NA}) are left out of every model, so a term with none
#' left adds 0 degrees of freedom and has no test.
#'
#' With several fits, the models are sorted by their residual degrees of
#' freedom, from the largest, and each is compared with the one before it.
#' The values (theta, residual degrees of freedom, twice the log-likelihood,
#' the statistics and the P values) are those of \code{anova()} for the same
#' fits of \code{MASS::glm.nb()}; the table is printed in the layout of the
#' tables of \code{\link[stats]{anova}}. The fits must have the same
#' response and the same number of observations, and should be nested;
#' this is not checked.
#'
#' @param object A fit of \code{\link{glmnb_fast}}.
#' @param ... Further fits of \code{\link{glmnb_fast}} to be compared with
#'   \code{object}.
#' @param test The test: \code{"Chisq"} (default; \code{"LRT"} is accepted
#'   as a synonym), the likelihood ratio test referred to the chi-squared
#'   distribution, the only test implemented.
#'
#' @return An object of class \code{c("anova", "data.frame")} with a heading.
#' For one fit, one row per model of the sequence (the first labelled
#' \code{"NULL"}, the others by the term added) and the columns
#' \code{theta}, \code{Df} (degrees of freedom of the term), \code{LR stat.},
#' \code{Resid. Df}, \code{2 x log-lik.} and \code{Pr(>Chi)}. For several
#' fits, one row per model in the order of the comparisons and the columns
#' \code{theta}, \code{Resid. Df}, \code{2 x log-lik.}, \code{Df},
#' \code{LR stat.} and \code{Pr(>Chi)}; the heading gives the formulas.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex + Age + Eth, data = MASS::quine)
#' anova(fit)
#' fit0 <- glmnb_fast(Days ~ Sex, data = MASS::quine)
#' anova(fit0, fit)
#'
#' @seealso \code{\link{glmnb_fast}}, \code{\link{logLik.glmnb_fast}}
#' @importFrom stats anova formula pchisq
#' @export
anova.glmnb_fast <- function(object, ..., test = "Chisq") {
  if (!(identical(test, "Chisq") || identical(test, "LRT"))) {
    warning("only likelihood ratio (chi-squared) tests are implemented.",
            call. = FALSE)
  }
  dots <- list(...)
  if (length(dots) == 0L) {
    return(.anova_sequential(object))
  }
  fits <- c(list(object), dots)
  if (!all(vapply(fits, inherits, logical(1), what = "glmnb_fast"))) {
    stop("not all objects are fits of glmnb_fast().", call. = FALSE)
  }
  response <- vapply(fits, function(m) {
    paste(deparse(formula(m)[[2L]]), collapse = "")
  }, character(1))
  if (length(unique(response)) > 1L) {
    stop("the models do not have the same response.", call. = FALSE)
  }
  n_obs <- vapply(fits, function(m) length(m$residuals), integer(1))
  if (length(unique(n_obs)) > 1L) {
    stop("the models were not all fitted to the same number of ",
         "observations.", call. = FALSE)
  }
  df_resid <- vapply(fits, function(m) as.numeric(m$df.residual), numeric(1))
  ord <- order(-df_resid)
  fits <- fits[ord]
  df_resid <- df_resid[ord]
  twologlik <- vapply(fits, function(m) m$twologlik, numeric(1))
  df <- c(NA, -diff(df_resid))
  lr <- c(NA, diff(twologlik))
  p_value <- c(NA, pchisq(lr[-1L], df[-1L], lower.tail = FALSE))
  table <- data.frame(theta = vapply(fits, function(m) m$theta, numeric(1)),
                      "Resid. Df" = df_resid, "2 x log-lik." = twologlik,
                      Df = df, "LR stat." = lr, "Pr(>Chi)" = p_value,
                      check.names = FALSE)
  rownames(table) <- seq_along(fits)
  formulas <- vapply(fits, function(m) {
    paste(deparse(formula(m)), collapse = " ")
  }, character(1))
  structure(table,
            heading = c("Likelihood ratio tests of negative binomial models\n",
                        paste0("Model ", seq_along(fits), ": ", formulas,
                               collapse = "\n")),
            class = c("anova", "data.frame"))
}
