#' Sequential likelihood ratio tests of the terms of one fit
#'
#' @param object A fit of \code{glmnb_fast()}.
#' @return An object of class \code{c("anova", "data.frame")}; see
#'   \code{anova.glmnb_fast()}.
#' @importFrom stats coef formula model.matrix pchisq terms
#' @noRd
.anova_sequential <- function(object) {
  X <- model.matrix(object)
  assign <- attr(X, "assign")
  labels <- attr(terms(object), "term.labels")
  keep <- !is.na(coef(object))
  y <- object$y
  offset <- object$offset
  if (is.null(offset)) {
    offset <- rep(0, length(y))
  }
  weights <- object$prior.weights
  fixed <- isTRUE(object$fixed.theta)
  theta_fixed <- if (fixed) object$theta else NULL
  steps <- c(0L, seq_along(labels))
  n_step <- length(steps)
  theta <- twologlik <- rank <- numeric(n_step)
  for (k in seq_len(n_step)) {
    if (k == n_step) {
      # The full model is the fit itself.
      theta[k] <- object$theta
      twologlik[k] <- object$twologlik
      rank[k] <- object$rank
      next
    }
    cols <- keep & assign <= steps[k]
    if (!any(cols)) {
      fit <- .null_loglik(y, offset, weights, theta_fixed)
    } else {
      fit <- glmnb_fit_fast(X[, cols, drop = FALSE], y, offset = offset,
                            weights = weights, theta = theta_fixed,
                            control = object$control)
      if (!fit$converged) {
        warning(sprintf("the fit of the model up to the term '%s' did not ",
                        if (steps[k] == 0L) "(Intercept)" else
                          labels[steps[k]]),
                "converge: ", fit$status, call. = FALSE)
      }
    }
    theta[k] <- fit$theta
    twologlik[k] <- fit$twologlik
    rank[k] <- sum(cols)
  }
  n_obs <- object$df.residual + object$rank
  df <- c(NA, diff(rank))
  lr <- c(NA, diff(twologlik))
  p_value <- c(NA, pchisq(lr[-1L], df[-1L], lower.tail = FALSE))
  p_value[!is.na(df) & df == 0] <- NA
  table <- data.frame(theta = theta, Df = df, "LR stat." = lr,
                      "Resid. Df" = n_obs - rank, "2 x log-lik." = twologlik,
                      "Pr(>Chi)" = p_value, check.names = FALSE)
  rownames(table) <- c("NULL", labels)
  how <- if (fixed) {
    paste0("theta fixed at ", format(object$theta))
  } else {
    "theta re-estimated in each model"
  }
  structure(table,
            heading = c("Likelihood ratio tests of negative binomial models\n",
                        paste0("Response: ",
                               paste(deparse(formula(object)[[2L]]),
                                     collapse = "")),
                        paste0("\nTerms added sequentially (first to last); ",
                               how, "\n")),
            class = c("anova", "data.frame"))
}
