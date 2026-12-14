#' Twice the log-likelihood of the negative binomial model with no coefficient
#'
#' @param y Numeric vector of responses.
#' @param offset Numeric vector of offsets; the mean is \code{exp(offset)}.
#' @param weights Numeric vector of prior weights.
#' @param theta \code{NULL} to estimate theta by maximum likelihood (on the
#'   range 1e-4 to 1e6 of the starting values of the compiled fit), or a
#'   fixed value.
#' @return A list with \code{theta} and \code{twologlik}.
#' @importFrom stats optimize
#' @noRd
.null_loglik <- function(y, offset, weights, theta = NULL) {
  use <- weights > 0
  y <- y[use]
  mu <- exp(offset[use])
  w <- weights[use]
  twologlik <- function(th) {
    2 * sum(w * (lgamma(y + th) - lgamma(th) - lgamma(y + 1) -
                   th * log1p(mu / th) + y * (log(mu) - log(th + mu))))
  }
  if (is.null(theta)) {
    opt <- optimize(function(log_theta) twologlik(exp(log_theta)),
                    c(log(1e-4), log(1e6)), maximum = TRUE, tol = 1e-10)
    theta <- exp(opt$maximum)
  }
  list(theta = theta, twologlik = twologlik(theta))
}
