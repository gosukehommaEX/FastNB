#' Fast Negative Binomial Regression from a Design Matrix
#'
#' @description
#' Fits the negative binomial regression model with a log link to a design
#' matrix and a response vector, without the model frame and the fitted
#' object that \code{\link{glmnb_fast}} builds. It is meant for repeated fits
#' inside simulation loops, where the design matrix is formed once. The
#' estimates are those of \code{\link{glmnb_fast}} and \code{MASS::glm.nb()}.
#'
#' @details
#' The model and the algorithm are described in \code{\link{glmnb_fast}}.
#' The design matrix must have full column rank; unlike
#' \code{\link{glmnb_fast}}, no column is dropped when it does not. The
#' function gives no warning when the iteration does not converge; the
#' element \code{converged} of the result says whether it did.
#'
#' @param x A numeric design matrix with one row per observation and full
#'   column rank. Include a column of ones for an intercept.
#' @param y A numeric vector of non-negative responses (counts), one per row
#'   of \code{x}.
#' @param offset An optional numeric vector of offsets on the log scale (for
#'   example \code{log(exposure)}). \code{NULL} (default) means no offset.
#' @param weights An optional numeric vector of non-negative prior weights.
#'   \code{NULL} (default) gives every observation weight 1.
#' @param theta An optional single positive number. When given, theta is held
#'   at this value and only the coefficients are estimated. \code{NULL}
#'   (default) estimates theta.
#' @param init.theta An optional single positive starting value of theta.
#'   \code{NULL} (default) uses the moment estimator of
#'   \code{MASS::theta.ml()} at the starting fit.
#' @param start An optional numeric vector of starting values of the
#'   coefficients. \code{NULL} (default) uses one weighted least squares step
#'   of the Poisson model.
#' @param control A list with elements \code{epsilon} (convergence
#'   tolerance) and \code{maxit} (largest number of iterations), as returned
#'   by \code{\link[stats]{glm.control}()} (default).
#'
#' @return A list with elements
#' \describe{
#'   \item{\code{coefficients}}{Named vector of the estimated coefficients.}
#'   \item{\code{vcov}}{Their covariance matrix, the inverse of the expected
#'     information with theta held at its estimate (as in
#'     \code{vcov(MASS::glm.nb(...))}).}
#'   \item{\code{theta}}{Estimate (or fixed value) of theta.}
#'   \item{\code{SE.theta}}{Standard error of the estimate of theta, from the
#'     observed information at the fitted means (as in
#'     \code{MASS::theta.ml()}); \code{NA} when theta is fixed.}
#'   \item{\code{twologlik}}{Twice the maximized log-likelihood.}
#'   \item{\code{fitted.values}}{Fitted means.}
#'   \item{\code{iter}}{Number of Newton iterations.}
#'   \item{\code{converged}}{Logical; whether the iteration converged.}
#'   \item{\code{status}}{\code{"converged"}, \code{"iteration limit
#'     reached"}, \code{"step halving failed"}, \code{"singular
#'     information"} or \code{"non-finite starting values"}. The estimates
#'     are \code{NA} in the last two cases.}
#' }
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x <- cbind(1, rbinom(n, 1, 0.5), rnorm(n))
#' exposure <- runif(n, 0.5, 1.5)
#' y <- rnbinom(n, size = 1.5, mu = exposure * exp(x %*% c(0.2, -0.5, 0.3)))
#' fit <- glmnb_fit_fast(x, y, offset = log(exposure))
#' fit$coefficients
#' fit$theta
#'
#' @seealso \code{\link{glmnb_fast}}, \code{\link{nbcontrast_fast}}
#' @importFrom stats glm.control
#' @export
glmnb_fit_fast <- function(x, y, offset = NULL, weights = NULL, theta = NULL,
                           init.theta = NULL, start = NULL,
                           control = glm.control()) {
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("'x' must be a numeric matrix.", call. = FALSE)
  }
  n <- nrow(x)
  p <- ncol(x)
  if (p < 1L) {
    stop("'x' must have at least one column.", call. = FALSE)
  }
  if (!is.numeric(y) || length(y) != n || anyNA(y) || any(y < 0) ||
      any(!is.finite(y))) {
    stop("'y' must be a vector of non-negative finite numbers, one per row ",
         "of 'x'.", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop("'x' must not contain missing or non-finite values.", call. = FALSE)
  }
  offset <- .check_offset(offset, n)
  weights <- .check_weights(weights, n)
  fix <- !is.null(theta)
  theta0 <- if (fix) {
    .check_theta(theta, "theta")
  } else if (!is.null(init.theta)) {
    .check_theta(init.theta, "init.theta")
  } else {
    0
  }
  if (!is.null(start) &&
      (!is.numeric(start) || length(start) != p || any(!is.finite(start)))) {
    stop("'start' must be a numeric vector of length ncol(x).", call. = FALSE)
  }
  control <- .check_control(control)
  storage.mode(x) <- "double"
  res <- glmnb_fit_cpp(x, as.double(y), offset, weights,
                       if (is.null(start)) NULL else as.double(start),
                       theta0, fix, control$epsilon, control$maxit, 0L)
  names_x <- colnames(x)
  if (is.null(names_x)) {
    names_x <- paste0("x", seq_len(p))
  }
  coefficients <- res$coefficients
  names(coefficients) <- names_x
  vcov <- res$cov
  dimnames(vcov) <- list(names_x, names_x)
  list(coefficients = coefficients,
       vcov = vcov,
       theta = res$theta,
       SE.theta = res$se_theta,
       twologlik = 2 * res$loglik,
       fitted.values = res$mu,
       iter = res$iter,
       converged = res$status == 0L,
       status = .status_message(res$status))
}
