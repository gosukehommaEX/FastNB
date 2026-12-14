#' Fast Negative Binomial Regression
#'
#' @description
#' Fits the negative binomial regression model with a log link by maximum
#' likelihood. The arguments, the estimates, the standard errors and the
#' fitted object follow \code{MASS::glm.nb()}, so that the methods for
#' generalized linear models in 'stats' (\code{predict()},
#' \code{residuals()}, \code{fitted()}, \code{deviance()}, \code{nobs()},
#' \code{AIC()}, \code{BIC()}) work on the result. The fit is computed in
#' 'C++' and is much faster than \code{MASS::glm.nb()}.
#'
#' @details
#' The count y_i of observation i has the negative binomial distribution with
#' mean mu_i and variance mu_i + mu_i^2 / theta, where
#' log(mu_i) = x_i' beta + offset_i. With prior weights w_i, the
#' log-likelihood is
#'
#' \code{l(beta, theta) = sum_i w_i {lgamma(y_i + theta) - lgamma(theta) -
#' lgamma(y_i + 1) + theta log(theta) + y_i log(mu_i) -
#' (y_i + theta) log(theta + mu_i)}},
#'
#' as in \code{MASS::glm.nb()}.
#'
#' \code{MASS::glm.nb()} alternates between a full iteratively reweighted
#' least squares fit of beta with theta held fixed (\code{glm.fit()}) and a
#' Newton iteration for theta with beta held fixed (\code{MASS::theta.ml()}),
#' until both settle. This function instead updates beta and
#' phi = log(theta) together, by Newton steps on the joint log-likelihood.
#' The step is halved when the log-likelihood would decrease. When the
#' negative Hessian is not positive definite (far from the maximum), the
#' step for beta is the Fisher scoring step and the step for phi is a
#' Newton step if the log-likelihood is concave in phi and a unit step
#' uphill otherwise. Steps for phi are bounded by 5 in absolute value.
#'
#' The terms of the log-likelihood and its derivatives in theta that involve
#' lgamma(y_i + theta), digamma(y_i + theta) and trigamma(y_i + theta) are
#' computed from the frequencies of the counts. For integer counts,
#' lgamma(y + theta) - lgamma(theta) is the sum of log(theta + j) over
#' j = 0, ..., y - 1, so that, with W_j the summed weight of the observations
#' with y_i > j, the sum over observations of the differences of the digamma
#' functions is the sum over j of W_j / (theta + j), and similarly for the
#' other two functions. One evaluation then takes time in proportion to the
#' largest count instead of the number of observations and needs no special
#' function. When the counts are large compared with the number of their
#' distinct values, or are not integers, the special functions are evaluated
#' once per distinct value instead.
#'
#' Starting values are one weighted least squares step of the Poisson model
#' from mu = y + 0.1 (the start of \code{glm(family = poisson)}) unless
#' \code{start} is given, and the moment estimator of theta used by
#' \code{MASS::theta.ml()} at that fit unless \code{init.theta} is given.
#' The iteration stops when the relative change in the log-likelihood is at
#' most \code{control$epsilon} and no parameter changes by more than
#' \code{sqrt(control$epsilon) / 100}, or after \code{control$maxit}
#' iterations.
#'
#' The covariance matrix of the coefficients is the inverse of the expected
#' information X' W X with W = w mu theta / (theta + mu) at the estimates,
#' which is the matrix that \code{vcov(MASS::glm.nb(...))} reports, so that
#' the uncertainty of theta is not propagated. The standard error of theta
#' is the inverse square root of the observed information for theta at the
#' fitted means. \code{MASS::theta.ml()} evaluates the same information at
#' the value of theta one Newton step before its last one, so the two
#' standard errors of theta usually differ in the fifth significant digit.
#'
#' Columns of the design matrix that are linearly dependent on earlier
#' columns are dropped, and their coefficients are \code{NA}, as in
#' \code{glm()}. Only the log link is available.
#'
#' @param formula A model formula, as for \code{MASS::glm.nb()}, such as
#'   \code{y ~ x + offset(log(exposure))}.
#' @param data An optional data frame containing the variables in the model.
#' @param weights An optional vector of non-negative prior weights.
#' @param subset An optional vector specifying a subset of observations to be
#'   used.
#' @param na.action A function that indicates what should happen when the
#'   data contain \code{NA}s; see \code{\link[stats]{glm}}.
#' @param offset An optional vector of offsets on the log scale, added to
#'   those given by \code{offset()} terms in the formula.
#' @param start An optional numeric vector of starting values of the
#'   coefficients, one per column of the model matrix.
#' @param init.theta An optional single positive starting value of theta.
#' @param theta An optional single positive number. When given, theta is held
#'   at this value and only the coefficients are estimated, which gives the
#'   fit of \code{glm(family = MASS::negative.binomial(theta))} with the
#'   dispersion parameter taken to be 1 (as in \code{summary(fit, dispersion
#'   = 1)} for that fit). \code{NULL} (default) estimates theta.
#' @param control A list with elements \code{epsilon} (convergence
#'   tolerance) and \code{maxit} (largest number of iterations), as returned
#'   by \code{\link[stats]{glm.control}()} (default).
#' @param model Logical; whether the model frame is returned.
#' @param x Logical; whether the model matrix is returned.
#' @param y Logical; whether the response is returned.
#' @param contrasts An optional list of contrasts for the factors; see
#'   \code{\link[stats]{model.matrix}}.
#'
#' @return An object of class \code{c("glmnb_fast", "glm", "lm")} with the
#'   components of the value of \code{MASS::glm.nb()}: \code{coefficients},
#'   \code{residuals} (working residuals), \code{fitted.values}, \code{rank},
#'   \code{family} (\code{MASS::negative.binomial(theta)}),
#'   \code{linear.predictors}, \code{deviance}, \code{aic}
#'   (\code{-twologlik + 2 * rank + 2}, or without the last 2 when theta is
#'   fixed), \code{null.deviance}, \code{iter}, \code{weights} (working
#'   weights), \code{prior.weights}, \code{df.residual}, \code{df.null},
#'   \code{y}, \code{converged}, \code{boundary}, \code{model}, \code{call},
#'   \code{formula}, \code{terms}, \code{data}, \code{offset},
#'   \code{control}, \code{method}, \code{contrasts}, \code{xlevels},
#'   \code{qr} (the QR decomposition of the model matrix scaled by the square
#'   roots of the working weights), \code{theta}, \code{SE.theta} (\code{NA}
#'   when theta is fixed) and \code{twologlik}, and in addition
#'   \code{cov.unscaled} (the covariance matrix of the estimated
#'   coefficients), \code{fixed.theta} (logical) and \code{status}. A warning
#'   is given when the iteration does not converge. The methods
#'   \code{print()}, \code{summary()}, \code{vcov()}, \code{logLik()} and
#'   \code{confint()} have versions for this class; the other methods are
#'   those for \code{"glm"} objects.
#'
#' @references
#' Venables, W. N. and Ripley, B. D. (2002). \emph{Modern Applied Statistics
#' with S}, 4th edition. Springer, New York.
#'
#' @examples
#' fit <- glmnb_fast(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
#' fit
#' summary(fit)
#'
#' # The same fit by MASS::glm.nb()
#' ref <- MASS::glm.nb(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
#' all.equal(coef(fit), coef(ref), tolerance = 1e-6)
#'
#' @seealso \code{\link{glmnb_fit_fast}}, \code{\link{nbcontrast_fast}},
#'   \code{\link{summary.glmnb_fast}}
#' @importFrom stats glm.control model.frame model.matrix model.offset
#' @importFrom stats model.response model.weights is.empty.model .getXlevels
#' @export
glmnb_fast <- function(formula, data, weights, subset, na.action, offset,
                       start = NULL, init.theta = NULL, theta = NULL,
                       control = glm.control(), model = TRUE, x = FALSE,
                       y = TRUE, contrasts = NULL) {
  call <- match.call()
  if (missing(data)) {
    data <- environment(formula)
  }
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "weights", "na.action",
               "offset"), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  mt <- attr(mf, "terms")
  Y <- model.response(mf, "numeric")
  if (is.null(Y) || NCOL(Y) != 1L) {
    stop("the model needs a single numeric response.", call. = FALSE)
  }
  Y <- as.double(Y)
  if (anyNA(Y) || any(!is.finite(Y)) || any(Y < 0)) {
    stop("the response must consist of non-negative finite values.",
         call. = FALSE)
  }
  if (is.empty.model(mt)) {
    stop("the model has no coefficients.", call. = FALSE)
  }
  X <- model.matrix(mt, mf, contrasts)
  n <- length(Y)
  w <- .check_weights(as.vector(model.weights(mf)), n)
  given_offset <- as.vector(model.offset(mf))
  off <- .check_offset(given_offset, n)
  fix <- !is.null(theta)
  theta0 <- if (fix) {
    .check_theta(theta, "theta")
  } else if (!is.null(init.theta)) {
    .check_theta(init.theta, "init.theta")
  } else {
    0
  }
  ctl <- .check_control(control)
  intercept <- attr(mt, "intercept") > 0L

  # Columns that are linearly dependent on earlier ones are dropped, with
  # the tolerance of glm.fit().
  p <- ncol(X)
  good <- w > 0
  qr_x <- qr(X[good, , drop = FALSE], tol = min(1e-07, ctl$epsilon / 1000))
  rank <- qr_x$rank
  keep <- if (rank < p) sort(qr_x$pivot[seq_len(rank)]) else seq_len(p)
  Xk <- X[, keep, drop = FALSE]
  if (!is.null(start)) {
    if (!is.numeric(start) || length(start) != p ||
        any(!is.finite(start[keep]))) {
      stop("'start' must be a numeric vector with one value per column ",
           "of the model matrix.", call. = FALSE)
    }
    start <- as.double(start[keep])
  }
  res <- glmnb_fit_cpp(Xk, Y, off, w, start, theta0, fix, ctl$epsilon,
                       ctl$maxit, 0L)
  if (res$status %in% c(2L, 4L)) {
    stop("the model could not be fitted: ", .status_message(res$status),
         ".", call. = FALSE)
  }
  if (res$status != 0L) {
    warning("the iteration did not converge: ",
            .status_message(res$status), ".", call. = FALSE)
  }
  th <- res$theta
  mu <- res$mu
  eta <- log(mu)
  coefficients <- rep(NA_real_, p)
  names(coefficients) <- colnames(X)
  coefficients[keep] <- res$coefficients
  cov_unscaled <- res$cov
  dimnames(cov_unscaled) <- list(colnames(X)[keep], colnames(X)[keep])
  working_weights <- w * mu * th / (th + mu)
  dev_resids <- function(yy, mm, ww) {
    2 * ww * (yy * log(pmax(1, yy) / mm) -
                (yy + th) * log((yy + th) / (mm + th)))
  }
  deviance <- sum(dev_resids(Y, mu, w))
  null_deviance <- if (intercept) {
    if (any(off != 0)) {
      null_fit <- glmnb_fit_cpp(matrix(1, n, 1L), Y, off, w, NULL, th, TRUE,
                                ctl$epsilon, ctl$maxit, 0L)
      sum(dev_resids(Y, null_fit$mu, w))
    } else {
      sum(dev_resids(Y, sum(w * Y) / sum(w), w))
    }
  } else {
    sum(dev_resids(Y, exp(off), w))
  }
  n_ok <- sum(good)
  qr_w <- qr(X * sqrt(working_weights), tol = min(1e-07, ctl$epsilon / 1000))
  twologlik <- 2 * res$loglik
  fit <- list(
    coefficients = coefficients,
    residuals = (Y - mu) / mu,
    fitted.values = mu,
    effects = NULL,
    rank = rank,
    qr = qr_w,
    family = MASS::negative.binomial(th),
    linear.predictors = eta,
    deviance = deviance,
    aic = -twologlik + 2 * rank + if (fix) 0 else 2,
    null.deviance = null_deviance,
    iter = res$iter,
    weights = working_weights,
    prior.weights = w,
    df.residual = n_ok - rank,
    df.null = n_ok - as.integer(intercept),
    y = if (y) Y else NULL,
    converged = res$status == 0L,
    boundary = FALSE,
    model = if (model) mf else NULL,
    call = call,
    formula = formula,
    terms = mt,
    data = data,
    offset = given_offset,
    control = control,
    method = "glmnb_fast",
    contrasts = attr(X, "contrasts"),
    xlevels = .getXlevels(mt, mf),
    na.action = attr(mf, "na.action"),
    theta = th,
    SE.theta = if (fix) NA_real_ else res$se_theta,
    twologlik = twologlik,
    cov.unscaled = cov_unscaled,
    fixed.theta = fix,
    status = .status_message(res$status)
  )
  row_names <- rownames(mf)
  names(fit$residuals) <- names(fit$fitted.values) <- row_names
  names(fit$linear.predictors) <- names(fit$weights) <- row_names
  names(fit$prior.weights) <- row_names
  if (!is.null(fit$y)) {
    names(fit$y) <- row_names
  }
  if (x) {
    fit$x <- X
  }
  class(fit) <- c("glmnb_fast", "glm", "lm")
  fit
}
