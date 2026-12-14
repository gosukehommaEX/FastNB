#' Rate Ratio of Two Groups in Many Simulated Trials
#'
#' @description
#' Fits the negative binomial model with a rate for each of two groups, a
#' common theta, an offset for the exposure and optional covariates to each
#' row of a matrix of counts, and returns the estimated log rate ratio, its
#' standard error and the Wald statistic for every row. Each row is one
#' simulated trial, so a whole simulation study is analysed by one call. The
#' estimates of every row are those of
#' \code{MASS::glm.nb(count ~ group + offset(log(exposure)))}, or of
#' \code{MASS::glm.nb(count ~ group + covariates + offset(log(exposure)))}
#' when covariates are given.
#'
#' @details
#' The model of \code{\link{glmnb_fast}} is fitted with an intercept, the
#' indicator of the treatment group (every value of \code{group} other than
#' \code{control}) and the covariates, so that the coefficient of the
#' indicator is the log rate ratio of the treatment group to the control
#' group, adjusted for the covariates. Without covariates, the starting
#' values are the Poisson estimates, the logarithms of the ratios of the
#' total count to the total exposure in each group; with covariates, they
#' are found as in \code{\link{glmnb_fit_fast}}. When a group has no event
#' in a row, the estimate of its rate is 0 and the log rate ratio is
#' infinite; the row then has \code{NA} estimates and the status
#' \code{"no events in a group"}. A row whose covariates are collinear with
#' the intercept and the group indicator (for example a covariate that is
#' constant in that row) has \code{NA} estimates and the status
#' \code{"singular information"}. The standard error is the one that
#' \code{vcov(MASS::glm.nb(...))} gives, from the expected information with
#' theta held at its estimate (or at the value \code{theta} when it is
#' given).
#'
#' Covariates are given as a list (or a data frame) whose elements are
#' \itemize{
#'   \item numeric vectors with one value per column of \code{count}, for a
#'     covariate that is the same in every row (every simulated trial);
#'   \item factors or character vectors with one value per column of
#'     \code{count}, such as a stratification factor of the design, expanded
#'     to the indicators of their levels other than the first (treatment
#'     contrasts);
#'   \item numeric matrices of the same dimensions as \code{count}, for a
#'     covariate that varies between rows, such as a baseline count simulated
#'     with each trial. A categorical covariate that varies between rows is
#'     given as one matrix of 0/1 indicators per level other than the
#'     reference level.
#' }
#'
#' @param count A numeric matrix of non-negative counts with one row per
#'   simulated trial and one column per subject, or a vector of counts for
#'   a single trial.
#' @param exposure Positive exposures (follow-up times): a single number for
#'   all subjects, a vector with one value per column of \code{count}, or a
#'   matrix of the same dimensions as \code{count}. Defaults to 1.
#' @param group A vector of group labels with one value per column of
#'   \code{count}, taking exactly two distinct values.
#' @param control The label in \code{group} of the control group. Defaults to
#'   the first of the sorted distinct values of \code{group}.
#' @param covariates An optional list or data frame of covariates (see
#'   Details); \code{NULL} (default) fits the two rates only.
#' @param theta An optional single positive number. When given, theta is held
#'   at this value (a known dispersion); \code{NULL} (default) estimates it in
#'   every row.
#' @param fit.control A list with elements \code{epsilon} and \code{maxit},
#'   as returned by \code{\link[stats]{glm.control}()} (default); see
#'   \code{\link{glmnb_fast}}.
#'
#' @return A data frame with one row per row of \code{count} and columns
#' \describe{
#'   \item{\code{estimate}}{Estimated log rate ratio (treatment / control),
#'     adjusted for the covariates when they are given.}
#'   \item{\code{se}}{Its standard error.}
#'   \item{\code{statistic}}{The Wald statistic \code{estimate / se}.}
#'   \item{\code{theta}}{Estimate (or fixed value) of theta.}
#'   \item{\code{SE.theta}}{Standard error of the estimate of theta
#'     (\code{NA} when theta is fixed).}
#'   \item{\code{rate.control}, \code{rate.treatment}}{Estimated event rates
#'     per unit of exposure in the two groups; with covariates, the rates at
#'     zero values of the numeric covariates and the first levels of the
#'     factors.}
#'   \item{\code{iter}}{Number of Newton iterations.}
#'   \item{\code{converged}}{Logical; whether the iteration converged.}
#'   \item{\code{status}}{\code{"converged"}, \code{"iteration limit
#'     reached"}, \code{"step halving failed"}, \code{"singular
#'     information"} or \code{"no events in a group"}.}
#' }
#'
#' @examples
#' set.seed(1)
#' nsim <- 1000
#' group <- rep(c("C", "T"), each = 50)
#' exposure <- matrix(runif(nsim * 100, 0.5, 1), nsim, 100)
#' mu <- exposure * rep(ifelse(group == "C", 1.2, 0.8), each = nsim)
#' count <- matrix(rnbinom(nsim * 100, size = 0.8, mu = mu), nsim, 100)
#' res <- nbcontrast_fast(count, exposure, group, control = "C")
#' head(res)
#' # Power of the two-sided Wald test at the 5% level
#' mean(abs(res$statistic) > qnorm(0.975), na.rm = TRUE)
#'
#' # Adjusted for a stratification factor and a baseline count that is
#' # simulated with each trial
#' stratum <- rep(c("a", "b"), 50)
#' baseline <- matrix(rnbinom(nsim * 100, size = 0.8, mu = 1), nsim, 100)
#' count2 <- matrix(rnbinom(nsim * 100, size = 0.8,
#'                          mu = mu * exp(0.3 * log1p(baseline))), nsim, 100)
#' res2 <- nbcontrast_fast(count2, exposure, group, control = "C",
#'                         covariates = list(stratum = stratum,
#'                                           baseline = log1p(baseline)))
#' head(res2)
#'
#' @seealso \code{\link{glmnb_fast}}, \code{\link{glmnb_fit_fast}}
#' @importFrom stats glm.control
#' @export
nbcontrast_fast <- function(count, exposure = 1, group, control = NULL,
                            covariates = NULL, theta = NULL,
                            fit.control = glm.control()) {
  if (is.null(dim(count))) {
    count <- matrix(count, nrow = 1L)
  }
  if (!is.matrix(count) || !is.numeric(count)) {
    stop("'count' must be a numeric matrix or vector.", call. = FALSE)
  }
  if (anyNA(count) || any(!is.finite(count)) || any(count < 0)) {
    stop("'count' must contain non-negative finite values.", call. = FALSE)
  }
  nsim <- nrow(count)
  n <- ncol(count)
  if (missing(group) || length(group) != n) {
    stop("'group' must have one value per column of 'count'.", call. = FALSE)
  }
  if (anyNA(group)) {
    stop("'group' must not contain missing values.", call. = FALSE)
  }
  levels_group <- sort(unique(group))
  if (length(levels_group) != 2L) {
    stop("'group' must take exactly two distinct values.", call. = FALSE)
  }
  if (is.null(control)) {
    control <- levels_group[1L]
  }
  if (length(control) != 1L || !(control %in% levels_group)) {
    stop("'control' must be one of the values of 'group'.", call. = FALSE)
  }
  treat <- as.integer(group != control)
  exposure_matrix <- !is.null(dim(exposure))
  if (!is.numeric(exposure) || anyNA(exposure) ||
      any(!is.finite(exposure)) || any(exposure <= 0)) {
    stop("'exposure' must contain positive finite values.", call. = FALSE)
  }
  if (exposure_matrix) {
    if (!identical(dim(exposure), dim(count))) {
      stop("a matrix 'exposure' must have the dimensions of 'count'.",
           call. = FALSE)
    }
  } else if (length(exposure) == 1L) {
    exposure <- rep(exposure, n)
  } else if (length(exposure) != n) {
    stop("'exposure' must be a single number, a vector with one value per ",
         "column of 'count', or a matrix like 'count'.", call. = FALSE)
  }
  covar <- .check_covariates(covariates, nsim, n, treat)
  fix <- !is.null(theta)
  theta0 <- if (fix) .check_theta(theta, "theta") else 0
  ctl <- .check_control(fit.control)
  storage.mode(count) <- "double"
  res <- nbcontrast_cpp(count, as.double(exposure), exposure_matrix, treat,
                        covar$fixed, covar$rows, theta0, fix, ctl$epsilon,
                        ctl$maxit)
  status <- as.integer(res[, 9L])
  data.frame(estimate = res[, 1L],
             se = res[, 2L],
             statistic = res[, 3L],
             theta = res[, 4L],
             SE.theta = if (fix) NA_real_ else res[, 5L],
             rate.control = res[, 6L],
             rate.treatment = res[, 7L],
             iter = as.integer(res[, 8L]),
             converged = status == 0L,
             status = .status_message(status),
             stringsAsFactors = FALSE)
}
