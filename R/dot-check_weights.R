#' Check a vector of prior weights
#'
#' @param weights \code{NULL} or a numeric vector of prior weights.
#' @param n Number of observations.
#' @return A double vector of length \code{n} (ones for \code{NULL}).
#' @noRd
.check_weights <- function(weights, n) {
  if (is.null(weights)) {
    return(rep(1, n))
  }
  if (!is.numeric(weights) || length(weights) != n ||
      any(!is.finite(weights))) {
    stop("'weights' must be a numeric vector of finite values, one per ",
         "observation.", call. = FALSE)
  }
  if (any(weights < 0)) {
    stop("negative weights are not allowed.", call. = FALSE)
  }
  if (!any(weights > 0)) {
    stop("at least one weight must be positive.", call. = FALSE)
  }
  as.double(weights)
}
