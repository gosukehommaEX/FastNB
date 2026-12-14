#' Check a value of theta
#'
#' @param theta The value supplied by the user.
#' @param name Name of the argument, used in the error message.
#' @return \code{theta} as a single double.
#' @noRd
.check_theta <- function(theta, name) {
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) ||
      theta <= 0) {
    stop(sprintf("'%s' must be a single positive finite number.", name),
         call. = FALSE)
  }
  as.double(theta)
}
