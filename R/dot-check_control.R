#' Check the control list of the iteration
#'
#' @param control A list with elements \code{epsilon} and \code{maxit}, such
#'   as the value of \code{stats::glm.control()}.
#' @return A list with the double \code{epsilon} and the integer
#'   \code{maxit}.
#' @noRd
.check_control <- function(control) {
  epsilon <- control$epsilon
  maxit <- control$maxit
  if (is.null(epsilon)) {
    epsilon <- 1e-8
  }
  if (is.null(maxit)) {
    maxit <- 25L
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !(epsilon > 0)) {
    stop("'control$epsilon' must be a single positive number.", call. = FALSE)
  }
  if (!is.numeric(maxit) || length(maxit) != 1L || !(maxit >= 1)) {
    stop("'control$maxit' must be a single number of at least 1.",
         call. = FALSE)
  }
  list(epsilon = as.double(epsilon), maxit = as.integer(maxit))
}
