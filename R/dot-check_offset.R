#' Check an offset vector
#'
#' @param offset \code{NULL} or a numeric vector of offsets.
#' @param n Number of observations.
#' @return A double vector of length \code{n} (zeros for \code{NULL}).
#' @noRd
.check_offset <- function(offset, n) {
  if (is.null(offset)) {
    return(numeric(n))
  }
  if (!is.numeric(offset) || length(offset) != n || any(!is.finite(offset))) {
    stop("'offset' must be a numeric vector of finite values, one per ",
         "observation.", call. = FALSE)
  }
  as.double(offset)
}
