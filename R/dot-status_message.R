#' Message for a status code of the compiled fit
#'
#' @param status Integer status codes returned by the compiled routines.
#' @return A character vector of the same length.
#' @noRd
.status_message <- function(status) {
  c("converged", "iteration limit reached", "singular information",
    "step halving failed", "non-finite starting values",
    "no events in a group")[status + 1L]
}
