#' Check and expand the covariates of nbcontrast_fast()
#'
#' @param covariates \code{NULL}, or a list (a data frame is a list) whose
#'   elements are numeric vectors of length \code{n}, factors or character
#'   vectors of length \code{n}, or numeric matrices with \code{nsim} rows
#'   and \code{n} columns.
#' @param nsim Number of rows of the matrix of counts.
#' @param n Number of columns of the matrix of counts.
#' @param treat Integer vector of length \code{n}: 1 for the treatment group.
#' @return A list with \code{fixed}, a numeric matrix with \code{n} rows and
#'   one column per covariate that is the same in every row of the counts
#'   (factors expanded to indicators of their levels other than the first),
#'   and \code{rows}, a list of numeric matrices with \code{nsim} rows and
#'   \code{n} columns, one per covariate that varies between rows.
#' @importFrom stats model.matrix
#' @noRd
.check_covariates <- function(covariates, nsim, n, treat) {
  fixed <- matrix(0, n, 0L)
  rows <- list()
  if (is.null(covariates)) {
    return(list(fixed = fixed, rows = rows))
  }
  if (!is.list(covariates)) {
    stop("'covariates' must be a list or a data frame.", call. = FALSE)
  }
  labels <- names(covariates)
  if (is.null(labels)) {
    labels <- rep("", length(covariates))
  }
  labels[labels == ""] <- paste0("covariate ", which(labels == ""))
  for (k in seq_along(covariates)) {
    z <- covariates[[k]]
    what <- sprintf("covariate '%s'", labels[k])
    if (anyNA(z)) {
      stop(sprintf("the %s must not contain missing values.", what),
           call. = FALSE)
    }
    if (is.factor(z) || is.character(z)) {
      if (!is.null(dim(z)) || length(z) != n) {
        stop(sprintf("the %s, a factor or character vector, must have one ",
                     what), "value per column of 'count'.", call. = FALSE)
      }
      f <- factor(z)
      if (nlevels(f) < 2L) {
        stop(sprintf("the %s must take at least two distinct values.", what),
             call. = FALSE)
      }
      fixed <- cbind(fixed, model.matrix(~ f)[, -1L, drop = FALSE])
    } else if (is.numeric(z) && is.null(dim(z))) {
      if (length(z) != n || any(!is.finite(z))) {
        stop(sprintf("the %s, a numeric vector, must have one finite ",
                     what), "value per column of 'count'.", call. = FALSE)
      }
      fixed <- cbind(fixed, as.double(z))
    } else if (is.numeric(z) && is.matrix(z)) {
      if (!identical(dim(z), c(as.integer(nsim), as.integer(n))) ||
          any(!is.finite(z))) {
        stop(sprintf("the %s, a numeric matrix, must have the dimensions ",
                     what), "of 'count' and finite values.", call. = FALSE)
      }
      storage.mode(z) <- "double"
      rows[[length(rows) + 1L]] <- z
    } else {
      stop(sprintf("the %s must be a numeric vector or matrix, a factor or ",
                   what), "a character vector.", call. = FALSE)
    }
  }
  base <- cbind(1, treat, fixed)
  if (qr(base)$rank < ncol(base)) {
    stop("the covariates that are the same in every row of 'count' are ",
         "collinear with the intercept and the group indicator.",
         call. = FALSE)
  }
  dimnames(fixed) <- NULL
  list(fixed = fixed, rows = rows)
}
