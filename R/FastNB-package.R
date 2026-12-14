#' FastNB: Fast Negative Binomial Regression
#'
#' @description
#' Fits the negative binomial regression model with a log link and the
#' variance \code{mu + mu^2 / theta} by maximum likelihood, giving the same
#' estimates and standard errors as \code{MASS::glm.nb()} in a fraction of the
#' time. \code{\link{glmnb_fast}} is the formula interface, whose fitted
#' objects also work with the methods for generalized linear models in
#' 'stats'; \code{\link{glmnb_fit_fast}} takes a design matrix and serves
#' repeated fits inside simulation loops; and \code{\link{nbcontrast_fast}}
#' estimates the rate ratio of two groups, optionally adjusted for
#' covariates, in many simulated trials at once. \code{anova()} gives
#' likelihood ratio tests with theta re-estimated in every model.
#'
#' @useDynLib FastNB, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @keywords internal
"_PACKAGE"
