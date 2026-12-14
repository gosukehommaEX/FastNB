# Expected values: Rpackage/python/expected_values.py (scipy), case A.
test_that("the matrix interface matches independent values", {
  d <- nb_test_data()
  X <- cbind(1, d$x, d$grp)
  fit <- glmnb_fit_fast(X, d$y, offset = log(d$expo))
  expect_equal(unname(fit$coefficients),
               c(0.97545701853, 0.212963247037, 0.255643487755),
               tolerance = 1e-9)
  expect_equal(unname(sqrt(diag(fit$vcov))),
               c(0.30861691134, 0.248872329551, 0.429942370319),
               tolerance = 1e-9)
  expect_equal(fit$theta, 0.98907320213, tolerance = 1e-9)
  expect_equal(fit$SE.theta, 0.363354939232, tolerance = 1e-9)
  expect_equal(fit$twologlik, -137.18893725, tolerance = 1e-10)
  expect_true(fit$converged)
  expect_identical(fit$status, "converged")
  expect_identical(names(fit$coefficients), c("x1", "x2", "x3"))
})

test_that("the matrix interface agrees with the formula interface", {
  d <- nb_test_data()
  f <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d, weights = wts)
  X <- stats::model.matrix(~ x + grp, d)
  m <- glmnb_fit_fast(X, d$y, offset = log(d$expo), weights = d$wts)
  expect_equal(m$coefficients, coef(f), tolerance = 1e-10)
  expect_equal(m$vcov, vcov(f), tolerance = 1e-10)
  expect_equal(m$theta, f$theta, tolerance = 1e-10)
  expect_equal(unname(m$fitted.values), unname(fitted(f)), tolerance = 1e-10)
  fixed <- glmnb_fit_fast(X, d$y, offset = log(d$expo), theta = 2)
  ref <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d, theta = 2)
  expect_equal(fixed$coefficients, coef(ref), tolerance = 1e-10)
  expect_true(is.na(fixed$SE.theta))
})

test_that("the two forms of the dispersion sums give the same fit", {
  d <- nb_test_data()
  X <- cbind(1, d$x, d$grp)
  y <- as.double(d$y)
  run <- function(mode, weights) {
    FastNB:::glmnb_fit_cpp(X, y, log(d$expo), weights, NULL, 0, FALSE,
                           1e-10, 50L, mode)
  }
  for (w in list(rep(1, 30), as.double(d$wts))) {
    tail_form <- run(1L, w)
    distinct_form <- run(2L, w)
    expect_true(tail_form$tail)
    expect_false(distinct_form$tail)
    expect_equal(tail_form$coefficients, distinct_form$coefficients,
                 tolerance = 1e-10)
    expect_equal(tail_form$theta, distinct_form$theta, tolerance = 1e-10)
    expect_equal(tail_form$se_theta, distinct_form$se_theta,
                 tolerance = 1e-10)
    expect_equal(tail_form$loglik, distinct_form$loglik, tolerance = 1e-12)
  }
})

test_that("invalid inputs are rejected", {
  d <- nb_test_data()
  X <- cbind(1, d$x)
  expect_error(glmnb_fit_fast(d$x, d$y), "numeric matrix")
  expect_error(glmnb_fit_fast(X, d$y[-1]), "'y'")
  expect_error(glmnb_fit_fast(X, -d$y), "'y'")
  expect_error(glmnb_fit_fast(X, d$y, offset = 1), "'offset'")
  expect_error(glmnb_fit_fast(X, d$y, weights = rep(0, 30)), "positive")
  expect_error(glmnb_fit_fast(X, d$y, theta = c(1, 2)), "'theta'")
  expect_error(glmnb_fit_fast(X, d$y, start = c(0, NA)), "'start'")
})

test_that("a singular design is reported without an error", {
  d <- nb_test_data()
  X <- cbind(1, d$x, 2 * d$x)
  fit <- glmnb_fit_fast(X, d$y)
  expect_false(fit$converged)
  expect_identical(fit$status, "singular information")
  expect_true(all(is.na(fit$coefficients)))
})
