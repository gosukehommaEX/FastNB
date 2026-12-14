# Expected values: Rpackage/python/expected_values.py (scipy), cases A-C.
test_that("the fit matches independent maximum likelihood values", {
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d)
  expect_equal(unname(coef(fit)),
               c(0.97545701853, 0.212963247037, 0.255643487755),
               tolerance = 1e-9)
  expect_equal(unname(sqrt(diag(vcov(fit)))),
               c(0.30861691134, 0.248872329551, 0.429942370319),
               tolerance = 1e-9)
  expect_equal(fit$theta, 0.98907320213, tolerance = 1e-9)
  expect_equal(fit$SE.theta, 0.363354939232, tolerance = 1e-9)
  expect_equal(fit$twologlik, -137.18893725, tolerance = 1e-10)
  expect_true(fit$converged)
})

test_that("prior weights match independent values", {
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d,
                    weights = wts)
  expect_equal(unname(coef(fit)),
               c(0.975794259032, -0.0292429558421, 0.350168813478),
               tolerance = 1e-9)
  expect_equal(unname(sqrt(diag(vcov(fit)))),
               c(0.226378026196, 0.179477922065, 0.312106117497),
               tolerance = 1e-9)
  expect_equal(fit$theta, 1.46296190923, tolerance = 1e-9)
  expect_equal(fit$SE.theta, 0.512424366078, tolerance = 1e-9)
  expect_equal(fit$twologlik, -195.954411431, tolerance = 1e-10)
  expect_equal(fit$df.residual, sum(d$wts > 0) - 3L)
})

test_that("a fixed theta matches independent values", {
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d, theta = 1.5)
  expect_equal(unname(coef(fit)),
               c(0.954683113177, 0.192931176077, 0.256014274444),
               tolerance = 1e-9)
  expect_equal(unname(sqrt(diag(vcov(fit)))),
               c(0.268122246411, 0.215222315434, 0.371821017638),
               tolerance = 1e-9)
  expect_equal(fit$twologlik, -138.405519996, tolerance = 1e-10)
  expect_identical(fit$theta, 1.5)
  expect_true(is.na(fit$SE.theta))
  expect_true(fit$fixed.theta)
})

test_that("the fit reproduces MASS::glm.nb on the quine data", {
  f <- Days ~ Sex / (Age + Eth * Lrn)
  fit <- glmnb_fast(f, data = MASS::quine)
  ref <- MASS::glm.nb(f, data = MASS::quine)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
  expect_equal(vcov(fit), vcov(ref), tolerance = 1e-6)
  expect_equal(fit$theta, ref$theta, tolerance = 1e-6)
  # MASS::theta.ml() evaluates the information one Newton step early.
  expect_equal(fit$SE.theta, ref$SE.theta, tolerance = 1e-4)
  expect_equal(fit$twologlik, ref$twologlik, tolerance = 1e-10)
  expect_equal(deviance(fit), deviance(ref), tolerance = 1e-7)
  expect_equal(fit$null.deviance, ref$null.deviance, tolerance = 1e-7)
  expect_equal(AIC(fit), AIC(ref), tolerance = 1e-10)
  expect_equal(BIC(fit), BIC(ref), tolerance = 1e-10)
  expect_identical(fit$df.residual, ref$df.residual)
  expect_identical(fit$df.null, ref$df.null)
  expect_identical(fit$rank, ref$rank)
})

test_that("offsets, weights and subsets are handled as by MASS::glm.nb", {
  set.seed(2)
  d <- data.frame(x = stats::rnorm(150),
                  g = factor(sample(letters[1:3], 150, TRUE)),
                  e = stats::runif(150, 0.2, 2),
                  w = stats::rpois(150, 2))
  d$y <- stats::rnbinom(150, size = 0.7,
                        mu = d$e * exp(0.3 + 0.5 * d$x + (d$g == "b")))
  fit <- glmnb_fast(y ~ x + g, data = d, weights = w, offset = log(e),
                    subset = x > -1.5)
  ref <- MASS::glm.nb(y ~ x + g + offset(log(e)), data = d, weights = w,
                      subset = x > -1.5)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
  expect_equal(vcov(fit), vcov(ref), tolerance = 1e-6)
  expect_equal(fit$theta, ref$theta, tolerance = 1e-6)
  expect_equal(fit$twologlik, ref$twologlik, tolerance = 1e-10)
  expect_equal(fit$null.deviance, ref$null.deviance, tolerance = 1e-7)
  expect_equal(BIC(fit), BIC(ref), tolerance = 1e-10)
})

test_that("predict(), residuals() and fitted() agree with MASS::glm.nb", {
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d)
  ref <- MASS::glm.nb(y ~ x + grp + offset(log(expo)), data = d)
  expect_equal(fitted(fit), fitted(ref), tolerance = 1e-7)
  for (type in c("deviance", "pearson", "working", "response")) {
    expect_equal(residuals(fit, type = type), residuals(ref, type = type),
                 tolerance = 1e-6)
  }
  nd <- d[1:4, ]
  p1 <- predict(fit, newdata = nd, type = "response", se.fit = TRUE)
  p2 <- predict(ref, newdata = nd, type = "response", se.fit = TRUE)
  expect_equal(p1$fit, p2$fit, tolerance = 1e-7)
  expect_equal(p1$se.fit, p2$se.fit, tolerance = 1e-6)
  expect_identical(nobs(fit), nobs(ref))
})

test_that("linearly dependent columns get NA coefficients", {
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  fit <- glmnb_fast(y ~ x + x2 + grp, data = d)
  ref <- MASS::glm.nb(y ~ x + x2 + grp, data = d)
  expect_true(is.na(coef(fit)[["x2"]]))
  expect_equal(coef(fit), coef(ref), tolerance = 1e-5)
  expect_identical(fit$rank, 3L)
  expect_equal(vcov(fit), vcov(ref), tolerance = 1e-5)
})

test_that("starting values do not change the estimates", {
  d <- nb_test_data()
  f <- y ~ x + grp + offset(log(expo))
  fit <- glmnb_fast(f, data = d)
  fit2 <- glmnb_fast(f, data = d, start = c(0, 0, 0), init.theta = 5)
  expect_equal(coef(fit2), coef(fit), tolerance = 1e-8)
  expect_equal(fit2$theta, fit$theta, tolerance = 1e-8)
})

test_that("non-integer and large responses are fitted as by MASS::glm.nb", {
  d <- nb_test_data()
  d$z <- d$y + 0.25
  fit <- glmnb_fast(z ~ x + grp, data = d)
  ref <- suppressWarnings(MASS::glm.nb(z ~ x + grp, data = d))
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
  expect_equal(fit$theta, ref$theta, tolerance = 1e-6)
  # Counts far above 10 times the number of observations use the distinct
  # values found by sorting.
  set.seed(5)
  d$big <- stats::rnbinom(30, size = 4, mu = 20000 * exp(0.3 * d$x))
  fit <- glmnb_fast(big ~ x + grp, data = d)
  ref <- MASS::glm.nb(big ~ x + grp, data = d)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
  expect_equal(fit$theta, ref$theta, tolerance = 1e-6)
})

test_that("invalid inputs are rejected", {
  d <- nb_test_data()
  d$neg <- d$y - 1
  expect_error(glmnb_fast(neg ~ x, data = d), "non-negative")
  expect_error(glmnb_fast(y ~ x, data = d, theta = -1), "'theta'")
  expect_error(glmnb_fast(y ~ x, data = d, init.theta = 0), "'init.theta'")
  expect_error(glmnb_fast(y ~ x, data = d, weights = -wts), "negative")
  expect_error(glmnb_fast(y ~ 0, data = d), "no coefficients")
  expect_error(glmnb_fast(y ~ x, data = d, start = 1), "'start'")
  expect_error(glmnb_fast(y ~ x, data = d, control = list(maxit = 0)),
               "maxit")
})

test_that("non-convergence gives a warning", {
  d <- nb_test_data()
  expect_warning(fit <- glmnb_fast(y ~ x + grp, data = d,
                                   control = list(epsilon = 1e-8,
                                                  maxit = 1)),
                 "did not converge")
  expect_false(fit$converged)
})
